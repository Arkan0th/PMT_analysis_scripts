#!/usr/bin/env python3
"""Split a PMT ROOT tree into CHxx directories, with an optional fitted ADC SPE histogram per channel."""

import argparse
import glob
import math
import os
import sys
import tempfile

import ROOT

ROOT.gROOT.SetBatch(True)
ROOT.gStyle.SetOptStat(0)
ROOT.gStyle.SetOptFit(0)

# Set True to create the pedestal-corrected ADC SPE histogram and Gaussian fit.
# Set False to split the original event trees only.
PERFORM_ADC_SPE_FIT = False

ADC_MAX = 4096
XRANGE = ADC_MAX // 2

# Keep the event loops in compiled C++, avoiding per-event PyROOT overhead.
CPP = r'''
#include <TTree.h>
#include <TBranch.h>
#include <TLeaf.h>
#include <TH1D.h>
#include <array>
#include <algorithm>
#include <limits>
#include <map>
#include <vector>
#include <string>
#include <iostream>
#include <stdexcept>

namespace PMTSplit {
using I = Long64_t;
class Splitter {
    TTree *tree;
    TLeaf *channel;
    TLeaf *adc;
    bool performAdcSpeFit;
    std::map<I, std::array<I, 4096>> adcCounts;
    std::map<I, TH1D*> spectra;
    std::map<I, I> offsets;
    std::map<I, I> counts;
    std::map<I, TTree*> copies;

    void progress(const char *label, I done, I total) const {
        if (done == total || done % 1000000 == 0)
            std::cout << "  " << label << ": " << done << "/" << total
                      << " (" << (total ? 100.0*done/total : 100.0)
                      << "%)" << std::endl;
    }
public:
    explicit Splitter(TTree *t, bool performFit):
        tree(t), channel(t->GetLeaf("channel")),
        adc(performFit ? t->GetLeaf("adc") : nullptr), performAdcSpeFit(performFit) {
        if (!channel || std::string(channel->GetTypeName()) != "Long64_t" ||
            channel->GetLeafCount() || channel->GetLenStatic() != 1)
            throw std::runtime_error("Expected a scalar Long64_t channel leaf");
        if (performAdcSpeFit && (!adc || std::string(adc->GetTypeName()) != "Long64_t" ||
            adc->GetLeafCount() || adc->GetLenStatic() != 1))
            throw std::runtime_error("Expected a scalar Long64_t adc leaf");
    }
    void discover() {
        const I n = tree->GetEntries();
        auto *branch = channel->GetBranch();
        auto *adcBranch = performAdcSpeFit ? adc->GetBranch() : nullptr;
        const char *label = performAdcSpeFit ? "Scan 1/2 (channel and ADC)" : "Scan 1/2 (channel only)";
        progress(label, 0, n);
        for (I i = 0; i < n; ++i) {
            if (branch->GetEntry(i) <= 0)
                throw std::runtime_error("Cannot read channel at entry " + std::to_string(i));
            const I ch = channel->GetValueLong64();
            ++counts[ch];
            if (performAdcSpeFit) {
                if (adcBranch != branch && adcBranch->GetEntry(i) <= 0)
                    throw std::runtime_error("Cannot read ADC at entry " + std::to_string(i));
                const I a = adc->GetValueLong64();
                auto &bins = adcCounts[ch];
                if (a >= 0 && a < 4096) ++bins[static_cast<size_t>(a)];
            }
            progress(label, i+1, n);
        }
    }
    std::vector<I> channelIDs() const {
        std::vector<I> ids;
        for (const auto &p : counts) ids.push_back(p.first);
        return ids;
    }
    I count(I ch) const { return counts.at(ch); }
    double pedestal(I ch) const {
        const auto &bins = adcCounts.at(ch);
        const auto peak = std::max_element(bins.begin(), bins.end());
        if (*peak == 0) return std::numeric_limits<double>::quiet_NaN();
        const int center = static_cast<int>(peak - bins.begin());
        double weight = 0, weighted = 0;
        for (int b = std::max(0, center-5); b <= std::min(4095, center+5); ++b) {
            weight += bins[b];
            weighted += (b + 0.5) * bins[b];
        }
        return weighted / weight;
    }
    void setCopy(I ch, TTree *copy) { copies[ch] = copy; }
    void setSpectrum(I ch, TH1D *hist, I offset) {
        spectra[ch] = hist;
        offsets[ch] = offset;
    }
    void split() {
        const I n = tree->GetEntries();
        const char *label = performAdcSpeFit ? "Scan 2/2 (copy events and fill ADC)" : "Scan 2/2 (copy events only)";
        progress(label, 0, n);
        for (I i = 0; i < n; ++i) {
            if (tree->GetEntry(i) <= 0)
                throw std::runtime_error("Cannot read event " + std::to_string(i));
            const I ch = channel->GetValueLong64();
            if (copies.at(ch)->Fill() < 0)
                throw std::runtime_error("Cannot write event " + std::to_string(i));
            if (performAdcSpeFit)
                spectra.at(ch)->Fill(static_cast<double>(adc->GetValueLong64()) - offsets.at(ch));
            progress(label, i+1, n);
        }
    }
};
}
'''


def enough_fit_bins(hist, low, high):
    return sum(low <= hist.GetBinCenter(b) <= high and hist.GetBinContent(b) > 0
               for b in range(1, hist.GetNbinsX() + 1)) >= 4


def fit_main_peak(hist, threshold_adc=40, frac=0.7):
    """Original two-stage Gaussian fit; reject empty or unsuccessful fits."""
    start_bin = max(1, hist.FindBin(threshold_adc))
    end_bin = hist.GetNbinsX()
    if start_bin > end_bin:
        return None, "no_fit_bins"
    max_bin = max(range(start_bin, end_bin + 1), key=hist.GetBinContent)
    max_counts = hist.GetBinContent(max_bin)
    if max_counts <= 0:
        return None, "no_peak"

    level = frac * max_counts
    left = right = max_bin
    while left > start_bin and hist.GetBinContent(left) > level:
        left -= 1
    while right < end_bin and hist.GetBinContent(right) > level:
        right += 1
    xmin = hist.GetBinCenter(left)
    xmax = hist.GetBinCenter(right)
    if not enough_fit_bins(hist, xmin, xmax):
        return None, "insufficient_initial_bins"

    initial = ROOT.TF1(f"initial_{hist.GetName()}", "gaus", xmin, xmax)
    initial.AddToGlobalList(False)
    initial.SetParameters(max_counts, hist.GetBinCenter(max_bin),
                          max(hist.GetBinWidth(max_bin), (xmax - xmin) / 2.0))
    result = hist.Fit(initial, "RQ0SN")
    mu, sigma = initial.GetParameter(1), abs(initial.GetParameter(2))
    if int(result) != 0 or not math.isfinite(mu) or not math.isfinite(sigma) or sigma <= 0:
        return None, f"initial_fit_failed_{int(result)}"

    # The effective final fit range in the original script was +/- 0.75 sigma.
    low, high = mu - 0.75 * sigma, mu + 0.75 * sigma
    if not enough_fit_bins(hist, low, high):
        return None, "insufficient_final_bins"
    fit = ROOT.TF1(f"fit_{hist.GetName()}", "gaus", low, high)
    fit.AddToGlobalList(False)
    fit.SetParameters(initial.GetParameter(0), mu, sigma)
    result = hist.Fit(fit, "RQ0S", "", low, high)
    if (int(result) != 0 or fit.GetNDF() <= 0 or
            not all(math.isfinite(fit.GetParameter(i)) for i in range(3)) or
            fit.GetParameter(2) <= 0 or not math.isfinite(fit.GetParError(1))):
        hist.GetListOfFunctions().Clear()
        return None, f"final_fit_failed_{int(result)}"
    return fit, "OK"


def process_file(input_file):
    print(f"\nProcessing {input_file}", flush=True)
    output_file = os.path.join(os.path.dirname(os.path.abspath(input_file)),
                               "analysis_" + os.path.basename(input_file))
    fin = ROOT.TFile.Open(input_file, "READ")
    if not fin or fin.IsZombie():
        if fin:
            fin.Close()
        raise OSError(f"Cannot open {input_file}")

    fout = None
    temporary_file = None
    try:
        tree = fin.Get("pmt_events")
        if not tree or not tree.InheritsFrom("TTree"):
            raise ValueError("Missing TTree 'pmt_events'")
        tree.SetBranchStatus("*", 1)
        n_events = int(tree.GetEntries())
        print(f"Input events: {n_events:,}", flush=True)

        print(f"ADC SPE fitting: {'enabled' if PERFORM_ADC_SPE_FIT else 'disabled'}", flush=True)
        # First pass reads channel and, only if fitting is enabled, ADC.
        splitter = ROOT.PMTSplit.Splitter(tree, PERFORM_ADC_SPE_FIT)
        splitter.discover()
        channels = [int(ch) for ch in splitter.channelIDs()]
        print("Channels:", [ch + 1 for ch in channels], flush=True)

        # Write to a temporary file; replace the old analysis only on success.
        fd, temporary_file = tempfile.mkstemp(
            prefix=".pmt_split_", suffix=".root", dir=os.path.dirname(output_file))
        os.close(fd)
        fout = ROOT.TFile.Open(temporary_file, "RECREATE")
        if not fout or fout.IsZombie() or not fout.IsWritable():
            raise OSError(f"Cannot create {output_file}")

        # Initialize all branch buffers before cloning the original schema.
        if n_events and tree.GetEntry(0) <= 0:
            raise RuntimeError("Cannot initialize input tree")

        copies = {}
        histograms = {}
        pedestals = {}
        for ch in channels:
            name = f"CH{ch+1:02d}"
            directory = fout.mkdir(name)
            if not directory:
                raise OSError(f"Cannot create directory {name}")
            directory.cd()
            clone = tree.CloneTree(0)
            if not clone:
                raise RuntimeError(f"CloneTree failed for {name}")
            clone.SetName("pmt_events")
            clone.SetTitle(f"PMT events for {name} (raw channel {ch})")
            clone.SetDirectory(directory)
            clone.SetBasketSize("*", 64 * 1024)
            clone.SetAutoFlush(-16 * 1024 * 1024)
            clone.SetAutoSave(0)
            ROOT.SetOwnership(clone, False)
            copies[ch] = (directory, clone)
            splitter.setCopy(ch, clone)

            if not PERFORM_ADC_SPE_FIT:
                continue

            pedestal = float(splitter.pedestal(ch))
            pedestal_int = math.floor(pedestal) if math.isfinite(pedestal) else 0
            pedestals[ch] = pedestal
            hist = ROOT.TH1D(
                "adc_SPE_fit",
                f"ADC {name};ADC - pedestal corrected;Entries",
                XRANGE, 0, XRANGE,
            )
            hist.SetDirectory(0)  # Only explicitly written objects are saved.
            if math.isfinite(pedestal):
                print(f"{name}: pedestal = {pedestal:.2f} ADC (floor = {pedestal_int})", flush=True)
            else:
                hist.SetTitle(f"ADC {name} (pedestal unavailable);Raw ADC;Entries")
                print(f"WARNING: {name}: no ADC values in [0, 4096); correction and fit skipped", flush=True)
            histograms[ch] = hist
            splitter.setSpectrum(ch, hist, pedestal_int)

        # Second pass copies each event once and optionally fills its ADC histogram.
        splitter.split()
        total = 0
        for ch, (directory, clone) in copies.items():
            count = int(clone.GetEntries())
            if count != splitter.count(ch):
                raise RuntimeError(f"Event count mismatch for CH{ch+1:02d}")
            total += count
            directory.cd()
            if clone.Write("pmt_events", ROOT.TObject.kOverwrite) <= 0:
                raise OSError(f"Cannot write CH{ch+1:02d}/pmt_events")
            if not PERFORM_ADC_SPE_FIT:
                print(f"CH{ch+1:02d}: {count:,} events", flush=True)
                continue

            hist = histograms[ch]
            if int(hist.GetEntries()) != count:
                raise RuntimeError(f"ADC histogram entry mismatch for CH{ch+1:02d}")
            hist.Rebin(4)
            hist.SetLineColor(ROOT.kBlue)
            hist.SetLineWidth(2)
            fit, status = (fit_main_peak(hist) if math.isfinite(pedestals[ch])
                           else (None, "no_pedestal"))
            if fit is not None:
                attached = hist.GetFunction(fit.GetName())
                if not attached:
                    raise RuntimeError(f"Fit not attached to {hist.GetName()}")
                attached.SetLineColor(ROOT.kRed)
                attached.SetLineWidth(3)
                attached.SetNpx(1000)
                attached.ResetBit(ROOT.TF1.kNotDraw)
                print(f"CH{ch+1:02d}: {count:,} events, "
                      f"mean = {fit.GetParameter(1):.2f} +/- {fit.GetParError(1):.2f}, "
                      f"sigma = {fit.GetParameter(2):.2f}, "
                      f"chi2/NDF = {fit.GetChisquare():.2f}/{fit.GetNDF()}", flush=True)
            else:
                print(f"CH{ch+1:02d}: {count:,} events; fit skipped/failed ({status})", flush=True)
            directory.cd()
            if hist.Write(hist.GetName(), ROOT.TObject.kOverwrite) <= 0:
                raise OSError(f"Cannot write CH{ch+1:02d}/{hist.GetName()}")
        if total != n_events:
            raise RuntimeError(f"Total event count mismatch: {total} != {n_events}")
        fout.Flush()
        if fout.TestBit(ROOT.TFile.kWriteError):
            raise OSError("ROOT reported a write error")
        fout.Close()
        fout = None
        os.replace(temporary_file, output_file)
        temporary_file = None
        print(f"Saved {total:,} events in {len(channels)} channel directories:", flush=True)
        print(output_file, flush=True)
    finally:
        if fout:
            fout.Close()
        fin.Close()
        if temporary_file and os.path.exists(temporary_file):
            os.remove(temporary_file)


def collect_files(path):
    if os.path.isfile(path):
        if os.path.basename(path).startswith("analysis_"):
            raise ValueError("Select the original input ROOT file, not an analysis output")
        return [path]
    return sorted(glob.glob(os.path.join(path, "**", "test_run*.root"), recursive=True))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path", nargs="?", default=".", help="ROOT file or directory")
    args = parser.parse_args()
    try:
        files = collect_files(args.path)
    except ValueError as exc:
        parser.error(str(exc))
    if not files:
        print("No test_run*.root files found.")
        return 1
    print(f"Found {len(files)} file(s).", flush=True)
    if not ROOT.gInterpreter.Declare(CPP):
        print("ERROR: Cannot compile the C++ splitter", file=sys.stderr)
        return 1
    failures = 0
    for path in files:
        try:
            process_file(path)
        except Exception as exc:
            failures += 1
            print(f"ERROR processing {path}: {exc}", file=sys.stderr)
    return int(failures > 0)


if __name__ == "__main__":
    sys.exit(main())
