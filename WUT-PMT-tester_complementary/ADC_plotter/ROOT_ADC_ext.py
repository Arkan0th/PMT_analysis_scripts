#!/usr/bin/env python3
"""Create a separate ROOT file with one directory per observed PMT channel."""

import argparse
import csv
import glob
import io
import math
import os
import sys
import tempfile

import ROOT

ROOT.gROOT.SetBatch(True)
ROOT.gStyle.SetOptStat(0)
ROOT.gStyle.SetOptFit(0)
ROOT.TH1.AddDirectory(False)

# The source file uses scalar Long64_t (/L) branches. The hot event loops
# run inside ROOT's C++ interpreter, not across the Python/C++ boundary.
CPP = r'''
#include <TTree.h>
#include <TLeaf.h>
#include <TH1D.h>
#include <TH2D.h>
#include <map>
#include <vector>
#include <string>
#include <memory>
#include <limits>
#include <iostream>
#include <stdexcept>
#include <algorithm>

namespace PMTFast {
using I = Long64_t;
struct Bounds {
    I lo = std::numeric_limits<I>::max();
    I hi = std::numeric_limits<I>::min();
    void add(I x) { lo = std::min(lo, x); hi = std::max(hi, x); }
};
struct Corr { int x, y; TH2D *h; };
struct Channel {
    std::unique_ptr<TH1D> raw;
    std::vector<Bounds> bounds;
    std::vector<TH1D*> hist;
    std::vector<Corr> corr;
    TH1D *adc = nullptr;
    TTree *copy = nullptr;
    I pedestal = 0;
    I count = 0;
};
class Scanner {
    TTree *tree;
    TLeaf *channel, *adc;
    std::vector<TLeaf*> leaves;
    std::vector<std::string> names;
    std::vector<I> offsets;
    std::map<I, Channel> channels;
    int start = -1, stop = -1;
    TLeaf *leaf(const std::string &name) {
        auto *p = tree->GetLeaf(name.c_str());
        if (!p || std::string(p->GetTypeName()) != "Long64_t" ||
            p->GetLeafCount() || p->GetLenStatic() != 1)
            throw std::runtime_error("Expected a scalar Long64_t branch: " + name);
        return p;
    }
    int index(const std::string &name) const {
        if (name == "adc_corr") return names.size();
        auto it = std::find(names.begin(), names.end(), name);
        if (it == names.end()) throw std::runtime_error("Unknown variable: " + name);
        return it - names.begin();
    }
    void values(std::vector<I> &v) const {
        for (size_t j = 0; j < leaves.size(); ++j)
            if (leaves[j]) v[j] = leaves[j]->GetValueLong64();
        if (start >= 0 && stop >= 0 && !leaves.empty() && !leaves.back())
            v[leaves.size()-1] = v[stop] - v[start];
    }
    void progress(const char *label, I done, I total) const {
        if (done == total || done % 1000000 == 0)
            std::cout << "  " << label << ": " << done << "/" << total
                      << " (" << (total ? 100.0*done/total : 100.0) << "%)" << std::endl;
    }
public:
    explicit Scanner(TTree *t): tree(t), channel(leaf("channel")), adc(leaf("adc")) {}
    void addVariable(const std::string &name) {
        if (name == "tdc_start") start = names.size();
        if (name == "tdc_stop") stop = names.size();
        if (name == "tdc_interval" && (start < 0 || stop < 0))
            throw std::runtime_error("tdc_interval requires start and stop first");
        names.push_back(name);
        leaves.push_back(name == "tdc_interval" ? nullptr : leaf(name));
        offsets.push_back(0);
    }
    void firstPass() {
        const I n = tree->GetEntries();
        std::vector<I> v(names.size());
        progress("Scan 1/2", 0, n);
        for (I i = 0; i < n; ++i) {
            if (tree->GetEntry(i) <= 0) throw std::runtime_error("Cannot read input event");
            const I ch = channel->GetValueLong64();
            auto &c = channels[ch];
            if (!c.raw) {
                auto suffix = std::to_string(ch+1);
                if (suffix.size() == 1) suffix = "0" + suffix;
                c.raw.reset(new TH1D(("adc_raw_ch"+suffix).c_str(),
                    ("Raw ADC CH"+std::to_string(ch+1)+";ADC (raw);Entries").c_str(),
                    4096, 0, 4096));
                c.raw->SetDirectory(nullptr);
                c.bounds.resize(names.size());
                c.hist.resize(names.size(), nullptr);
            }
            ++c.count;
            c.raw->Fill(adc->GetValueLong64());
            values(v);
            for (size_t j = 0; j < names.size(); ++j) c.bounds[j].add(v[j]);
            progress("Scan 1/2", i+1, n);
        }
    }
    std::vector<I> channelIDs() const {
        std::vector<I> result;
        for (const auto &p : channels) result.push_back(p.first);
        return result;
    }
    I count(I ch) { return channels.at(ch).count; }
    TH1D *rawHist(I ch) { return channels.at(ch).raw.get(); }
    I minimum(I ch, const std::string &name) { return channels.at(ch).bounds.at(index(name)).lo; }
    I maximum(I ch, const std::string &name) { return channels.at(ch).bounds.at(index(name)).hi; }
    void offset(const std::string &name, I x) { offsets.at(index(name)) = x; }
    void setADC(I ch, TH1D *h, I p) { auto &c = channels.at(ch); c.adc = h; c.pedestal = p; }
    void setHist(I ch, const std::string &name, TH1D *h) { channels.at(ch).hist.at(index(name)) = h; }
    void setCorr(I ch, const std::string &x, const std::string &y, TH2D *h) {
        channels.at(ch).corr.push_back({index(x), index(y), h});
    }
    void setCopy(I ch, TTree *t) { channels.at(ch).copy = t; }
    void secondPass() {
        const I n = tree->GetEntries();
        std::vector<I> v(names.size()+1);
        progress("Scan 2/2", 0, n);
        for (I i = 0; i < n; ++i) {
            if (tree->GetEntry(i) <= 0) throw std::runtime_error("Cannot read input event");
            auto &c = channels.at(channel->GetValueLong64());
            values(v);
            v.back() = adc->GetValueLong64() - c.pedestal;
            if (c.adc) c.adc->Fill(v.back());
            for (size_t j = 0; j < names.size(); ++j) {
                v[j] -= offsets[j]; // integer subtraction before conversion to double
                if (c.hist[j]) c.hist[j]->Fill(v[j]);
            }
            for (const auto &p : c.corr) p.h->Fill(v[p.x], v[p.y]);
            if (c.copy && c.copy->Fill() < 0) throw std::runtime_error("Cannot write channel event");
            progress("Scan 2/2", i+1, n);
        }
    }
};
}
'''


ADC_BITS = 12
ADC_MAX = 2 ** ADC_BITS
XRANGE = ADC_MAX // 2
ADC_REBIN = 4
HIST_BINS = 200
CORR_BINS = 128

VARIABLES = {
    "event_type": "Event type",
    "status": "Status (raw code)",
    "length": "Event length (raw)",
    "pmt_time": "PMT time (raw units)",
    "time_coarse": "Coarse time (raw units)",
    "time_fine": "Fine time (raw units)",
    "tdc_coarse": "TDC coarse (raw units)",
    "tdc_start": "TDC start (raw units)",
    "tdc_stop": "TDC stop (raw units)",
    "crc": "CRC (raw value)",
    "tdc_interval": "TDC stop - start (raw units)",
}
CORRELATIONS = {
    "adc_vs_time_fine": ("adc_corr", "time_fine"),
    "adc_vs_tdc_interval": ("adc_corr", "tdc_interval"),
    "tdc_start_vs_stop": ("tdc_start", "tdc_stop"),
    "adc_vs_pmt_time": ("pmt_time", "adc_corr"),
}


def branch_names(tree):
    return [b.GetName() for b in tree.GetListOfBranches()]


def write_tree_info(tree, stream):
    stream.write(f"\nTree: {tree.GetName()}  Entries: {tree.GetEntries()}\n")
    for branch in tree.GetListOfBranches():
        leaves = [f"{leaf.GetName()} ({leaf.GetTypeName()})"
                  for leaf in branch.GetListOfLeaves()]
        stream.write(f"  {branch.GetName():20s} {', '.join(leaves)}\n")


def axis_spec(low, high, max_bins=HIST_BINS):
    """Use unit-width bins for small integer ranges, otherwise bounded binning."""
    if isinstance(low, int) and isinstance(high, int):
        n = high - low + 1
        if abs(low) < 2**52 and abs(high) < 2**52:
            return min(n, max_bins), float(low) - 0.5, float(high) + 0.5
    low, high = float(low), float(high)
    if low == high:
        pad = max(0.5, abs(low) * 1e-12)
        return 1, low - pad, high + pad
    # Pad the upper edge to include the observed maximum in the histogram.
    pad = max((high - low) * 0.01, math.ulp(high))
    return max_bins, low, high + pad


def make_hist(name, title, low, high):
    n, xmin, xmax = axis_spec(low, high)
    return ROOT.TH1D(name, title, n, xmin, xmax)


def find_pedestal(hist):
    """Original weighted centroid in +/- 5 bins around the ADC maximum."""
    peak = hist.GetMaximumBin()
    if hist.GetBinContent(peak) <= 0:
        return None
    first = max(1, peak - 5)
    last = min(hist.GetNbinsX(), peak + 5)
    weight = sum(hist.GetBinContent(b) for b in range(first, last + 1))
    return sum(hist.GetBinCenter(b) * hist.GetBinContent(b)
               for b in range(first, last + 1)) / weight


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
    fit.SetParameters(initial.GetParameter(0), mu, sigma)
    result = hist.Fit(fit, "RQ0S", "", low, high)
    if (int(result) != 0 or fit.GetNDF() <= 0 or
            not all(math.isfinite(fit.GetParameter(i)) for i in range(3)) or
            fit.GetParameter(2) <= 0 or not math.isfinite(fit.GetParError(1))):
        hist.GetListOfFunctions().Clear()
        return None, f"final_fit_failed_{int(result)}"
    return fit, "OK"


def get_directory(parent, name):
    directory = parent.GetDirectory(name)
    if not directory:
        directory = parent.mkdir(name)
    if not directory:
        raise OSError(f"Cannot create ROOT directory {name}")
    return directory


def write_object(directory, obj, name=None):
    directory.cd()
    if obj.Write(name or obj.GetName(), ROOT.TObject.kOverwrite) <= 0:
        raise OSError(f"Could not write ROOT object {name or obj.GetName()}")


def write_text(directory, name, content):
    write_object(directory, ROOT.TObjString(content), name)


def save_plot(canvas, hist, directory, logy=False, fit=None,
              fit_status=None, correlation=False, logz=False, filename=None):
    canvas.cd()
    canvas.Clear()
    canvas.SetLogy(logy)
    canvas.SetLogz(logz)
    canvas.SetGrid(not logy and not correlation, not logy and not correlation)
    canvas.SetRightMargin(0.15 if correlation else 0.06)
    hist.SetLineColor(ROOT.kBlue)
    hist.SetLineWidth(2)
    if correlation:
        hist.Draw("COLZ")
    else:
        if logy:
            hist.SetMinimum(0.5)
        hist.Draw("HIST")
        legend = ROOT.TLegend(0.58, 0.62 if fit_status else 0.68, 0.88, 0.88)
        legend.SetBorderSize(0)
        legend.SetFillStyle(0)
        legend.AddEntry(hist, f"Entries = {int(hist.GetEntries())}", "l")
        if fit is not None:
            fit.SetLineColor(ROOT.kRed)
            fit.SetLineWidth(3)
            fit.SetNpx(1000)
            fit.Draw("SAME")
            legend.AddEntry(fit, "Gaussian fit", "l")
            legend.AddEntry(ROOT.nullptr, f"#mu = {fit.GetParameter(1):.2f}", "")
            legend.AddEntry(ROOT.nullptr, f"#sigma = {fit.GetParameter(2):.2f}", "")
            legend.AddEntry(ROOT.nullptr, f"#chi^2/ndf = {fit.GetChisquare():.1f}/{fit.GetNDF()}", "")
        elif fit_status:
            legend.AddEntry(ROOT.nullptr, "Fit unavailable", "")
        else:
            legend.AddEntry(ROOT.nullptr, f"Mean = {hist.GetMean():.4g}", "")
            legend.AddEntry(ROOT.nullptr, f"RMS = {hist.GetRMS():.4g}", "")
        legend.Draw()
    canvas.Modified()
    canvas.Update()
    write_object(directory, hist)
    canvas_name = filename or f"{hist.GetName()}_canvas"
    canvas.SetName(canvas_name)
    write_object(directory, canvas, canvas_name)
    canvas.Clear()


def process_file(input_file, hist_only=False):
    print(f"\nProcessing {input_file}", flush=True)
    fin = ROOT.TFile.Open(input_file, "READ")
    if not fin or fin.IsZombie():
        if fin:
            fin.Close()
        raise OSError(f"Cannot read {input_file}")
    output_file = os.path.join(os.path.dirname(os.path.abspath(input_file)),
                               "analysis_" + os.path.basename(input_file))
    canvas = None
    fout = None
    temporary_file = None
    try:
        tree = fin.Get("pmt_events")
        if not tree or not tree.InheritsFrom("TTree"):
            raise ValueError("No TTree 'pmt_events' found")
        led_tree = fin.Get("led_events")
        names = branch_names(tree)
        if not {"adc", "channel"}.issubset(names):
            raise ValueError("Missing required adc or channel branch")
        available = [n for n in VARIABLES if n != "tdc_interval" and n in names]
        missing = [n for n in VARIABLES if n != "tdc_interval" and n not in names]
        if missing:
            print("WARNING: Missing optional branches:", ", ".join(missing))
        if {"tdc_start", "tdc_stop"}.issubset(names):
            available.append("tdc_interval")
        print(f"Input events: {tree.GetEntries():,}", flush=True)
        info = io.StringIO()
        write_tree_info(tree, info)
        if led_tree and led_tree.InheritsFrom("TTree"):
            write_tree_info(led_tree, info)
        else:
            info.write("\nNo led_events TTree found.\n")

        # Pass 1: compiled scan, exact integer bounds and raw ADC.
        scanner = ROOT.PMTFast.Scanner(tree)
        for name in available:
            scanner.addVariable(name)
        scanner.firstPass()
        raw_channels = [int(ch) for ch in scanner.channelIDs()]
        if not raw_channels:
            print("WARNING: No PMT events")
        print("Channels:", [c + 1 for c in raw_channels], flush=True)
        raw_adc = {ch: scanner.rawHist(ch) for ch in raw_channels}
        bounds = {ch: {name: (int(scanner.minimum(ch, name)),
                              int(scanner.maximum(ch, name)))
                       for name in available} for ch in raw_channels}
        global_bounds = {name: (min(bounds[ch][name][0] for ch in raw_channels),
                                max(bounds[ch][name][1] for ch in raw_channels))
                         for name in available} if raw_channels else {}

        # Use a common run origin for pmt_time. For other exceptionally large
        # integer values, subtract a common origin before converting to double.
        offsets = {}
        for name, (low, high) in global_bounds.items():
            if name in available and (name == "pmt_time" or
                    (isinstance(low, int) and isinstance(high, int) and
                     max(abs(low), abs(high)) >= 2**52)):
                offsets[name] = low
        labels = dict(VARIABLES)
        labels["adc_corr"] = "ADC - pedestal (ADC counts)"
        for name in offsets:
            labels[name] += " minus run origin"
        info.write("\nHistogram offsets (subtract from raw value):\n")
        for name, offset in offsets.items():
            info.write(f"  {name}: {offset}\n")
        info.write("\nHistograms only; original event trees remain in the input file.\n" if hist_only else
                   "\nEach channel directory contains its own pmt_events tree with all original branches.\n")
        info.write("LED events, if present, remain a run-wide tree in the input file.\n")
        info.write("Display channel = raw channel + 1.\n")
        info.write("Timing units, counter rollover and status/CRC semantics are unverified.\n")
        info.write("TDC interval is stop - start, not a calibrated pulse width.\n")

        pedestals = {ch: find_pedestal(raw_adc[ch]) for ch in raw_channels}
        adc_hists = {}
        var_hists = {}
        corr_hists = {}
        for ch in raw_channels:
            suffix = f"ch{ch+1:02d}"
            if pedestals[ch] is not None:
                adc_hists[ch] = ROOT.TH1D(f"adc_{suffix}",
                    f"ADC CH{ch+1};ADC - pedestal corrected;Entries", XRANGE, 0, XRANGE)
            specs = {}
            for name in available:
                if name not in bounds[ch]:
                    continue
                low, high = bounds[ch][name]
                offset = offsets.get(name, 0)
                specs[name] = (low - offset, high - offset)
                var_hists[ch, name] = make_hist(f"{name}_{suffix}",
                    f"{name} CH{ch+1};{labels[name]};Entries", *specs[name])
            if ch in adc_hists:
                specs["adc_corr"] = (0, XRANGE - 1)
            for name, (x, y) in CORRELATIONS.items():
                if x not in specs or y not in specs:
                    continue
                # Correlation ADC range matches the corrected ADC spectrum.
                xs = (CORR_BINS, 0, XRANGE) if x == "adc_corr" else axis_spec(*specs[x], CORR_BINS)
                ys = (CORR_BINS, 0, XRANGE) if y == "adc_corr" else axis_spec(*specs[y], CORR_BINS)
                corr_hists[ch, name] = ROOT.TH2D(f"{name}_{suffix}",
                    f"{name} CH{ch+1};{labels[x]};{labels[y]}", *xs, *ys)

        # Write to a temporary file first, so an unsuccessful analysis cannot
        # destroy a previously completed output file.
        fd, temporary_file = tempfile.mkstemp(
            prefix=".pmt_analysis_", suffix=".root",
            dir=os.path.dirname(output_file))
        os.close(fd)
        fout = ROOT.TFile.Open(temporary_file, "RECREATE")
        if not fout or fout.IsZombie() or not fout.IsWritable():
            raise OSError(f"Cannot create {output_file}")

        # Prepare destination trees once, with all source branch addresses
        # shared by CloneTree(0). Each event is routed to exactly one clone.
        # Do not reset source branch addresses until the copies are complete.
        copies = {}
        print("Preparing output trees and histograms...", flush=True)
        tree.SetBranchStatus("*", 1)
        for name, value in offsets.items():
            scanner.offset(name, value)
        for ch in raw_channels:
            channel_dir = get_directory(fout, f"CH{ch+1:02d}")
            if not hist_only:
                channel_dir.cd()
                clone = tree.CloneTree(0)
                if not clone:
                    raise RuntimeError(f"CloneTree failed for channel {ch}")
                clone.SetName("pmt_events")
                clone.SetTitle(f"PMT events for CH{ch+1:02d} (raw channel {ch})")
                clone.SetDirectory(channel_dir)
                clone.SetBasketSize("*", 64 * 1024)
                clone.SetAutoFlush(-16 * 1024 * 1024)
                clone.SetAutoSave(0)
                ROOT.SetOwnership(clone, False)
                copies[ch] = clone
                scanner.setCopy(ch, clone)
            if ch in adc_hists:
                scanner.setADC(ch, adc_hists[ch], math.floor(pedestals[ch]))
            for name in available:
                if (ch, name) in var_hists:
                    scanner.setHist(ch, name, var_hists[ch, name])
            for name, (x, y) in CORRELATIONS.items():
                if (ch, name) in corr_hists:
                    scanner.setCorr(ch, x, y, corr_hists[ch, name])

        # Pass 2: fill all analysis objects and split the original events.
        scanner.secondPass()
        for ch, clone in copies.items():
            if clone.GetEntries() != scanner.count(ch):
                raise RuntimeError(f"Event count mismatch for channel {ch}")
            write_object(get_directory(fout, f"CH{ch+1:02d}"), clone)
        print("Saving plots and Gaussian fits...", flush=True)

        summary_dir = get_directory(fout, "summary")
        write_text(summary_dir, "branch_info", info.getvalue())
        canvas = ROOT.TCanvas("c_analysis", "", 900, 700)
        fit_header = "CH   Pedestal   Mean_corr  Sigma_mean  Sigma      Chi2     NDF  Fit_status\n"
        stats_header = ["channel", "raw_channel", "variable", "entries",
                        "raw_min", "raw_max", "hist_offset", "hist_mean",
                        "hist_rms", "underflow", "overflow"]
        run_fits = io.StringIO()
        run_fits.write(fit_header)
        run_stats = io.StringIO()
        run_writer = csv.writer(run_stats)
        run_writer.writerow(stats_header)

        for ch in raw_channels:
            display_ch = ch + 1
            channel_dir = get_directory(fout, f"CH{display_ch:02d}")
            correlation_dir = get_directory(channel_dir, "correlations")

            n_events = int(scanner.count(ch))
            print(f"CH {display_ch:02d}: {n_events:,} events", flush=True)

            pedestal = pedestals[ch]
            save_plot(canvas, raw_adc[ch], channel_dir, logy=True)
            if pedestal is None:
                fit_line = f"{display_ch:2d} nan nan nan nan nan 0 no_pedestal\n"
            else:
                hist = adc_hists[ch]
                hist.Rebin(ADC_REBIN)
                fit, status = fit_main_peak(hist)
                if fit is not None:
                    mean, sigma = fit.GetParameter(1), fit.GetParameter(2)
                    sigma_mean = fit.GetParError(1)
                    chi2, ndf = fit.GetChisquare(), fit.GetNDF()
                else:
                    mean = sigma = sigma_mean = chi2 = float("nan")
                    ndf = 0
                fit_line = (f"{display_ch:2d} {pedestal:10.2f} {mean:10.2f} "
                            f"{sigma_mean:10.2f} {sigma:10.2f} {chi2:10.2f} "
                            f"{ndf:5d} {status}\n")
                print(f"  pedestal={pedestal:.2f} ADC, mean={mean:.2f}, "
                      f"sigma={sigma:.2f}, fit={status}")
                save_plot(canvas, hist, channel_dir, logy=True, fit=fit,
                          fit_status=status, filename=f"{hist.GetName()}_fit")
            write_text(channel_dir, "fit_parameters", fit_header + fit_line)
            run_fits.write(fit_line)

            stats = io.StringIO()
            writer = csv.writer(stats)
            writer.writerow(stats_header)
            for name in available:
                hist = var_hists.get((ch, name))
                if hist is None:
                    continue
                save_plot(canvas, hist, channel_dir)
                low, high = bounds[ch][name]
                row = [display_ch, ch, name, int(hist.GetEntries()), low, high,
                       offsets.get(name, 0), hist.GetMean(), hist.GetRMS(),
                       hist.GetBinContent(0), hist.GetBinContent(hist.GetNbinsX() + 1)]
                writer.writerow(row)
                run_writer.writerow(row)
            write_text(channel_dir, "variable_summary", stats.getvalue())
            for name in CORRELATIONS:
                hist = corr_hists.get((ch, name))
                if hist is not None:
                    save_plot(canvas, hist, correlation_dir,
                              correlation=True, logz=True)

        write_text(summary_dir, "fit_parameters", run_fits.getvalue())
        write_text(summary_dir, "variable_summary", run_stats.getvalue())
        fout.Flush()
        fout.Close()
        fout = None
        os.replace(temporary_file, output_file)
        temporary_file = None
        print(f"Saved {len(raw_channels)} channel directories in {output_file}")
    finally:
        if canvas:
            canvas.Close()
        if fout:
            fout.Close()
        fin.Close()
        if temporary_file and os.path.exists(temporary_file):
            os.remove(temporary_file)


def collect_files(path):
    if os.path.isfile(path):
        if os.path.basename(path).startswith("analysis_"):
            raise ValueError("Please select an original input ROOT file, not an analysis output.")
        return [path]
    return sorted(glob.glob(os.path.join(path, "**", "test_run*.root"), recursive=True))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path", nargs="?", default=".", help="ROOT file or directory")
    parser.add_argument("--hist-only", action="store_true",
                        help="Do not duplicate raw channel event trees")
    args = parser.parse_args()
    files = collect_files(args.path)
    if not files:
        print("No test_run*.root files found.")
        return 1
    print(f"Found {len(files)} file(s).", flush=True)
    if not ROOT.gInterpreter.Declare(CPP):
        print("ERROR: Cannot compile the ROOT C++ event scanner", file=sys.stderr)
        return 1
    failures = 0
    for path in files:
        try:
            process_file(path, hist_only=args.hist_only)
        except Exception as exc:
            failures += 1
            print(f"ERROR processing {path}: {exc}", file=sys.stderr)
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
