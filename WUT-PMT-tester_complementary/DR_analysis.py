#!/usr/bin/env python3

import sys
import json
from pathlib import Path
from datetime import datetime

import numpy as np
from scipy.optimize import curve_fit
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch


# ============================================================
# CONFIGURATION
# ============================================================

BASE_DIR = Path(__file__).resolve().parent

OUTPUT_PNG = BASE_DIR / "dark_rates_hourly.png"
OUTPUT_PDF = BASE_DIR / "dark_rates_hourly.pdf"
OUTPUT_DIAG_PNG = BASE_DIR / "dark_rates_hourly_diagnostics.png"
OUTPUT_DIAG_PDF = BASE_DIR / "dark_rates_hourly_diagnostics.pdf"
OUTPUT_TREND_PNG = BASE_DIR / "dark_rates_hourly_trends.png"
OUTPUT_TREND_PDF = BASE_DIR / "dark_rates_hourly_trends.pdf"

CHANNELS = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19]
EM_BIN_SIZE = 180             # samples for local EM rejection
FIT_BIN_HOURS = 1.0           # maximum fitting-bin width (hours)
AUTO_FIT_BINNING = True        # False uses FIT_BIN_HOURS exactly
TARGET_FIT_BINS = 20           # aim for this many bins in short runs
MIN_FIT_POINTS = 10            # minimum valid averages for a 3-parameter fit
MIN_HOUR_COVERAGE = 0.5        # require at least half the expected samples
SHOW_RAW_IN_SUMMARY = False   # hourly points are easier to see without raw scatter
make_pdf = False              # True to generate PDFs as well as PNGs
LATE_WINDOW_HOURS = 2       # None disables the late-run diagnostic
MIN_LATE_BINS = 4             # desired minimum, capped by nominal bins in the tail
binning = EM_BIN_SIZE         # preserve the original EM helper interface
EM_THRESHOLD = 2.0

# Manual cuts in elapsed HOURS, applied to all channels.
# Start inclusive, end exclusive. Use [] to disable manual cuts.
# Example based on the previous screenshot; adjust for each run.
EXCLUDED_INTERVALS = []
MIN_VALID_PER_BIN = 2
DIAGNOSTIC_YSCALE = "log"   # set to "linear" if you want plots like your example screenshot

# Export all plots at 16:9; scale=80 gives 1280 x 720 px.
FIGURE_SCALE_PX = 80
PNG_DPI = 100
FIGURE_WIDTH_PX = 16 * FIGURE_SCALE_PX
FIGURE_HEIGHT_PX = 9 * FIGURE_SCALE_PX
FIGSIZE_16_9 = (FIGURE_WIDTH_PX / PNG_DPI, FIGURE_HEIGHT_PX / PNG_DPI)




# ============================================================
# MULTIPLICATIVE INVERSE MODEL
# ============================================================

def inverse_model(t, R_inf, A, tau):
    """
    Multiplicative inverse / 1/x model:

        R(t) = R_inf + A / (t + tau)
    """
    return R_inf + A / (t + tau)


# ============================================================
# READ JSON FILE
# ============================================================

def read_test_file(filename):
    path = Path(filename)
    print(f"\nReading {path}")

    with open(path, "r") as f:
        data = json.load(f)

    dark_run = data["tests"]["dark_run"]
    measurements = []

    for entry in dark_run["mon_log"]:
        timestamp = datetime.fromisoformat(entry["timestamp"])
        rates = {}

        for channel in CHANNELS:
            rates[channel] = (
                entry["channels"]
                .get(str(channel), {})
                .get("r_mon", np.nan)
            )

        measurements.append({
            "timestamp": timestamp,
            "rates": rates,
        })

    measurements.sort(key=lambda m: m["timestamp"])

    if not measurements:
        raise ValueError("No measurements found in dark_run.mon_log")

    start_time = measurements[0]["timestamp"]
    for m in measurements:
        m["elapsed_seconds"] = (m["timestamp"] - start_time).total_seconds()

    return measurements


# ============================================================
# BIN-MEDIAN EM SPIKE CLEANING + BIN SUMMARY
# ============================================================

def time_cut_mask(x, intervals=None):
    """Return the union of manual cuts without changing any timestamps."""
    if intervals is None:
        intervals = EXCLUDED_INTERVALS
    x_hours = np.asarray(x, dtype=float) / 3600.0
    mask = np.zeros(x_hours.shape, dtype=bool)
    for start, end in intervals:
        if not (np.isfinite(start) and np.isfinite(end) and 0 <= start < end):
            raise ValueError(f"Invalid excluded interval: {(start, end)}")
        mask |= (x_hours >= start) & (x_hours < end)
    return mask


def clean_and_bin_channel(x, y, bin_size=binning, threshold=EM_THRESHOLD,
                          min_valid=MIN_VALID_PER_BIN, cut_mask=None):
    """Apply manual cuts first, then reject samples above 2x local median.

    Original bin boundaries and elapsed times are preserved. Fully cut bins
    are omitted from the fit and represented by NaNs in the diagnostic trend.
    Raw data remain available for plotting.
    """
    x = np.asarray(x, dtype=float)
    y_raw = np.asarray(y, dtype=float).copy()
    if x.ndim != 1 or x.shape != y_raw.shape:
        raise ValueError("x and y must be equally sized 1D arrays")
    if bin_size < 1 or min_valid < 2 or threshold <= 0:
        raise ValueError("Invalid bin/filter settings")
    if cut_mask is None:
        cut_mask = time_cut_mask(x)
    cut_mask = np.asarray(cut_mask, dtype=bool)
    if cut_mask.shape != x.shape:
        raise ValueError("Cut mask has incorrect shape")

    y_raw[~np.isfinite(y_raw)] = np.nan
    y_clean = y_raw.copy()
    y_clean[cut_mask | ~np.isfinite(x)] = np.nan
    rejected_mask = np.zeros(len(y_raw), dtype=bool)
    excluded_mask = cut_mask & np.isfinite(y_raw) & np.isfinite(x)

    x_bin, y_bin, y_err = [], [], []
    diagnostic_x, diagnostic_median, diagnostic_mean = [], [], []

    for start in range(0, len(y_raw), bin_size):
        stop = min(start + bin_size, len(y_raw))
        xb = x[start:stop]
        block = y_clean[start:stop]  # view: edits update y_clean
        valid = np.isfinite(xb) & np.isfinite(block)

        finite_time = np.isfinite(xb)
        center = xb[finite_time].mean() if finite_time.any() else np.nan
        diagnostic_x.append(center)
        diagnostic_median.append(np.nan)
        diagnostic_mean.append(np.nan)

        if not valid.any():
            continue

        local_median = np.median(block[valid])
        diagnostic_median[-1] = local_median
        reject = valid & (block > threshold * local_median)
        rejected_mask[start:stop] = reject
        block[reject] = np.nan

        keep = np.isfinite(xb) & np.isfinite(block)
        if keep.sum() < min_valid:
            continue

        x_bin.append(xb[keep].mean())
        y_bin.append(block[keep].mean())
        y_err.append(max(block[keep].std(ddof=1), 0.1))
        diagnostic_mean[-1] = y_bin[-1]

    diagnostic_median = np.asarray(diagnostic_median, dtype=float)
    return {
        "y_raw": y_raw,
        "y_clean": y_clean,
        "rejected_mask": rejected_mask,
        "excluded_mask": excluded_mask,
        "x_bin": np.asarray(x_bin, dtype=float),
        "y_bin": np.asarray(y_bin, dtype=float),
        "y_err": np.asarray(y_err, dtype=float),
        "diagnostic_x": np.asarray(diagnostic_x, dtype=float),
        "median_bin": diagnostic_median,
        "threshold_bin": threshold * diagnostic_median,
        "diagnostic_mean": np.asarray(diagnostic_mean, dtype=float),
    }


# ============================================================
# HOURLY FIT BINS (AFTER EM CLEANING)
# ============================================================

def choose_fit_bin_hours(x):
    """Use a common bin width for all channels; retain 1 h for long runs.

    Short bins are aligned to the nominal EM block duration and contain at
    least two such blocks, allowing the existing block-based SEM calculation.
    Missing data or manual cuts may still reduce the number of usable bins.
    """
    if FIT_BIN_HOURS <= 0 or TARGET_FIT_BINS < MIN_FIT_POINTS:
        raise ValueError("Invalid adaptive fitting settings")
    if not AUTO_FIT_BINNING:
        return FIT_BIN_HOURS
    x = np.asarray(x, dtype=float)
    dt = np.diff(x)
    dt = dt[np.isfinite(dt) & (dt > 0)]
    if not len(dt):
        raise ValueError("Cannot infer sampling cadence")
    cadence = np.median(dt)
    duration = x[-1] - x[0] + cadence
    max_width = FIT_BIN_HOURS * 3600.0
    if duration >= TARGET_FIT_BINS * max_width:
        return FIT_BIN_HOURS
    block = EM_BIN_SIZE * cadence
    width = max(2, int(np.floor(duration / TARGET_FIT_BINS / block + 1e-9))) * block
    return min(max_width, width) / 3600.0


def bin_label(bin_hours):
    return f"{bin_hours * 60:g} min" if bin_hours < 1 else f"{bin_hours:g} h"


def bin_hourly(x, y_clean, bin_hours=FIT_BIN_HOURS,
               min_coverage=MIN_HOUR_COVERAGE, em_bin_size=EM_BIN_SIZE):
    """Fixed elapsed-time bins; no time compression across manual cuts.

    Average all retained raw samples. Estimate SEM from the scatter of
    short-block means rather than assuming independent one-second samples.
    Partial blocks are weighted by their retained sample counts.
    """
    x = np.asarray(x, dtype=float)
    y = np.asarray(y_clean, dtype=float)
    if x.ndim != 1 or x.shape != y.shape or len(x) < 2:
        raise ValueError("Need matching time/rate arrays with at least two samples")
    if not np.all(np.isfinite(x)) or np.any(np.diff(x) < 0):
        raise ValueError("Elapsed timestamps must be finite and sorted")
    if not (bin_hours > 0 and 0 <= min_coverage <= 1 and em_bin_size >= 2):
        raise ValueError("Invalid hourly bin settings")
    dt = np.diff(x)
    if not np.any(dt > 0):
        raise ValueError("Cannot infer sampling cadence from identical timestamps")
    cadence = np.median(dt[dt > 0])
    width = bin_hours * 3600.0
    expected = width / cadence
    ids = np.floor(x / width).astype(np.int64)
    boundaries = np.r_[0, np.flatnonzero(np.diff(ids)) + 1, len(x)]
    x_fit, y_fit, err_fit, counts, scatter = [], [], [], [], []
    trend_x = (np.arange(ids[-1] + 1) + 0.5) * width
    trend_y = np.full(len(trend_x), np.nan)
    trend_err = np.full(len(trend_x), np.nan)
    skipped = 0
    for start, stop in zip(boundaries[:-1], boundaries[1:]):
        indices = np.arange(start, stop)
        keep = np.isfinite(y[start:stop])
        indices = indices[keep]
        if len(indices) < max(2, min_coverage * expected):
            skipped += 1
            continue
        values = y[indices]
        # Independent-of-fit, original 180-sample blocks. A block crossing
        # an hour boundary contributes only samples within the current hour.
        block_ids = indices // em_bin_size
        splits = np.r_[0, np.flatnonzero(np.diff(block_ids)) + 1, len(indices)]
        weights = np.diff(splits).astype(float)
        means = np.add.reduceat(values, splits[:-1]) / weights
        if len(means) < 2:
            skipped += 1
            continue
        average = values.mean()
        total = weights.sum()
        sum_w2 = np.sum(weights ** 2)
        n_eff = total ** 2 / sum_w2
        variance = np.sum(weights * (means - average) ** 2) / (total - sum_w2 / total)
        sem = max(np.sqrt(max(variance, 0.0) / n_eff), 0.1)
        center = x[indices].mean()
        x_fit.append(center)
        y_fit.append(average)
        err_fit.append(sem)
        counts.append(len(indices))
        scatter.append(values.std(ddof=1))
        hour_id = ids[start]
        trend_x[hour_id] = center
        trend_y[hour_id] = average
        trend_err[hour_id] = sem
    return dict(x=np.asarray(x_fit), y=np.asarray(y_fit), err=np.asarray(err_fit),
                counts=np.asarray(counts), raw_std=np.asarray(scatter),
                trend_x=trend_x, trend_y=trend_y, trend_err=trend_err,
                cadence=cadence, skipped=skipped, bin_hours=bin_hours)


# ============================================================
# LATE-RUN RATE (DESCRIPTIVE, NOT AN ASYMPTOTIC FIT)
# ============================================================

def late_rate_summary(hourly, run_end_s, window_hours=None):
    """Median and central 68% range of observed hourly means in the tail.

    Use a common elapsed-time window ending at the last recorded timestamp.
    The percentile range describes variability, not uncertainty of the median.
    """
    if window_hours is None:
        return None
    if not np.isfinite(window_hours) or window_hours <= 0:
        raise ValueError("LATE_WINDOW_HOURS must be positive or None")
    x = hourly["x"]
    y = hourly["y"]
    start_s = max(0.0, run_end_s - window_hours * 3600.0)
    mask = (np.isfinite(x) & np.isfinite(y) & (y > 0)
            & (x >= start_s) & (x <= run_end_s))
    values = y[mask]
    # Do not require more bins than can fit in the requested tail.
    # Still require at least two whenever the window can contain two.
    bin_seconds = hourly["bin_hours"] * 3600.0
    nominal_bins = max(1, int(np.floor((run_end_s - start_s + hourly["cadence"]) / bin_seconds + 1e-9)))
    required = min(max(1, MIN_LATE_BINS), nominal_bins)
    if len(values) < required:
        return None
    p16, median, p84 = np.percentile(values, [16, 50, 84])
    return dict(median=float(median), p16=float(p16), p84=float(p84),
                n=len(values), start_s=start_s, end_s=run_end_s)


def save_figure(fig, output_png, output_pdf=None):
    """Save every figure using the common 16:9 export size."""
    fig.set_size_inches(*FIGSIZE_16_9, forward=True)
    with plt.rc_context({"savefig.bbox": None}):
        fig.savefig(output_png, dpi=PNG_DPI, bbox_inches=None)
    print(f"  {output_png}")
    if make_pdf and output_pdf is not None:
        with plt.rc_context({"savefig.bbox": None}):
            fig.savefig(output_pdf, format="pdf", bbox_inches=None)
        print(f"  {output_pdf}")


# ============================================================
# REDUCED CHI SQUARE
# ============================================================

def calculate_reduced_chi_square(y, y_pred, y_err, n_parameters):
    residuals = (y - y_pred) / y_err
    chi2 = np.sum(residuals ** 2)
    ndf = len(y) - n_parameters

    if ndf <= 0:
        return np.nan

    return chi2 / ndf


# ============================================================
# FIT CHANNEL
# ============================================================

def fit_channel(x, y, channel, y_err):
    print()
    print(f"CH{channel:02d}")
    print("=" * 60)

    valid = (
        np.isfinite(x)
        & np.isfinite(y)
        & np.isfinite(y_err)
        & (y > 0)
        & (y_err > 0)
    )

    x_valid = x[valid]
    y_valid = y[valid]
    err_valid = y_err[valid]

    if len(x_valid) < MIN_FIT_POINTS:
        print(f"Not enough fitting points: {len(x_valid)}/{MIN_FIT_POINTS}.")
        return None

    # Time zero remains the original run start, even if early data are cut.
    t_fit = x_valid.copy()

    y_fit = y_valid.copy()
    err_fit = err_valid.copy()

    R_initial = np.mean(y_fit[-10:])
    R_initial = max(R_initial, 0.01)

    excess_initial = max(y_fit[0] - R_initial, 0.1)
    tau_initial = max((t_fit[-1] - t_fit[0]) / 10.0, 1.0)
    A_initial = excess_initial * tau_initial

    try:
        inverse_params, inverse_cov = curve_fit(
            inverse_model,
            t_fit,
            y_fit,
            sigma=err_fit,
            absolute_sigma=True,
            p0=[R_initial, A_initial, tau_initial],
            bounds=([
                0.0,
                0.0,
                1e-6
            ], [
                np.inf,
                np.inf,
                np.inf
            ]),
            maxfev=200000
        )

        R_inf, A, tau = inverse_params

        parameter_errors = np.sqrt(np.maximum(np.diag(inverse_cov), 0.0))
        R_inf_err, A_err, tau_err = parameter_errors

        y_pred = inverse_model(t_fit, R_inf, A, tau)
        chi2_ndf = calculate_reduced_chi_square(y_fit, y_pred, err_fit, n_parameters=3)
        R_initial_fit = R_inf + A / tau

        print()
        print("Multiplicative inverse model:")
        print()
        print("    R(t) = R_inf + A / (t + tau)")
        print()
        print(f"    R_inf = {R_inf:.3f} ± {R_inf_err:.3f} Hz")
        print(f"    A     = {A:.3e} ± {A_err:.3e} Hz*s")
        print(f"    tau   = {tau:.3f} ± {tau_err:.3f} s")
        print(f"    tau   = {tau / 3600.0:.4f} ± {tau_err / 3600.0:.4f} h")
        print(f"    R(0)  = {R_initial_fit:.3f} Hz")
        print(f"    chi²/ndf = {chi2_ndf:.3f}")
        print(f"    Fitting points = {len(y_fit)}")
        slope = np.polyfit(t_fit / 3600.0, y_fit, 1, w=1.0 / err_fit)[0]
        poor_fit = bool(R_inf < 0.01 or tau > t_fit[-1] - t_fit[0]
                        or not np.isfinite(tau_err) or tau_err >= tau
                        or not np.isfinite(R_inf_err) or R_inf_err >= R_inf
                        or slope >= 0)
        if slope >= 0:
            print("    WARNING: no net decreasing trend; the decay model may be inappropriate.")
        if poor_fit:
            print("    WARNING: asymptote/time scale may be poorly constrained.")
        print()
        print("Covariance matrix:")
        print(inverse_cov)

        return {
            "channel": channel,
            "R_inf_Hz": R_inf,
            "R_inf_err_Hz": R_inf_err,
            "A_Hz_s": A,
            "A_err_Hz_s": A_err,
            "tau_s": tau,
            "tau_err_s": tau_err,
            "R_initial_Hz": R_initial_fit,
            "chi2_ndf": chi2_ndf,
            "t_start_s": 0.0,
            "poor_fit": poor_fit,
        }

    except Exception as e:
        print()
        print(f"Inverse fit failed: {e}")
        return None


# ============================================================
# MEDIAN DIAGNOSTIC PLOT
# ============================================================

def shade_cuts(ax, x_hours):
    """Shade only the portion of each manual cut inside the recorded run."""
    for start, end in EXCLUDED_INTERVALS:
        lo = max(start, x_hours[0])
        hi = min(end, x_hours[-1])
        if lo < hi:
            ax.axvspan(lo, hi, color="mediumpurple", alpha=0.16, zorder=0)


def make_median_diagnostic_plot(channel_results, output_png, output_pdf, fit_bin_hours):
    ncols = 5
    nrows = (len(CHANNELS) + ncols - 1) // ncols
    fig, axes = plt.subplots(nrows, ncols, figsize=FIGSIZE_16_9,
                             sharex=True, squeeze=False)
    axes = axes.ravel()
    legend_handles = [
        Line2D([0], [0], color="royalblue", marker="o", linestyle="none", label="Retained raw samples"),
        Line2D([0], [0], color="red", marker="o", linestyle="none", label="Rejected isolated spikes"),
        Line2D([0], [0], color="gray", marker="o", linestyle="none", label="Raw samples in manual cuts"),
        Patch(facecolor="mediumpurple", alpha=0.16, label="Excluded interval"),
        Line2D([0], [0], color="green", linewidth=1.5, label="Bin median"),
        Line2D([0], [0], color="darkorange", linestyle="--", label=f"{EM_THRESHOLD:g}x median threshold"),
        Line2D([0], [0], color="black", linewidth=0.8, label="Cleaned short-bin mean"),
        Line2D([0], [0], color="navy", marker="o", markersize=3, label="Fitting-bin mean"),
    ]

    for idx, channel in enumerate(CHANNELS):
        ax = axes[idx]
        r = channel_results[channel]
        x_hours = r["x_seconds"] / 3600.0
        raw = r["y_raw"]
        kept = np.isfinite(r["y_clean"])
        rejected = r["rejected_mask"]
        excluded = r["excluded_mask"]
        shade_cuts(ax, x_hours)

        ax.scatter(x_hours[excluded], raw[excluded], color="gray", s=1,
                   alpha=0.25, rasterized=True)
        ax.scatter(x_hours[kept], raw[kept], color="royalblue", s=1,
                   alpha=0.3, rasterized=True)
        ax.scatter(x_hours[rejected], raw[rejected], color="red", s=5,
                   alpha=0.7, rasterized=True)

        tx = r["diagnostic_x"] / 3600.0
        # NaNs break the trend lines across fully excluded bins.
        ax.plot(tx, r["median_bin"], color="green", linewidth=1.4, zorder=4)
        ax.plot(tx, r["threshold_bin"], color="darkorange", linestyle="--", linewidth=1.1, zorder=4)
        ax.plot(tx, r["diagnostic_mean"], color="black", linewidth=0.7, zorder=5)

        h = r["hourly"]
        ax.plot(h["trend_x"] / 3600.0, h["trend_y"], color="navy",
                marker="o", markersize=2, linewidth=1.0, zorder=6)

        n_raw = np.count_nonzero(np.isfinite(raw))
        n_cut = np.count_nonzero(excluded)
        n_spikes = np.count_nonzero(rejected)
        frac = 100.0 * (n_cut + n_spikes) / n_raw if n_raw else 0.0
        ax.text(0.98, 0.98,
                f"samples={n_raw}\ncut={n_cut} | spikes={n_spikes}\nremoved={frac:.2f}%",
                transform=ax.transAxes, va="top", ha="right", fontsize=7,
                bbox=dict(facecolor="white", alpha=0.8, edgecolor="none"))
        ax.set_title(f"CH{channel:02d}", fontsize=11, fontweight="bold")
        if idx % ncols == 0:
            ax.set_ylabel("Dark rate [Hz]", fontsize=9)
        if DIAGNOSTIC_YSCALE == "log" and np.any(raw > 0):
            ax.set_yscale("log")
        else:
            ax.set_ylim(bottom=0)
        ax.grid(True, linestyle=":", alpha=0.4)
        ax.tick_params(labelsize=8)

    for ax in axes[len(CHANNELS):]:
        ax.set_visible(False)
    fig.suptitle(f"Manual cuts + EM filtering ({EM_BIN_SIZE} samples, {EM_THRESHOLD:g}x median) + {bin_label(fit_bin_hours)} means",
                 fontsize=16, y=0.98)
    fig.supxlabel("Elapsed time [h]", y=0.075)
    fig.legend(handles=legend_handles, loc="lower center", ncol=4, fontsize=10,
               bbox_to_anchor=(0.5, 0.005))
    fig.tight_layout(rect=[0.015, 0.10, 0.99, 0.95], h_pad=1.2)
    print("\nDiagnostic plots saved:")
    save_figure(fig, output_png, output_pdf)


def make_hourly_trend_plot(channel_results, output_png, output_pdf, fit_bin_hours):
    """Linear, independently scaled hourly rates and fits per channel."""
    ncols = 5
    nrows = (len(CHANNELS) + ncols - 1) // ncols
    fig, axes = plt.subplots(nrows, ncols, figsize=FIGSIZE_16_9,
                             sharex=True, squeeze=False)
    axes = axes.ravel()
    for i, channel in enumerate(CHANNELS):
        ax = axes[i]
        r = channel_results[channel]
        h = r["hourly"]
        shade_cuts(ax, r["x_seconds"] / 3600.0)
        ax.plot(h["trend_x"] / 3600.0, h["trend_y"], color="royalblue",
                linewidth=0.7, alpha=0.75)
        ax.errorbar(h["x"] / 3600.0, h["y"], yerr=h["err"], fmt="o",
                    color="royalblue", markersize=2.8, linewidth=0.7, capsize=1.5)
        fit = r["fit"]
        if fit is not None:
            t = np.linspace(h["x"].min(), h["x"].max(), 600)
            pred = inverse_model(t, fit["R_inf_Hz"], fit["A_Hz_s"], fit["tau_s"])
            ax.plot(t / 3600.0, pred, color="darkorange", linewidth=1.6)
        title = f"CH{channel:02d} | {len(h['x'])} bins"
        if fit is not None and fit["poor_fit"]:
            title += " *"
        late = r.get("late")
        if late is not None:
            lo, hi = late["start_s"] / 3600.0, late["end_s"] / 3600.0
            ax.hlines(late["median"], lo, hi, color="seagreen",
                      linestyle="--", linewidth=1.6, zorder=5)
            title += f" | late: {late['median']:.1f} Hz"
        ax.set_title(title, fontsize=11, fontweight="bold")
        ax.set_ylabel("Dark rate [Hz]", fontsize=9)
        ax.ticklabel_format(axis="y", style="plain", useOffset=False)
        ax.grid(True, linestyle=":", alpha=0.4)
        ax.tick_params(labelsize=8)
    for ax in axes[len(CHANNELS):]:
        ax.set_visible(False)
    fig.suptitle(f"Per-channel dark-rate trends ({bin_label(fit_bin_hours)} means ± block-based SEM)", fontsize=16)
    fig.supxlabel("Elapsed time [h]", y=0.055)
    legend_handles = [Line2D([0], [0], color="royalblue", marker="o", label="Bin mean ± SEM"),
                      Line2D([0], [0], color="darkorange", label="Inverse fit"),
                      Patch(facecolor="mediumpurple", alpha=0.16, label="Manual time cut")]
    if LATE_WINDOW_HOURS is not None:
        legend_handles.append(Line2D([0], [0], color="seagreen", linestyle="--",
                                    label=f"Final up to {LATE_WINDOW_HOURS:g} h median (not asymptote)"))
    fig.legend(handles=legend_handles, loc="lower center", ncol=len(legend_handles),
               bbox_to_anchor=(0.5, 0.005))
    fig.text(0.5, 0.085, "* Poorly constrained inverse fit", ha="center", fontsize=8)
    fig.tight_layout(rect=[0.015, 0.12, 0.99, 0.95], h_pad=1.0)
    print("\nHourly trend plots saved:")
    save_figure(fig, output_png, output_pdf)


# ============================================================
# MAIN SUMMARY PLOT
# ============================================================

def make_summary_plot(measurements, output_png, output_pdf):
    x_seconds = np.array([m["elapsed_seconds"] for m in measurements], dtype=float)
    x_hours = x_seconds / 3600.0
    fit_bin_hours = choose_fit_bin_hours(x_seconds)
    print(f"Selected fitting bin: {bin_label(fit_bin_hours)}")

    fig, ax = plt.subplots(figsize=FIGSIZE_16_9)
    channel_results = {}
    cut_mask = time_cut_mask(x_seconds)
    shade_cuts(ax, x_hours)
    colors = plt.get_cmap("tab20")
    print(f"Manual intervals [h]: {EXCLUDED_INTERVALS}")
    print(f"Timestamps inside cuts: {cut_mask.sum()}/{len(x_seconds)} "
          f"({100 * cut_mask.mean():.2f}%)")

    for idx, channel in enumerate(CHANNELS):
        color = colors(idx % 20)
        y = np.array([m["rates"].get(channel, np.nan) for m in measurements], dtype=float)
        clean = clean_and_bin_channel(x_seconds, y, bin_size=binning,
                                      threshold=EM_THRESHOLD, cut_mask=cut_mask)

        clean["x_seconds"] = x_seconds
        channel_results[channel] = clean

        n_rejected = np.count_nonzero(clean["rejected_mask"] & np.isfinite(clean["y_raw"]))
        n_cut = np.count_nonzero(clean["excluded_mask"])
        print(f"CH{channel:02d}: manual cut={n_cut}; isolated spikes={n_rejected}; "
              f"kept bins={len(clean['x_bin'])}")

        hourly = bin_hourly(x_seconds, clean["y_clean"], bin_hours=fit_bin_hours)
        clean["hourly"] = hourly
        print(f"CH{channel:02d}: {len(hourly['x'])} fitting points; "
              f"{hourly['skipped']} low-coverage/empty bins skipped")
        fit = fit_channel(hourly["x"], hourly["y"], channel, hourly["err"])
        clean["fit"] = fit
        late = late_rate_summary(hourly, x_seconds[-1], LATE_WINDOW_HOURS)
        clean["late"] = late
        if late is not None:
            print(f"    R_late = {late['median']:.2f} Hz "
                  f"(16th–84th percentile: {late['p16']:.2f}–{late['p84']:.2f} Hz; "
                  f"{late['n']} bins in the final {(late['end_s'] - late['start_s']) / 3600.0:.2f} h)")
        elif LATE_WINDOW_HOURS is not None:
            print("    R_late unavailable: insufficient valid late-run bins.")

        # Report the measured late-run median directly below R_inf in the legend.
        late_label = ""
        if LATE_WINDOW_HOURS is not None:
            if late is not None:
                late_label = f"$R_{{\\mathrm{{late}}}}={late['median']:.1f}$ Hz\n"
            else:
                late_label = "$R_{\\mathrm{late}}$: unavailable\n"
        no_fit_label = f"CH{channel:02d}\n$R_{{\\infty}}$: no fit\n" + late_label.rstrip("\n")

        keep = np.isfinite(clean["y_clean"])
        if SHOW_RAW_IN_SUMMARY:
            ax.scatter(x_hours[keep], clean["y_clean"][keep], s=1, alpha=0.10,
                       color=color, rasterized=True)

        if len(hourly["x"]) > 0:
            ax.errorbar(hourly["x"] / 3600.0, hourly["y"], yerr=hourly["err"],
                        fmt="o", color=color, markersize=2.3, linewidth=0.6,
                        alpha=0.85, capsize=0, label=no_fit_label.rstrip("\n") if fit is None else None)

        if len(hourly["x"]) == 0:
            ax.plot([], [], color=color, marker="o", linestyle="none",
                    label=no_fit_label.rstrip("\n"))

        if fit is not None and len(hourly["x"]) > 0:
            R_inf = fit["R_inf_Hz"]
            R_inf_err = fit["R_inf_err_Hz"]
            A = fit["A_Hz_s"]
            tau = fit["tau_s"]
            tau_err = fit["tau_err_s"]

            t_plot_seconds = np.linspace(hourly["x"].min(), hourly["x"].max(), 1000)
            t_plot_fit = t_plot_seconds - fit["t_start_s"]
            y_plot = inverse_model(t_plot_fit, R_inf, A, tau)
            fit_flag = " *" if fit["poor_fit"] else ""

            ax.plot(
                t_plot_seconds / 3600.0,
                y_plot,
                color=color,
                linewidth=1.5,
                zorder=10,
                label=(
                    f"CH{channel:02d}\n"
                    f"$R_\\infty={R_inf:.0f}\\pm{R_inf_err:.0f}$ Hz{fit_flag}\n"
                    f"{late_label}"
                    f"$\\tau={tau / 3600.0:.3f}\\pm{tau_err / 3600.0:.3f}$ h"
                )
            )

    ax.set_xlabel("Elapsed time [h]", fontsize=14)
    ax.set_ylabel("Dark rate [Hz]", fontsize=14)
    ax.set_yscale("log" if SHOW_RAW_IN_SUMMARY else "linear")
    ax.grid(True, linestyle=":", alpha=0.5)
    ax.set_title(f"Dark rates: {bin_label(fit_bin_hours)} means and inverse fits")
    handles, labels = ax.get_legend_handles_labels()
    if handles:
        ax.legend(handles, labels, loc="upper left", bbox_to_anchor=(1.02, 1),
                  ncol=2, fontsize=9, frameon=True)
    if x_hours[-1] > x_hours[0]:
        ax.set_xlim(x_hours[0], x_hours[-1])
    fig.text(0.5, 0.012, "* Poorly constrained inverse fit; R_late is a measured rate, not an asymptote.", ha="center", fontsize=8)
    fig.tight_layout(rect=[0, 0.03, 1, 1])

    print("\nSummary plots saved:")
    save_figure(fig, output_png, output_pdf)

    make_median_diagnostic_plot(channel_results, OUTPUT_DIAG_PNG, OUTPUT_DIAG_PDF, fit_bin_hours)

    make_hourly_trend_plot(channel_results, OUTPUT_TREND_PNG, OUTPUT_TREND_PDF, fit_bin_hours)
    plt.show()


# ============================================================
# MAIN
# ============================================================

def main():
    print()
    print("==============================================")
    print(" Dark Rate Analysis")
    print("==============================================")
    print()
    print("Base directory:")
    print(f"  {BASE_DIR}")

    if len(sys.argv) != 2:
        print(f"Usage: python {Path(sys.argv[0]).name} DATA_FILE.json")
        sys.exit(1)

    print(f"EM bin: {EM_BIN_SIZE} samples; maximum fitting bin: {FIT_BIN_HOURS:g} hours; adaptive: {AUTO_FIT_BINNING}")
    print(f"PDF output: {make_pdf}")
    print(f"Plot canvas: {FIGURE_WIDTH_PX} x {FIGURE_HEIGHT_PX} px (16:9)")
    measurements = read_test_file(sys.argv[1])

    print()
    print(f"Total measurements: {len(measurements)}")

    make_summary_plot(measurements, OUTPUT_PNG, OUTPUT_PDF)

    print()
    print("==============================================")
    print(" Done")
    print("==============================================")


if __name__ == "__main__":
    main()
