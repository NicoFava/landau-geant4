#!/usr/bin/env python3
"""Sanity-check script for Geant4 Silicon Landau telescope CSV ntuples.

Loads single-file or Geant4 multi-threaded CSV outputs (*_t*.csv), optionally
applies offline Gaussian electronic noise smearing and coincidence thresholds,
computes Landau MPV / median statistics on 1, 2, and 3 planes, and optionally
saves a diagnostic PNG plot.
"""

from __future__ import annotations

import argparse
import glob
import os
import sys
from typing import List, Tuple

import numpy as np


def resolve_csv_files(input_spec: str) -> List[str]:
    """Resolve a prefix, glob pattern, or direct CSV path to a sorted list of files."""
    if os.path.isfile(input_spec):
        return [input_spec]

    candidates = sorted(glob.glob(input_spec))
    if not candidates and not input_spec.endswith(".csv"):
        candidates = sorted(glob.glob(f"{input_spec}*.csv"))

    # Filter out empty files or header-only files
    return [f for f in candidates if os.path.isfile(f)]


def load_ntuple_csv(files: List[str]) -> np.ndarray:
    """Load and concatenate Geant4 CSV ntuple files (skipping '#' comment lines)."""
    chunks = []
    for path in files:
        with open(path, "r", encoding="utf-8") as fh:
            data_lines = [line for line in fh if line.strip() and not line.lstrip().startswith("#")]
        if not data_lines:
            continue
        arr = np.loadtxt(data_lines, delimiter=",")
        arr = np.atleast_2d(arr)
        if arr.shape[1] != 4:
            raise ValueError(f"Expected 4 columns in {path}, found {arr.shape[1]}")
        chunks.append(arr)

    if not chunks:
        raise RuntimeError("No event rows found in input CSV files.")

    data = np.vstack(chunks)
    event_ids = data[:, 0].astype(np.int64)
    if len(np.unique(event_ids)) != len(event_ids):
        raise ValueError("Duplicate event_id values detected across CSV files!")
    return data


def estimate_mpv(values: np.ndarray, lo: float, hi: float, bin_width: float = 2.0) -> float:
    """Estimate Most Probable Value (MPV) via smoothed histogram peak + parabolic fit."""
    sel = values[(values >= lo) & (values <= hi)]
    if sel.size < 20:
        return float("nan")

    nbins = max(20, int(round((hi - lo) / bin_width)))
    counts, edges = np.histogram(sel, bins=nbins, range=(lo, hi))
    centers = 0.5 * (edges[:-1] + edges[1:])

    # Mild 3-bin kernel smoothing to suppress bin-to-bin Poisson jitter
    kernel = np.array([0.25, 0.5, 0.25])
    smooth = np.convolve(counts.astype(float), kernel, mode="same")
    idx = int(np.argmax(smooth))

    # Local 3-point parabolic refinement around peak bin
    if 0 < idx < len(smooth) - 1:
        y0, y1, y2 = smooth[idx - 1], smooth[idx], smooth[idx + 1]
        denom = y0 - 2.0 * y1 + y2
        if denom < 0.0:
            delta = 0.5 * (y0 - y2) / denom
            delta = float(np.clip(delta, -0.5, 0.5))
            return float(centers[idx] + delta * (edges[1] - edges[0]))

    return float(centers[idx])


def summarize(name: str, arr: np.ndarray, lo: float, hi: float, bin_w: float) -> Tuple[int, float, float, float]:
    n = int(arr.size)
    if n == 0:
        return 0, float("nan"), float("nan"), float("nan")
    mpv = estimate_mpv(arr, lo, hi, bin_width=bin_w)
    med = float(np.median(arr))
    q90 = float(np.percentile(arr, 90))
    print(f"  {name:<26s} | N = {n:7d} | MPV = {mpv:6.1f} keV | Mediana = {med:6.1f} keV | P90 = {q90:6.1f} keV")
    return n, mpv, med, q90


def make_diagnostic_plot(
    save_path: str,
    title_prefix: str,
    p1: np.ndarray,
    p2: np.ndarray,
    p3: np.ndarray,
    thr: float,
    mpv_vals: Tuple[float, float, float],
) -> None:
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError as exc:
        print(f"[WARN] matplotlib non disponibile, salto il plot: {exc}", file=sys.stderr)
        return

    m1 = p1 > thr
    m2 = m1 & (p2 > thr)
    m3 = m2 & (p3 > thr)

    fig, axes = plt.subplots(1, 2, figsize=(12.5, 4.8), constrained_layout=True)

    # Left panel: single-plane distributions (inclusive P1 vs triple-coincidence P1)
    ax = axes[0]
    bins_single = np.linspace(0, 300, 151)
    ax.hist(p1[m1], bins=bins_single, histtype="step", lw=1.6, density=True, label=f"P1 inclusivo (N={m1.sum()})")
    ax.hist(p2[p2 > thr], bins=bins_single, histtype="step", lw=1.2, ls="--", density=True, label=f"P2 inclusivo (N={(p2 > thr).sum()})")
    ax.hist(p1[m3], bins=bins_single, histtype="step", lw=1.8, density=True, label=f"P1 in tripla coinc. (N={m3.sum()})")
    ax.set_xlabel("Energia depositata [keV]")
    ax.set_ylabel("Densita di probabilita [1/keV]")
    ax.set_title(f"{title_prefix} — Singolo piano (200 um Si)")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8.5)

    # Right panel: 1, 2, and 3 planes summed with coincidence cuts
    ax = axes[1]
    bins_sum = np.linspace(0, 600, 151)
    ax.hist(p1[m1], bins=bins_sum, histtype="step", lw=1.6, density=True,
            label=f"1 piano P1 (200 um) | MPV={mpv_vals[0]:.1f} keV")
    ax.hist((p1 + p2)[m2], bins=bins_sum, histtype="step", lw=1.6, density=True,
            label=f"2 piani P1+P2 (400 um) | MPV={mpv_vals[1]:.1f} keV")
    ax.hist((p1 + p2 + p3)[m3], bins=bins_sum, histtype="step", lw=1.6, density=True,
            label=f"3 piani P1+P2+P3 (600 um) | MPV={mpv_vals[2]:.1f} keV")
    for val in mpv_vals:
        if np.isfinite(val):
            ax.axvline(val, ls=":", lw=1.1, alpha=0.75)
    ax.set_xlabel("Energia depositata sommata [keV]")
    ax.set_ylabel("Densita di probabilita [1/keV]")
    ax.set_title(f"{title_prefix} — Scaling 1, 2, 3 piani (soglia {thr:g} keV)")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8.5)

    out_dir = os.path.dirname(save_path)
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
    fig.savefig(save_path, dpi=150)
    plt.close(fig)
    print(f"Plot diagnostico salvato in: {save_path}")


def main() -> int:
    parser = argparse.ArgumentParser(description="Sanity check for Geant4 Silicon Landau CSV output.")
    parser.add_argument("--input", required=True, help="CSV file, glob pattern, or prefix (e.g. output/sr90)")
    parser.add_argument("--threshold-keV", type=float, default=5.0, help="Offline coincidence threshold per plane [keV]")
    parser.add_argument("--sigma-keV", type=float, default=0.0, help="Optional Gaussian electronic noise sigma [keV]")
    parser.add_argument("--seed", type=int, default=42, help="RNG seed for optional noise smearing")
    parser.add_argument("--save-plot", default=None, help="Optional path to save diagnostic PNG plot")
    args = parser.parse_args()

    files = resolve_csv_files(args.input)
    if not files:
        print(f"[ERROR] Nessun file CSV trovato per: {args.input}", file=sys.stderr)
        return 1

    data = load_ntuple_csv(files)
    p1 = data[:, 1].copy()
    p2 = data[:, 2].copy()
    p3 = data[:, 3].copy()

    if args.sigma_keV > 0.0:
        rng = np.random.default_rng(args.seed)
        p1 += rng.normal(0.0, args.sigma_keV, size=p1.shape)
        p2 += rng.normal(0.0, args.sigma_keV, size=p2.shape)
        p3 += rng.normal(0.0, args.sigma_keV, size=p3.shape)

    thr = args.threshold_keV
    m1 = p1 > thr
    m2 = m1 & (p2 > thr)
    m3 = m2 & (p3 > thr)

    print(f"=== Sanity Check: {args.input} ===")
    print(f"File CSV caricati: {len(files)} | Eventi non nulli totali: {len(data)}")
    print(f"Soglia offline: {thr:.1f} keV | Smearing gaussiano sigma: {args.sigma_keV:.2f} keV")
    print("-" * 88)

    _, mpv1, _, _ = summarize("P1 (200 um, inclusivo)", p1[m1], 20.0, 220.0, 2.0)
    summarize("P2 (200 um, inclusivo)", p2[p2 > thr], 20.0, 220.0, 2.0)
    summarize("P3 (200 um, inclusivo)", p3[p3 > thr], 20.0, 220.0, 2.0)
    summarize("P1 (in tripla P1&P2&P3)", p1[m3], 20.0, 220.0, 2.0)
    _, mpv2, _, _ = summarize("P1+P2 (400 um, coinc. 2)", (p1 + p2)[m2], 40.0, 420.0, 3.0)
    _, mpv3, _, _ = summarize("P1+P2+P3 (600 um, coinc. 3)", (p1 + p2 + p3)[m3], 60.0, 620.0, 4.0)
    print("-" * 88)

    # Consistency check: monotonic MPV scaling across 1 -> 2 -> 3 planes
    scaling_ok = np.isfinite(mpv1) and np.isfinite(mpv2) and np.isfinite(mpv3) and (mpv1 < mpv2 < mpv3)
    print(f"Scaling MPV (1 -> 2 -> 3 piani): {mpv1:.1f} -> {mpv2:.1f} -> {mpv3:.1f} keV  [{'OK' if scaling_ok else 'FAIL'}]")

    if args.save_plot:
        title_prefix = os.path.basename(args.input.rstrip("/"))
        make_diagnostic_plot(args.save_plot, title_prefix, p1, p2, p3, thr, (mpv1, mpv2, mpv3))

    return 0 if scaling_ok else 2


if __name__ == "__main__":
    raise SystemExit(main())
