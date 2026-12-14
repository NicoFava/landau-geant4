#!/usr/bin/env python3
"""Minimal, report-ready plots for the Silicon Landau lab report.

Reads the existing high-statistics 90Sr/90Y Geant4 simulation
(output/sr90_highstat_nt_edep_t*.csv) and generates 3 clean single-panel
figures (both PNG at 300 dpi and vector PDF) plus a short key-numbers summary
in output/relazione/.
"""

from __future__ import annotations

import argparse
import glob
import os
from typing import List, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import curve_fit
from scipy.stats import landau


# Precomputed Gaussian kernel and high-precision SciPy Landau lookup table
_U_NORM = np.linspace(-5.0, 5.0, 61)
_W_NORM = np.exp(-0.5 * _U_NORM**2)
_W_NORM /= np.sum(_W_NORM)

_LANDAU_Z = np.concatenate([
    np.linspace(-6.0, 25.0, 6201),
    np.linspace(25.05, 200.0, 3500),
    np.linspace(200.5, 1000.0, 1600),
])
_LANDAU_PDF = landau.pdf(_LANDAU_Z)
_LANDAU_MODE = float(_LANDAU_Z[int(np.argmax(_LANDAU_PDF))])


def load_csv_prefix(prefix: str) -> np.ndarray:
    files = [prefix] if os.path.isfile(prefix) else sorted(glob.glob(f"{prefix}*.csv"))
    if not files:
        raise FileNotFoundError(f"Nessun file CSV trovato per: {prefix}")
    chunks = []
    for path in files:
        with open(path, "r", encoding="utf-8") as fh:
            lines = [ln for ln in fh if ln.strip() and not ln.lstrip().startswith("#")]
        if lines:
            chunks.append(np.atleast_2d(np.loadtxt(lines, delimiter=",")))
    return np.vstack(chunks)


def langaus_pdf(x: np.ndarray, amp: float, x0: float, eta: float, sigma_g: float) -> np.ndarray:
    x_arr = np.asarray(x, dtype=float)
    eta = max(float(eta), 1e-3)
    sigma_g = max(float(sigma_g), 0.0)
    t = x_arr[:, None] - sigma_g * _U_NORM[None, :]
    vals = np.interp((t - x0) / eta, _LANDAU_Z, _LANDAU_PDF, left=0.0, right=0.0)
    return amp * np.sum(vals * _W_NORM[None, :], axis=1) / eta


def find_mpv(x0: float, eta: float, sigma_g: float) -> float:
    approx = x0 + _LANDAU_MODE * eta
    xg = np.linspace(approx - 4.0 * (eta + sigma_g), approx + 8.0 * (eta + sigma_g), 1001)
    yg = langaus_pdf(xg, 1.0, x0, eta, sigma_g)
    i = int(np.argmax(yg))
    if 0 < i < len(yg) - 1:
        y0, y1, y2 = yg[i - 1], yg[i], yg[i + 1]
        denom = y0 - 2.0 * y1 + y2
        delta = 0.5 * (y0 - y2) / denom if denom < 0 else 0.0
        return float(xg[i] + np.clip(delta, -0.5, 0.5) * (xg[1] - xg[0]))
    return float(xg[i])


def fit_langaus_simple(
    values: np.ndarray,
    fit_range: Tuple[float, float],
    bin_width: float,
) -> Tuple[np.ndarray, float, float]:
    """Fit Langaus to binned counts; returns (popt, mpv_keV, actual_bin_width)."""
    lo, hi = fit_range
    nbins = max(25, int(round((hi - lo) / bin_width)))
    counts, edges = np.histogram(values, bins=nbins, range=(lo, hi))
    centers = 0.5 * (edges[:-1] + edges[1:])
    bw = float(edges[1] - edges[0])

    mask = counts >= 5
    xf, yf = centers[mask], counts[mask].astype(float)
    yerr = np.sqrt(yf)

    peak_guess = float(centers[int(np.argmax(counts))])
    sel = values[(values >= lo) & (values <= hi)]
    iqr = float(np.percentile(sel, 75) - np.percentile(sel, 25))
    eta0 = max(2.0, 0.28 * iqr)
    sig0 = max(1.5, 0.18 * iqr)
    x0_init = peak_guess - _LANDAU_MODE * eta0
    amp0 = float(np.sum(counts) * bw)

    bounds = (
        [0.0, max(0.0, peak_guess - 35.0), 0.5, 0.0],
        [np.inf, peak_guess + 60.0, 120.0, 120.0],
    )
    popt, _ = curve_fit(
        langaus_pdf, xf, yf, p0=[amp0, x0_init, eta0, sig0],
        sigma=yerr, absolute_sigma=True, bounds=bounds, maxfev=15000,
    )
    if popt[3] < 0.25:
        popt3, _ = curve_fit(
            lambda xv, a, x0, e: langaus_pdf(xv, a, x0, e, 0.0),
            xf, yf, p0=[popt[0], popt[1], popt[2]],
            sigma=yerr, absolute_sigma=True,
            bounds=([0.0, bounds[0][1], 0.5], [np.inf, bounds[1][1], 120.0]),
            maxfev=15000,
        )
        popt = np.array([popt3[0], popt3[1], popt3[2], 0.0], dtype=float)

    mpv = find_mpv(popt[1], popt[2], popt[3])
    return popt, mpv, bw


def setup_style() -> None:
    plt.rcParams.update({
        "font.size": 11,
        "axes.titlesize": 12.5,
        "axes.labelsize": 11.5,
        "legend.fontsize": 10,
        "xtick.labelsize": 10,
        "ytick.labelsize": 10,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })


def save_both(fig: plt.Figure, out_dir: str, stem: str) -> None:
    fig.savefig(os.path.join(out_dir, f"{stem}.png"), dpi=300)
    fig.savefig(os.path.join(out_dir, f"{stem}.pdf"))
    plt.close(fig)


def plot_curve_with_fit(
    ax: plt.Axes,
    values: np.ndarray,
    bins: np.ndarray,
    popt: np.ndarray,
    fit_bw: float,
    mpv: float,
    color: str,
    label: str,
    x_curve_range: Tuple[float, float],
    ls: str = "-",
) -> None:
    counts, edges = np.histogram(values, bins=bins)
    bw_plot = float(edges[1] - edges[0])
    n_plot = float(np.sum(counts))
    dens = counts / (n_plot * bw_plot)

    # Light filled histogram + thin outline
    ax.stairs(dens, edges, fill=True, color=color, alpha=0.14)
    ax.stairs(dens, edges, fill=False, color=color, lw=0.9, alpha=0.55)

    # Smooth Langaus fit curve scaled consistently to [1/keV]
    xd = np.linspace(x_curve_range[0], x_curve_range[1], 700)
    yd = langaus_pdf(xd, popt[0] / (n_plot * fit_bw), popt[1], popt[2], popt[3])
    ax.plot(xd, yd, color=color, ls=ls, lw=2.2, label=f"{label}  (MPV = {mpv:.1f} keV)")
    ax.axvline(mpv, color=color, ls=":", lw=1.2, alpha=0.75)


def main() -> int:
    parser = argparse.ArgumentParser(description="Generate 3 clean report-ready figures in output/relazione/.")
    parser.add_argument("--input", default="output/sr90_highstat", help="Prefix for 90Sr/90Y CSV files")
    parser.add_argument("--threshold-keV", type=float, default=10.0, help="Offline coincidence threshold [keV]")
    parser.add_argument("--out-dir", default="output/relazione", help="Dedicated output folder for report figures")
    args = parser.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)
    setup_style()

    data = load_csv_prefix(args.input)
    p1, p2, p3 = data[:, 1], data[:, 2], data[:, 3]
    thr = args.threshold_keV

    m12 = (p1 > thr) & (p2 > thr)
    m123 = m12 & (p3 > thr)
    m_ideal = (p1 > thr) & (p3 > thr) & (p2 > 0.0)  # Ideal 3-plane: trigger P1 & P3, unbiased on P2

    summary_lines: List[str] = [
        "Numeri chiave per la relazione (simulazione Geant4, sorgente 90Sr/90Y, Si 200 um/piano)",
        f"Soglia di coincidenza offline: {thr:g} keV",
        "-" * 78,
    ]

    # -------------------------------------------------------------------------
    # Figura 1: 1 piano (200 um) vs 2 piani (400 um) vs 3 piani (600 um)
    # -------------------------------------------------------------------------
    s1 = p1[m123]
    s2 = (p1 + p2)[m123]
    s3 = (p1 + p2 + p3)[m123]

    popt_1, mpv_1, bw_1 = fit_langaus_simple(s1, (25.0, 180.0), 2.5)
    popt_2, mpv_2, bw_2 = fit_langaus_simple(s2, (60.0, 320.0), 4.0)
    popt_3, mpv_3, bw_3 = fit_langaus_simple(s3, (100.0, 460.0), 5.0)

    fig, ax = plt.subplots(figsize=(8.2, 4.9), constrained_layout=True)
    bins_fig1 = np.linspace(0.0, 480.0, 121)  # 4 keV/bin
    plot_curve_with_fit(ax, s1, bins_fig1, popt_1, bw_1, mpv_1, "#1f77b4", "1 piano (200 µm)", (15.0, 260.0))
    plot_curve_with_fit(ax, s2, bins_fig1, popt_2, bw_2, mpv_2, "#ff7f0e", "2 piani (400 µm)", (45.0, 390.0))
    plot_curve_with_fit(ax, s3, bins_fig1, popt_3, bw_3, mpv_3, "#2ca02c", "3 piani (600 µm)", (80.0, 480.0))

    ax.set_xlabel("Energia depositata [keV]")
    ax.set_ylabel("Densità di probabilità [1/keV]")
    ax.set_title("Sorgente $^{90}$Sr/$^{90}$Y — Distribuzione di energia per 1, 2 e 3 piani di Silicio")
    ax.set_xlim(0, 480)
    ax.set_ylim(bottom=0)
    ax.grid(True, alpha=0.25)
    ax.legend(frameon=True, framealpha=0.92, loc="upper right")
    save_both(fig, args.out_dir, "fig1_spessori_1_2_3_piani")

    summary_lines += [
        f"Fig. 1 — 1 piano (200 um, tripla coinc.):     N = {len(s1):6d} | MPV = {mpv_1:.1f} keV",
        f"Fig. 1 — 2 piani (400 um, tripla coinc.):     N = {len(s2):6d} | MPV = {mpv_2:.1f} keV",
        f"Fig. 1 — 3 piani (600 um, tripla coinc.):     N = {len(s3):6d} | MPV = {mpv_3:.1f} keV",
    ]

    # -------------------------------------------------------------------------
    # Figura 2: Confronto 2 piani — Misura su Piano 1 vs Misura su Piano 2
    # -------------------------------------------------------------------------
    v_p1 = p1[m12]
    v_p2 = p2[m12]
    popt_p1, mpv_p1, bw_p1 = fit_langaus_simple(v_p1, (25.0, 200.0), 2.0)
    popt_p2, mpv_p2, bw_p2 = fit_langaus_simple(v_p2, (25.0, 200.0), 2.0)

    fig, ax = plt.subplots(figsize=(8.2, 4.9), constrained_layout=True)
    bins_200 = np.linspace(0.0, 220.0, 111)  # 2 keV/bin
    plot_curve_with_fit(ax, v_p1, bins_200, popt_p1, bw_p1, mpv_p1, "#1f77b4", "Misura su Piano 1 (trigger P1 & P2)", (20.0, 220.0))
    plot_curve_with_fit(ax, v_p2, bins_200, popt_p2, bw_p2, mpv_p2, "#d62728", "Misura su Piano 2 (trigger P1 & P2)", (20.0, 220.0))

    ax.set_xlabel("Energia depositata nel piano di misura [keV]")
    ax.set_ylabel("Densità di probabilità [1/keV]")
    ax.set_title("Setup a 2 piani ($^{90}$Sr/$^{90}$Y): misura sul Piano 1 vs misura sul Piano 2")
    ax.set_xlim(0, 220)
    ax.set_ylim(bottom=0)
    ax.grid(True, alpha=0.25)
    ax.legend(frameon=True, framealpha=0.92, loc="upper right")
    save_both(fig, args.out_dir, "fig2_confronto_p1_vs_p2")

    # -------------------------------------------------------------------------
    # Figura 3: Confronto con la configurazione ideale a 3 piani (P1&P3 -> P2)
    # -------------------------------------------------------------------------
    v_ideal = p2[m_ideal]
    popt_id, mpv_id, bw_id = fit_langaus_simple(v_ideal, (25.0, 200.0), 2.0)

    fig, ax = plt.subplots(figsize=(8.2, 4.9), constrained_layout=True)
    plot_curve_with_fit(ax, v_ideal, bins_200, popt_id, bw_id, mpv_id, "#2ca02c", "Ideale 3 piani: misura Piano 2 (trigger P1 & P3)", (20.0, 220.0))
    plot_curve_with_fit(ax, v_p1, bins_200, popt_p1, bw_p1, mpv_p1, "#1f77b4", "2 piani: misura Piano 1 (trigger P1 & P2)", (20.0, 220.0))
    plot_curve_with_fit(ax, v_p2, bins_200, popt_p2, bw_p2, mpv_p2, "#d62728", "2 piani: misura Piano 2 (trigger P1 & P2)", (20.0, 220.0))

    ax.set_xlabel("Energia depositata nel piano di misura [keV]")
    ax.set_ylabel("Densità di probabilità [1/keV]")
    ax.set_title("Confronto setup a 2 piani rispetto al riferimento ideale a 3 piani ($^{90}$Sr/$^{90}$Y)")
    ax.set_xlim(0, 220)
    ax.set_ylim(bottom=0)
    ax.grid(True, alpha=0.25)
    ax.legend(frameon=True, framealpha=0.92, loc="upper right")
    save_both(fig, args.out_dir, "fig3_confronto_ideale_3piani")

    # -------------------------------------------------------------------------
    # Figura 4: Confronto diretto solo Piano 1 (2 piani) vs Ideale (3 piani)
    # -------------------------------------------------------------------------
    fig, ax = plt.subplots(figsize=(8.2, 4.9), constrained_layout=True)
    plot_curve_with_fit(ax, v_ideal, bins_200, popt_id, bw_id, mpv_id, "#2ca02c", "Ideale 3 piani: misura Piano 2 (trigger P1 & P3)", (20.0, 220.0))
    plot_curve_with_fit(ax, v_p1, bins_200, popt_p1, bw_p1, mpv_p1, "#1f77b4", "2 piani: misura Piano 1 (trigger P1 & P2)", (20.0, 220.0))

    ax.set_xlabel("Energia depositata nel piano di misura [keV]")
    ax.set_ylabel("Densità di probabilità [1/keV]")
    ax.set_title("Confronto configurazione a 2 piani (Piano 1) vs ideale a 3 piani ($^{90}$Sr/$^{90}$Y)")
    ax.set_xlim(0, 220)
    ax.set_ylim(bottom=0)
    ax.grid(True, alpha=0.25)
    ax.legend(frameon=True, framealpha=0.92, loc="upper right")
    save_both(fig, args.out_dir, "fig4_confronto_p1_vs_ideale")

    d_p1 = 100.0 * (mpv_p1 - mpv_id) / mpv_id
    d_p2 = 100.0 * (mpv_p2 - mpv_id) / mpv_id
    summary_lines += [
        f"Fig. 2/3/4 — 2 piani, misura Piano 1 (P1&P2): N = {len(v_p1):6d} | MPV = {mpv_p1:.1f} keV ({d_p1:+.1f}% vs ideale)",
        f"Fig. 2/3   — 2 piani, misura Piano 2 (P1&P2): N = {len(v_p2):6d} | MPV = {mpv_p2:.1f} keV ({d_p2:+.1f}% vs ideale)",
        f"Fig. 3/4   — Ideale 3 piani, misura P2:       N = {len(v_ideal):6d} | MPV = {mpv_id:.1f} keV (riferimento)",
    ]

    summary_path = os.path.join(args.out_dir, "numeri_chiave.txt")
    summary_text = "\n".join(summary_lines) + "\n"
    with open(summary_path, "w", encoding="utf-8") as fh:
        fh.write(summary_text)

    print(summary_text)
    print(f"File salvati in {args.out_dir}/")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
