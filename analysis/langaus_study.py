#!/usr/bin/env python3
"""Comprehensive Langaus analysis for the Silicon Landau telescope simulation.

Performs three quantitative studies on Geant4 multi-threaded CSV outputs:
  1. Trigger configuration comparison (90Sr/90Y):
     - 2-plane lab setup: measure P1 (trigger P1 & P2)
     - 2-plane lab setup: measure P2 (trigger P1 & P2)
     - 3-plane ideal benchmark: measure P2 (trigger P1 & P3, unbiased on P2)
     - Pure MIP 2.28 MeV reference
  2. Landau -> Gaussian convergence study across 1, 2, and 3 planes (200/400/600 um):
     - Exact Langaus (Landau convolved with Gaussian) vs pure Gaussian fits
     - Skewness, Bowley asymmetry, FWHM/MPV, and chi2/ndf comparison
  3. Threshold and electronic noise sensitivity scan for 2-plane self-triggered setups
     (measuring P1 vs P2 with trigger P1 & P2).
"""

from __future__ import annotations

import argparse
import glob
import os
import sys
from dataclasses import dataclass
from typing import Dict, List, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import curve_fit
from scipy.stats import landau, skew


# Precomputed normalized Gaussian quadrature kernel on [-5, +5] sigma
_U_NORM = np.linspace(-5.0, 5.0, 61)
_W_NORM = np.exp(-0.5 * _U_NORM**2)
_W_NORM /= np.sum(_W_NORM)

# Precompute high-precision lookup table of SciPy's exact landau.pdf(z) once at import
# (avoids millions of expensive special-function evaluations inside curve_fit)
_LANDAU_Z_GRID = np.concatenate([
    np.linspace(-6.0, 25.0, 6201),
    np.linspace(25.05, 200.0, 3500),
    np.linspace(200.5, 1000.0, 1600),
])
_LANDAU_PDF_GRID = landau.pdf(_LANDAU_Z_GRID)

# SciPy landau.pdf(z) peaks at z0 ~ -0.4293
_SCIPY_LANDAU_MODE = float(_LANDAU_Z_GRID[int(np.argmax(_LANDAU_PDF_GRID))])


def _fast_landau_pdf(z: np.ndarray) -> np.ndarray:
    """Fast (<1e-6 rel. error) evaluation of scipy.stats.landau.pdf(z)."""
    return np.interp(z, _LANDAU_Z_GRID, _LANDAU_PDF_GRID, left=0.0, right=0.0)


@dataclass
class LangausFitResult:
    label: str
    n_events: int
    mpv: float
    mpv_err: float
    eta: float
    eta_err: float
    sigma_g: float
    sigma_g_err: float
    fwhm: float
    median: float
    p90: float
    skew_trimmed: float
    bowley_skew: float
    chi2_ndf: float
    popt: np.ndarray
    pcov: np.ndarray
    fit_range: Tuple[float, float]
    bin_width: float


@dataclass
class GaussFitResult:
    mu: float
    mu_err: float
    sigma: float
    sigma_err: float
    chi2_ndf: float
    popt: np.ndarray


def resolve_csv_files(input_spec: str) -> List[str]:
    if os.path.isfile(input_spec):
        return [input_spec]
    candidates = sorted(glob.glob(input_spec))
    if not candidates and not input_spec.endswith(".csv"):
        candidates = sorted(glob.glob(f"{input_spec}*.csv"))
    return [f for f in candidates if os.path.isfile(f)]


def load_ntuple_csv(input_spec: str) -> np.ndarray:
    files = resolve_csv_files(input_spec)
    if not files:
        raise FileNotFoundError(f"No CSV files found matching: {input_spec}")
    chunks = []
    for path in files:
        with open(path, "r", encoding="utf-8") as fh:
            lines = [ln for ln in fh if ln.strip() and not ln.lstrip().startswith("#")]
        if not lines:
            continue
        arr = np.atleast_2d(np.loadtxt(lines, delimiter=","))
        chunks.append(arr)
    if not chunks:
        raise RuntimeError(f"Empty CSV dataset for: {input_spec}")
    data = np.vstack(chunks)
    ev = data[:, 0].astype(np.int64)
    if len(np.unique(ev)) != len(ev):
        raise ValueError(f"Duplicate event_id values found in {input_spec}")
    return data


def langaus_pdf(x: np.ndarray, amp: float, x0: float, eta: float, sigma_g: float) -> np.ndarray:
    """Exact numerical convolution of SciPy Landau(loc=x0, scale=eta) with N(0, sigma_g)."""
    x_arr = np.asarray(x, dtype=float)
    eta = max(float(eta), 1e-3)
    sigma_g = max(float(sigma_g), 0.0)
    t = x_arr[:, None] - sigma_g * _U_NORM[None, :]
    conv = np.sum(_fast_landau_pdf((t - x0) / eta) * _W_NORM[None, :], axis=1) / eta
    return amp * conv


def gauss_pdf(x: np.ndarray, amp: float, mu: float, sigma: float) -> np.ndarray:
    return amp * np.exp(-0.5 * ((x - mu) / sigma) ** 2) / (np.sqrt(2.0 * np.pi) * sigma)


def compute_curve_mpv_fwhm(x0: float, eta: float, sigma_g: float) -> Tuple[float, float]:
    """Compute exact peak MPV and FWHM of the fitted Langaus curve."""
    approx_peak = x0 + _SCIPY_LANDAU_MODE * eta
    lo = approx_peak - 5.0 * (eta + sigma_g)
    hi = approx_peak + 10.0 * (eta + sigma_g)
    xg = np.linspace(lo, hi, 1201)
    yg = langaus_pdf(xg, 1.0, x0, eta, sigma_g)
    idx_max = int(np.argmax(yg))
    if 0 < idx_max < len(yg) - 1:
        y0, y1, y2 = yg[idx_max - 1], yg[idx_max], yg[idx_max + 1]
        denom = y0 - 2.0 * y1 + y2
        delta = 0.5 * (y0 - y2) / denom if denom < 0 else 0.0
        mpv = float(xg[idx_max] + np.clip(delta, -0.5, 0.5) * (xg[1] - xg[0]))
    else:
        mpv = float(xg[idx_max])
    half = 0.5 * float(yg[idx_max])

    # Left half-max crossing
    left_region = np.where(yg[:idx_max] <= half)[0]
    if left_region.size > 0:
        i0 = int(left_region[-1])
        x_left = float(xg[i0] + (half - yg[i0]) / max(yg[i0 + 1] - yg[i0], 1e-12) * (xg[i0 + 1] - xg[i0]))
    else:
        x_left = float(xg[0])

    # Right half-max crossing
    right_region = np.where(yg[idx_max:] <= half)[0]
    if right_region.size > 0:
        i1 = idx_max + int(right_region[0])
        x_right = float(xg[i1 - 1] + (half - yg[i1 - 1]) / min(yg[i1] - yg[i1 - 1], -1e-12) * (xg[i1] - xg[i1 - 1]))
    else:
        x_right = float(xg[-1])

    return mpv, max(0.0, x_right - x_left)


def compute_asymmetry_metrics(values: np.ndarray) -> Tuple[float, float]:
    """Compute P98-trimmed skewness and quartile (Bowley) skewness."""
    if values.size < 10:
        return float("nan"), float("nan")
    p98 = np.percentile(values, 98)
    trimmed = values[values <= p98]
    sk = float(skew(trimmed)) if trimmed.size >= 10 else float("nan")
    q25, q50, q75 = np.percentile(values, [25, 50, 75])
    iqr = q75 - q25
    bowley = float((q75 + q25 - 2.0 * q50) / iqr) if iqr > 0 else float("nan")
    return sk, bowley


def fit_langaus(
    values: np.ndarray,
    label: str,
    fit_range: Tuple[float, float],
    bin_width: float,
) -> LangausFitResult:
    lo, hi = fit_range
    nbins = max(25, int(round((hi - lo) / bin_width)))
    counts, edges = np.histogram(values, bins=nbins, range=(lo, hi))
    centers = 0.5 * (edges[:-1] + edges[1:])
    bw = float(edges[1] - edges[0])

    mask = counts >= 5
    x_fit = centers[mask]
    y_fit = counts[mask].astype(float)
    y_err = np.sqrt(y_fit)

    # Initial guesses from histogram mode and IQR
    idx_mode = int(np.argmax(counts))
    peak_guess = float(centers[idx_mode])
    sel = values[(values >= lo) & (values <= hi)]
    iqr = float(np.percentile(sel, 75) - np.percentile(sel, 25)) if sel.size > 10 else 20.0
    eta0 = max(2.0, 0.28 * iqr)
    sig0 = max(1.5, 0.18 * iqr)
    x0_init = peak_guess - _SCIPY_LANDAU_MODE * eta0
    amp0 = float(np.sum(counts) * bw)

    p0 = [amp0, x0_init, eta0, sig0]
    bounds = (
        [0.0, max(0.0, peak_guess - 35.0), 0.5, 0.0],
        [np.inf, peak_guess + 60.0, 120.0, 120.0],
    )

    popt, pcov = curve_fit(
        langaus_pdf,
        x_fit,
        y_fit,
        p0=p0,
        sigma=y_err,
        absolute_sigma=True,
        bounds=bounds,
        maxfev=15000,
    )

    # If sigma_g hits the lower boundary (~0), d/d(sigma_g) vanishes and pcov becomes singular;
    # refit with pure 3-parameter Landau (sigma_g = 0 fixed) for well-conditioned uncertainties.
    sigma_fixed_zero = popt[3] < 0.25
    if sigma_fixed_zero:
        def _pure_landau(x_v: np.ndarray, a_v: float, x0_v: float, e_v: float) -> np.ndarray:
            return langaus_pdf(x_v, a_v, x0_v, e_v, 0.0)

        popt3, pcov3 = curve_fit(
            _pure_landau,
            x_fit,
            y_fit,
            p0=[popt[0], popt[1], popt[2]],
            sigma=y_err,
            absolute_sigma=True,
            bounds=([0.0, bounds[0][1], 0.5], [np.inf, bounds[1][1], 120.0]),
            maxfev=15000,
        )
        popt = np.array([popt3[0], popt3[1], popt3[2], 0.0], dtype=float)
        pcov = np.zeros((4, 4), dtype=float)
        pcov[:3, :3] = pcov3

    y_pred = langaus_pdf(x_fit, *popt)
    n_free = 3 if sigma_fixed_zero else 4
    ndf = max(1, len(x_fit) - n_free)
    chi2_ndf = float(np.sum(((y_fit - y_pred) / y_err) ** 2) / ndf)

    mpv, fwhm = compute_curve_mpv_fwhm(popt[1], popt[2], popt[3])

    # Propagate MPV uncertainty via first-order finite-difference Jacobian J^T Cov J
    theta = np.array([popt[1], popt[2], popt[3]], dtype=float)
    grad = np.zeros(3, dtype=float)
    eps_vec = np.array([0.05, max(0.02, 1e-3 * theta[1]), max(0.02, 1e-3 * max(theta[2], 1.0))])
    active_dims = [0, 1] if sigma_fixed_zero else [0, 1, 2]
    for j in active_dims:
        t_plus = theta.copy()
        t_minus = theta.copy()
        t_plus[j] += eps_vec[j]
        t_minus[j] = max(0.0 if j == 2 else (0.5 if j == 1 else -1e9), theta[j] - eps_vec[j])
        h = t_plus[j] - t_minus[j]
        m_plus = compute_curve_mpv_fwhm(t_plus[0], t_plus[1], t_plus[2])[0]
        m_minus = compute_curve_mpv_fwhm(t_minus[0], t_minus[1], t_minus[2])[0]
        grad[j] = (m_plus - m_minus) / max(h, 1e-9)
    cov3 = 0.5 * (pcov[1:, 1:] + pcov[1:, 1:].T)
    var_mpv = float(grad @ cov3 @ grad)
    mpv_err = float(np.sqrt(max(var_mpv, max(pcov[1, 1], 0.0) * 1e-6)))

    perr = np.sqrt(np.maximum(np.diag(pcov), 0.0))
    sk_trim, bowley = compute_asymmetry_metrics(values)

    return LangausFitResult(
        label=label,
        n_events=int(values.size),
        mpv=mpv,
        mpv_err=mpv_err,
        eta=float(popt[2]),
        eta_err=float(perr[2]),
        sigma_g=float(popt[3]),
        sigma_g_err=float(perr[3]),
        fwhm=fwhm,
        median=float(np.median(values)),
        p90=float(np.percentile(values, 90)),
        skew_trimmed=sk_trim,
        bowley_skew=bowley,
        chi2_ndf=chi2_ndf,
        popt=popt,
        pcov=pcov,
        fit_range=fit_range,
        bin_width=bw,
    )


def fit_gaussian(
    values: np.ndarray,
    fit_range: Tuple[float, float],
    bin_width: float,
) -> GaussFitResult:
    lo, hi = fit_range
    nbins = max(25, int(round((hi - lo) / bin_width)))
    counts, edges = np.histogram(values, bins=nbins, range=(lo, hi))
    centers = 0.5 * (edges[:-1] + edges[1:])
    bw = float(edges[1] - edges[0])

    mask = counts >= 5
    x_fit = centers[mask]
    y_fit = counts[mask].astype(float)
    y_err = np.sqrt(y_fit)

    sel = values[(values >= lo) & (values <= hi)]
    mu0 = float(centers[int(np.argmax(counts))])
    sig0 = max(5.0, float(np.std(sel)) * 0.6)
    amp0 = float(np.sum(counts) * bw)

    popt, pcov = curve_fit(
        gauss_pdf,
        x_fit,
        y_fit,
        p0=[amp0, mu0, sig0],
        sigma=y_err,
        absolute_sigma=True,
        bounds=([0.0, lo, 1.0], [np.inf, hi, 300.0]),
        maxfev=10000,
    )
    y_pred = gauss_pdf(x_fit, *popt)
    ndf = max(1, len(x_fit) - len(popt))
    chi2_ndf = float(np.sum(((y_fit - y_pred) / y_err) ** 2) / ndf)
    perr = np.sqrt(np.maximum(np.diag(pcov), 0.0))
    return GaussFitResult(
        mu=float(popt[1]),
        mu_err=float(perr[1]),
        sigma=float(popt[2]),
        sigma_err=float(perr[2]),
        chi2_ndf=chi2_ndf,
        popt=popt,
    )


def plot_trigger_comparison(
    out_path: str,
    datasets: Dict[str, np.ndarray],
    fits: Dict[str, LangausFitResult],
    thr: float,
) -> None:
    fig, (ax_top, ax_bot) = plt.subplots(
        2, 1, figsize=(10.5, 7.6), gridspec_kw={"height_ratios": [3.0, 1.2]}, sharex=True, constrained_layout=True
    )

    styles = {
        "2p_P1": ("tab:blue", "-", "2 piani: Misura P1 (trigger P1&P2)"),
        "2p_P2": ("tab:red", "-", "2 piani: Misura P2 (trigger P1&P2)"),
        "3p_P2_ideal": ("tab:green", "-", "Ideale 3 piani: Misura P2 (trigger P1&P3)"),
        "mip_P1": ("black", "--", "Riferimento MIP 2.28 MeV (P1)"),
    }

    bins = np.linspace(0, 220, 111)
    bw = bins[1] - bins[0]
    centers = 0.5 * (bins[:-1] + bins[1:])
    x_dense = np.linspace(15, 220, 800)

    ref_hist = None
    for key, (color, ls, title) in styles.items():
        vals = datasets[key]
        res = fits[key]
        counts, _ = np.histogram(vals, bins=bins)
        norm = np.sum(counts) * bw
        dens = counts / norm
        dens_err = np.sqrt(np.maximum(counts, 1)) / norm

        if key == "3p_P2_ideal":
            ref_hist = dens

        label_full = (
            f"{title}\n"
            f"    N={res.n_events:,} | MPV={res.mpv:.2f}±{res.mpv_err:.2f} keV | "
            f"FWHM={res.fwhm:.1f} keV | χ²/ndf={res.chi2_ndf:.2f}"
        )
        if key == "mip_P1":
            ax_top.step(centers, dens, where="mid", color=color, ls=ls, lw=1.5, alpha=0.85, label=label_full)
        else:
            ax_top.errorbar(
                centers, dens, yerr=dens_err, fmt="o", ms=2.6, lw=0.8, color=color, alpha=0.55
            )
            # Scale fitted Langaus curve (counts per res.bin_width) to unit-area density [1/keV]
            n_in_plot = float(np.sum(counts))
            y_curve = langaus_pdf(x_dense, res.popt[0] / (n_in_plot * res.bin_width), res.popt[1], res.popt[2], res.popt[3])
            ax_top.plot(x_dense, y_curve, color=color, ls=ls, lw=2.1, label=label_full)
            ax_top.axvline(res.mpv, color=color, ls=":", lw=1.2, alpha=0.7)

    ax_top.axvline(thr, color="gray", ls="-.", lw=1.0, alpha=0.7, label=f"Soglia trigger offline ({thr:g} keV)")
    ax_top.set_ylabel("Densita di probabilita [1/keV]")
    ax_top.set_title("Confronto Configurazioni di Laboratorio (90Sr/90Y, Si 200 um): Misura P1 vs P2 vs Ideale 3 Piani")
    ax_top.set_xlim(0, 220)
    ax_top.grid(True, alpha=0.3)
    ax_top.legend(fontsize=8.5, loc="upper right", frameon=True)

    # Bottom panel: difference relative to ideal 3-plane P2 distribution
    ax_bot.axhline(0.0, color="tab:green", ls="--", lw=1.1)
    for key in ["2p_P1", "2p_P2"]:
        color = styles[key][0]
        counts, _ = np.histogram(datasets[key], bins=bins)
        dens = counts / (np.sum(counts) * bw)
        diff = dens - ref_hist
        ax_bot.step(centers, diff, where="mid", color=color, lw=1.6, label=f"{styles[key][2]} − Ideale 3 piani")

    ax_bot.set_xlabel("Energia depositata nel piano di misura [keV]")
    ax_bot.set_ylabel("Δ densita [1/keV]")
    ax_bot.grid(True, alpha=0.3)
    ax_bot.legend(fontsize=8.5, loc="upper right")

    fig.savefig(out_path, dpi=160)
    plt.close(fig)


def norm_factor_density(
    values: np.ndarray,
    fit_range: Tuple[float, float],
    fit_bw: float,
    popt: np.ndarray,
    plot_norm: float,
) -> float:
    """Convert counts*fit_bw amplitude of curve_fit to unit-area probability density over plot bins."""
    # popt[0] is integral over counts*fit_bw, so dividing by plot_norm gives density scale
    # (note: plot_norm = N_in_plot * bw_plot; counts_in_fit already uses bin width fit_bw)
    _ = (values, fit_range, fit_bw, popt)
    return 1.0 / plot_norm


def plot_gaussian_convergence(
    out_path: str,
    mip_series: List[Tuple[str, np.ndarray, LangausFitResult, GaussFitResult]],
    sr90_series: List[Tuple[str, np.ndarray, LangausFitResult, GaussFitResult]],
) -> None:
    fig, axes = plt.subplots(2, 3, figsize=(14.5, 8.2), constrained_layout=True)

    for row_idx, (row_title, series) in enumerate([("MIP 2.28 MeV", mip_series), ("90Sr/90Y (tripla coinc.)", sr90_series)]):
        for col_idx, (title, vals, lg, gs) in enumerate(series):
            ax = axes[row_idx, col_idx]
            lo, hi = lg.fit_range
            x_max = hi * 1.18
            nbins = 75
            counts, edges = np.histogram(vals, bins=nbins, range=(0.0, x_max))
            centers = 0.5 * (edges[:-1] + edges[1:])
            bw = edges[1] - edges[0]
            norm = np.sum(counts) * bw

            ax.step(centers, counts / norm, where="mid", color="steelblue", lw=1.2, alpha=0.8, label=f"Simulazione (N={lg.n_events:,})")

            n_in_plot = float(np.sum(counts))
            xd = np.linspace(max(1.0, lo * 0.7), x_max, 500)
            y_lg = langaus_pdf(xd, lg.popt[0] / (n_in_plot * lg.bin_width), lg.popt[1], lg.popt[2], lg.popt[3])
            y_gs = gauss_pdf(xd, gs.popt[0] / (n_in_plot * lg.bin_width), gs.popt[1], gs.popt[2])

            ax.plot(xd, y_lg, color="crimson", lw=2.0, label=f"Langaus (χ²/ndf={lg.chi2_ndf:.2f})")
            ax.plot(xd, y_gs, color="darkorange", ls="--", lw=1.8, label=f"Gauss (χ²/ndf={gs.chi2_ndf:.2f})")

            info = (
                f"MPV = {lg.mpv:.1f} keV\n"
                f"FWHM/MPV = {lg.fwhm / lg.mpv:.3f}\n"
                f"Skew(P98) = {lg.skew_trimmed:.2f}\n"
                f"Bowley = {lg.bowley_skew:.2f}"
            )
            ax.text(
                0.97, 0.52, info, transform=ax.transAxes, ha="right", va="top", fontsize=8.3,
                bbox=dict(boxstyle="round,pad=0.35", facecolor="white", edgecolor="gray", alpha=0.88),
            )
            ax.set_title(f"{row_title} — {title}", fontsize=10.5)
            ax.set_xlabel("Energia depositata [keV]")
            if col_idx == 0:
                ax.set_ylabel("Densita di probabilita [1/keV]")
            ax.set_xlim(0, x_max)
            ax.grid(True, alpha=0.3)
            ax.legend(fontsize=8.0, loc="upper right")

    fig.suptitle("Verifica Convergenza Landau -> Gaussiana al Crescere dello Spessore (200 -> 400 -> 600 um Si)", fontsize=12.5)
    fig.savefig(out_path, dpi=160)
    plt.close(fig)


def plot_threshold_scan(
    out_path: str,
    p1_raw: np.ndarray,
    p2_raw: np.ndarray,
    ideal_mpv: float,
    ideal_fwhm: float,
    thresholds: List[float],
    sigmas: List[float],
) -> List[str]:
    fig, axes = plt.subplots(1, 2, figsize=(12.8, 5.0), constrained_layout=True)
    summary_lines: List[str] = []

    colors = {0.0: "tab:blue", 2.0: "tab:orange", 5.0: "tab:purple"}
    markers = {"P1": "o", "P2": "s"}

    for sigma_noise in sigmas:
        rng = np.random.default_rng(777)
        p1 = p1_raw + (rng.normal(0.0, sigma_noise, size=p1_raw.shape) if sigma_noise > 0 else 0.0)
        p2 = p2_raw + (rng.normal(0.0, sigma_noise, size=p2_raw.shape) if sigma_noise > 0 else 0.0)

        mpv_p1, err_p1, fwhm_p1 = [], [], []
        mpv_p2, err_p2, fwhm_p2 = [], [], []

        for thr in thresholds:
            m12 = (p1 > thr) & (p2 > thr)
            lo = max(25.0, thr + 2.0)
            r1 = fit_langaus(p1[m12], f"P1 thr={thr}", (lo, 200.0), 2.0)
            r2 = fit_langaus(p2[m12], f"P2 thr={thr}", (lo, 220.0), 2.0)
            mpv_p1.append(r1.mpv)
            err_p1.append(r1.mpv_err)
            fwhm_p1.append(r1.fwhm)
            mpv_p2.append(r2.mpv)
            err_p2.append(r2.mpv_err)
            fwhm_p2.append(r2.fwhm)
            summary_lines.append(
                f"| {sigma_noise:4.1f} | {thr:4.0f} | {int(m12.sum()):6d} | "
                f"{r1.mpv:6.2f} ± {r1.mpv_err:4.2f} | {r1.fwhm:5.1f} | "
                f"{r2.mpv:6.2f} ± {r2.mpv_err:4.2f} | {r2.fwhm:5.1f} |"
            )

        c = colors[sigma_noise]
        lbl_sig = f"σ_noise={sigma_noise:g} keV"
        axes[0].errorbar(thresholds, mpv_p1, yerr=err_p1, color=c, marker=markers["P1"], ls="-", lw=1.7, capsize=3,
                         label=f"Misura P1 ({lbl_sig})")
        axes[0].errorbar(thresholds, mpv_p2, yerr=err_p2, color=c, marker=markers["P2"], ls="--", lw=1.4, capsize=3, alpha=0.8,
                         label=f"Misura P2 ({lbl_sig})")
        axes[1].plot(thresholds, fwhm_p1, color=c, marker=markers["P1"], ls="-", lw=1.7, label=f"Misura P1 ({lbl_sig})")
        axes[1].plot(thresholds, fwhm_p2, color=c, marker=markers["P2"], ls="--", lw=1.4, alpha=0.8, label=f"Misura P2 ({lbl_sig})")

    axes[0].axhline(ideal_mpv, color="tab:green", ls=":", lw=2.0, label=f"Ideale 3 piani P2 ({ideal_mpv:.2f} keV)")
    axes[0].set_xlabel("Soglia di trigger offline su P1 e P2 [keV]")
    axes[0].set_ylabel("MPV da fit Langaus [keV]")
    axes[0].set_title("Stabilita dell'MPV vs Soglia e Rumore Elettronico")
    axes[0].grid(True, alpha=0.3)
    axes[0].legend(fontsize=7.8, loc="upper right", ncol=1, framealpha=0.92)

    axes[1].axhline(ideal_fwhm, color="tab:green", ls=":", lw=2.0, label=f"Ideale 3 piani P2 ({ideal_fwhm:.1f} keV)")
    axes[1].set_xlabel("Soglia di trigger offline su P1 e P2 [keV]")
    axes[1].set_ylabel("FWHM da fit Langaus [keV]")
    axes[1].set_title("Allargamento FWHM vs Soglia e Rumore Elettronico")
    axes[1].grid(True, alpha=0.3)
    axes[1].legend(fontsize=7.8, loc="center right", framealpha=0.92)

    fig.suptitle("Effetto di Auto-Trigger e Rumore Elettronico nel Setup a 2 Piani (90Sr/90Y)", fontsize=12.0)
    fig.savefig(out_path, dpi=160)
    plt.close(fig)
    return summary_lines


def main() -> int:
    parser = argparse.ArgumentParser(description="Langaus fit, trigger comparison, and Gaussian convergence study.")
    parser.add_argument("--sr90", default="output/sr90_highstat", help="Prefix or glob for 90Sr/90Y CSV files")
    parser.add_argument("--mip", default="output/mip_highstat", help="Prefix or glob for MIP CSV files")
    parser.add_argument("--threshold-keV", type=float, default=10.0, help="Nominal offline trigger threshold [keV]")
    parser.add_argument("--out-dir", default="output", help="Directory for PNG plots and Markdown report")
    args = parser.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)
    thr = args.threshold_keV

    sr = load_ntuple_csv(args.sr90)
    mp = load_ntuple_csv(args.mip)
    sr_p1, sr_p2, sr_p3 = sr[:, 1], sr[:, 2], sr[:, 3]
    mp_p1, mp_p2, mp_p3 = mp[:, 1], mp[:, 2], mp[:, 3]

    # -------------------------------------------------------------------------
    # Study 1: Trigger comparison (2-plane P1 vs 2-plane P2 vs 3-plane ideal P2)
    # -------------------------------------------------------------------------
    m_sr_12 = (sr_p1 > thr) & (sr_p2 > thr)
    m_sr_13 = (sr_p1 > thr) & (sr_p3 > thr)  # Ideal 3-plane trigger: NO threshold cut on P2!
    m_sr_123 = m_sr_12 & (sr_p3 > thr)
    m_mp_1 = mp_p1 > thr
    m_mp_12 = m_mp_1 & (mp_p2 > thr)
    m_mp_123 = m_mp_12 & (mp_p3 > thr)

    trig_datasets = {
        "2p_P1": sr_p1[m_sr_12],
        "2p_P2": sr_p2[m_sr_12],
        "3p_P2_ideal": sr_p2[m_sr_13],
        "mip_P1": mp_p1[m_mp_1],
    }

    trig_fits = {
        "2p_P1": fit_langaus(trig_datasets["2p_P1"], "2p: Misura P1 (trig P1&P2)", (25.0, 200.0), 2.0),
        "2p_P2": fit_langaus(trig_datasets["2p_P2"], "2p: Misura P2 (trig P1&P2)", (25.0, 200.0), 2.0),
        "3p_P2_ideal": fit_langaus(trig_datasets["3p_P2_ideal"], "3p ideale: Misura P2 (trig P1&P3)", (25.0, 200.0), 2.0),
        "mip_P1": fit_langaus(trig_datasets["mip_P1"], "Riferimento MIP 2.28 MeV (P1)", (25.0, 200.0), 2.0),
    }

    p1_plot = os.path.join(args.out_dir, "plot_1_trigger_comparison.png")
    plot_trigger_comparison(p1_plot, trig_datasets, trig_fits, thr)

    # -------------------------------------------------------------------------
    # Study 2: Convergence toward Gaussian (1 -> 2 -> 3 planes: 200/400/600 um)
    # -------------------------------------------------------------------------
    mip_conv_specs = [
        ("1 piano P1 (200 um)", mp_p1[m_mp_1], (25.0, 160.0), 2.0),
        ("2 piani P1+P2 (400 um)", (mp_p1 + mp_p2)[m_mp_12], (60.0, 280.0), 3.0),
        ("3 piani P1+P2+P3 (600 um)", (mp_p1 + mp_p2 + mp_p3)[m_mp_123], (100.0, 400.0), 4.0),
    ]
    sr90_conv_specs = [
        ("1 piano P1 (200 um)", sr_p1[m_sr_123], (25.0, 180.0), 2.5),
        ("2 piani P1+P2 (400 um)", (sr_p1 + sr_p2)[m_sr_123], (60.0, 320.0), 4.0),
        ("3 piani P1+P2+P3 (600 um)", (sr_p1 + sr_p2 + sr_p3)[m_sr_123], (100.0, 460.0), 5.0),
    ]

    mip_conv = []
    for title, vals, rng_fit, bw in mip_conv_specs:
        lg = fit_langaus(vals, f"MIP {title}", rng_fit, bw)
        gs = fit_gaussian(vals, rng_fit, bw)
        mip_conv.append((title, vals, lg, gs))

    sr90_conv = []
    for title, vals, rng_fit, bw in sr90_conv_specs:
        lg = fit_langaus(vals, f"90Sr/90Y {title}", rng_fit, bw)
        gs = fit_gaussian(vals, rng_fit, bw)
        sr90_conv.append((title, vals, lg, gs))

    p2_plot = os.path.join(args.out_dir, "plot_2_gaussian_convergence.png")
    plot_gaussian_convergence(p2_plot, mip_conv, sr90_conv)

    # -------------------------------------------------------------------------
    # Study 3: Threshold & electronic noise scan on 2-plane P1 vs P2
    # -------------------------------------------------------------------------
    p3_plot = os.path.join(args.out_dir, "plot_3_threshold_scan.png")
    ideal_res = trig_fits["3p_P2_ideal"]
    scan_rows = plot_threshold_scan(
        p3_plot,
        sr_p1,
        sr_p2,
        ideal_res.mpv,
        ideal_res.fwhm,
        thresholds=[5.0, 10.0, 15.0, 25.0, 35.0, 42.0],
        sigmas=[0.0, 2.0, 5.0],
    )

    # -------------------------------------------------------------------------
    # Build Markdown summary report & print to terminal
    # -------------------------------------------------------------------------
    ref_mpv = ideal_res.mpv
    ref_fwhm = ideal_res.fwhm

    report_lines = [
        "# Report Analisi Langaus e Confronto Configurazioni di Trigger",
        "",
        f"- Dataset `90Sr/90Y`: `{args.sr90}` ({len(sr):,} eventi non nulli; `{int(m_sr_12.sum()):,}` doppie `P1&P2`; `{int(m_sr_13.sum()):,}` `P1&P3`; `{int(m_sr_123.sum()):,}` triple `P1&P2&P3` a soglia `{thr:g} keV`)",
        f"- Dataset `MIP 2.28 MeV`: `{args.mip}` ({len(mp):,} eventi non nulli)",
        "",
        "## 1. Confronto Trigger: 2 Piani (Misura P1 vs Misura P2) vs Ideale 3 Piani (P1&P3 -> P2)",
        "",
        "| Configurazione | N eventi | MPV Langaus [keV] | ΔMPV vs Ideale 3p | η_Landau [keV] | σ_Gauss [keV] | FWHM [keV] | Mediana [keV] | P90 [keV] | χ²/ndf |",
        "| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |",
    ]
    for key in ["3p_P2_ideal", "2p_P1", "2p_P2", "mip_P1"]:
        r = trig_fits[key]
        d_pct = 100.0 * (r.mpv - ref_mpv) / ref_mpv
        report_lines.append(
            f"| {r.label} | {r.n_events:,} | **{r.mpv:.2f} ± {r.mpv_err:.2f}** | {d_pct:+.1f}% | "
            f"{r.eta:.2f} ± {r.eta_err:.2f} | {r.sigma_g:.2f} ± {r.sigma_g_err:.2f} | "
            f"{r.fwhm:.1f} | {r.median:.1f} | {r.p90:.1f} | {r.chi2_ndf:.2f} |"
        )

    report_lines += [
        "",
        "## 2. Verifica Convergenza Landau -> Gaussiana (1 -> 2 -> 3 Piani: 200 / 400 / 600 um)",
        "",
        "| Dataset e Spessore | N | MPV Langaus [keV] | FWHM/MPV | Skew (P98) | Bowley | χ²/ndf (Langaus) | χ²/ndf (Gauss) |",
        "| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |",
    ]
    for prefix, series in [("MIP", mip_conv), ("90Sr/90Y", sr90_conv)]:
        for title, _, lg, gs in series:
            report_lines.append(
                f"| {prefix} — {title} | {lg.n_events:,} | {lg.mpv:.2f} ± {lg.mpv_err:.2f} | "
                f"{lg.fwhm / lg.mpv:.3f} | {lg.skew_trimmed:.2f} | {lg.bowley_skew:.2f} | "
                f"{lg.chi2_ndf:.2f} | {gs.chi2_ndf:.2f} |"
            )

    report_lines += [
        "",
        f"## 3. Scan Soglia di Auto-Trigger e Rumore Elettronico (Ref Ideale 3p: MPV={ref_mpv:.2f} keV, FWHM={ref_fwhm:.1f} keV)",
        "",
        "| σ_noise [keV] | Soglia [keV] | N (P1&P2) | MPV P1 [keV] | FWHM P1 [keV] | MPV P2 [keV] | FWHM P2 [keV] |",
        "| :---: | :---: | :---: | :---: | :---: | :---: | :---: |",
    ] + scan_rows

    report_text = "\n".join(report_lines) + "\n"
    report_path = os.path.join(args.out_dir, "langaus_report.md")
    with open(report_path, "w", encoding="utf-8") as fh:
        fh.write(report_text)

    print(report_text)
    print(f"Grafici salvati:\n  - {p1_plot}\n  - {p2_plot}\n  - {p3_plot}\nReport salvato:\n  - {report_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
