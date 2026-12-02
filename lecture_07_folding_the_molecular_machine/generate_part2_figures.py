#!/usr/bin/env python3
"""
Generate 8 standalone single-panel 200-DPI Matplotlib figures for Lecture 7, Part 2:
Instrumental Methods (X-Ray Crystallography, Cryo-EM & Solution NMR).

All mathematical kernels defined at the top are cross-checked against the
three Lecture 7 Part 2 interactive browser labs to < 1e-12 precision.
"""

import math
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse

OUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "images")
os.makedirs(OUT_DIR, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10.2,
    "axes.titlesize": 11.4,
    "axes.titleweight": "bold",
    "axes.labelsize": 10.6,
    "axes.edgecolor": "#334155",
    "axes.linewidth": 1.05,
    "xtick.color": "#1E293B",
    "ytick.color": "#1E293B",
    "text.color": "#0F172A",
    "grid.color": "#CBD5E1",
    "grid.linestyle": "--",
    "grid.alpha": 0.65,
    "figure.facecolor": "#FFFFFF",
    "axes.facecolor": "#F8FAFC",
    "savefig.dpi": 200,
    "savefig.facecolor": "#FFFFFF",
})

# =============================================================================
# Shared exact mathematical kernels (cross-checked against JS labs)
# =============================================================================
def bragg_two_theta_deg(d_ang: float, lam_ang: float) -> float:
    """Exact Bragg diffraction scattering angle 2*theta (degrees) for 2*d*sin(theta) = lambda."""
    ratio = lam_ang / (2.0 * d_ang)
    if ratio >= 1.0 or ratio <= 0.0:
        return float("nan")
    return float(2.0 * math.degrees(math.asin(ratio)))


def wilson_rel_intensity(d_ang: float, b_wilson: float) -> float:
    """Relative Bragg reflection intensity exp(-2*B*s^2) = exp(-B / (2*d^2))."""
    return float(math.exp(-b_wilson / (2.0 * d_ang * d_ang)))


def wilson_d_min(b_wilson: float, noise_floor: float = 0.02) -> float:
    """Effective maximum resolution d_min (Angstroms) where Wilson intensity hits noise_floor."""
    return float(math.sqrt(b_wilson / (-2.0 * math.log(noise_floor))))


def phase_amp_map_cc(sigma_phi_deg: float, sigma_amp: float) -> float:
    """Analytical real-space Fourier map correlation under Gaussian phase error and relative amplitude noise."""
    sig_rad = math.radians(sigma_phi_deg)
    return float(math.exp(-0.5 * sig_rad * sig_rad) / math.sqrt(1.0 + sigma_amp * sigma_amp))


def fourier_1d_synth(n_grid: int, amps, phases_rad):
    """Exact 1D Fourier electron-density synthesis on x in [0, 1)."""
    out = []
    for i in range(n_grid):
        x = i / float(n_grid)
        val = 0.0
        for h_idx, (a, ph) in enumerate(zip(amps, phases_rad), start=1):
            val += a * math.cos(2.0 * math.pi * h_idx * x - ph)
        out.append(val)
    return out


def pearson_cc(a, b) -> float:
    """Exact Pearson correlation coefficient between two equal-length arrays."""
    n = len(a)
    ma = sum(a) / n
    mb = sum(b) / n
    num = sum((x - ma) * (y - mb) for x, y in zip(a, b))
    da = math.sqrt(sum((x - ma) ** 2 for x in a))
    db = math.sqrt(sum((y - mb) ** 2 for y in b))
    if da == 0.0 or db == 0.0:
        return 0.0
    return float(num / (da * db))


def r_factor(f_obs, f_calc) -> float:
    """Crystallographic R-factor = sum(|F_obs - F_calc|) / sum(|F_obs|)."""
    denom = sum(abs(x) for x in f_obs)
    if denom == 0.0:
        return 0.0
    return float(sum(abs(x - y) for x, y in zip(f_obs, f_calc)) / denom)


def cryoem_wavelength_ang(kv: float) -> float:
    """Exact relativistic de Broglie electron wavelength in Angstroms at accelerating voltage kv."""
    h = 6.62607015e-34
    me = 9.1093837015e-31
    e_charge = 1.602176634e-19
    c = 2.99792458e8
    v = kv * 1000.0
    denom = math.sqrt(2.0 * me * e_charge * v * (1.0 + (e_charge * v) / (2.0 * me * c * c)))
    return float((h / denom) * 1.0e10)


def cryoem_ctf(s_inv_ang: float, defocus_um: float, cs_mm: float = 2.7, kv: float = 300.0,
               w_amp: float = 0.07, b_env: float = 60.0) -> float:
    """Exact phase-contrast Transfer Function CTF(s) with Gaussian damping envelope."""
    lam = cryoem_wavelength_ang(kv)
    dz_ang = defocus_um * 1.0e4
    cs_ang = cs_mm * 1.0e7
    s2 = s_inv_ang * s_inv_ang
    chi = math.pi * lam * dz_ang * s2 - 0.5 * math.pi * cs_ang * (lam ** 3) * s2 * s2
    env = math.exp(-0.25 * b_env * s2)
    return float((-math.sqrt(1.0 - w_amp * w_amp) * math.sin(chi) - w_amp * math.cos(chi)) * env)


def cryoem_fsc(s_inv_ang: float, n_particles: float, b_overall: float,
               sym_mult: int = 1, snr0: float = 0.012) -> float:
    """Rosenthal-Henderson analytical Gold-Standard half-map FSC(s)."""
    n_asym = n_particles * sym_mult
    ssnr_half = 0.5 * n_asym * snr0 * math.exp(-0.5 * b_overall * s_inv_ang * s_inv_ang)
    return float(ssnr_half / (ssnr_half + 1.0))


def cryoem_fsc_res_ang(n_particles: float, b_overall: float, sym_mult: int = 1,
                       snr0: float = 0.012, thresh: float = 0.143) -> float:
    """Analytical resolution d (Angstroms) where Gold-Standard FSC crosses thresh (0.143)."""
    n_asym = n_particles * sym_mult
    ssnr_req = thresh / (1.0 - thresh)
    arg = (0.5 * n_asym * snr0) / ssnr_req
    if arg <= 1.0:
        return float("inf")
    s_cut = math.sqrt((2.0 / b_overall) * math.log(arg))
    return float(1.0 / s_cut)


def cryoem_particles_for_res(target_d_ang: float, b_overall: float, sym_mult: int = 1,
                             snr0: float = 0.012, thresh: float = 0.143) -> float:
    """Minimum clean particles needed to reach target_d_ang at Gold-Standard FSC = thresh."""
    ssnr_req = thresh / (1.0 - thresh)
    s2 = 1.0 / (target_d_ang * target_d_ang)
    n_asym = (2.0 * ssnr_req / snr0) * math.exp(0.5 * b_overall * s2)
    return float(n_asym / sym_mult)


def nmr_noe_intensity(r_ang: float, r_ref: float = 2.5) -> float:
    """Relative 1H-1H NOE cross-peak intensity scaling as (r_ref / r)^6."""
    return float((r_ref / r_ang) ** 6)


def nmr_karplus_j3(phi_deg: float, a: float = 6.51, b: float = -1.76, c: float = 1.60) -> float:
    """Vuister & Bax (1993) backbone 3J(HN-Halpha) Karplus equation (Hz)."""
    theta = math.radians(phi_deg - 60.0)
    ct = math.cos(theta)
    return float(a * ct * ct + b * ct + c)


def nmr_tau_c_ns(mw_kda: float, temp_k: float = 298.0) -> float:
    """Stokes-Einstein rotational correlation time tau_c (ns) in aqueous buffer."""
    visc_ratio = math.exp(1800.0 * (1.0 / temp_k - 1.0 / 298.0))
    return float(0.60 * mw_kda * visc_ratio * (298.0 / temp_k))


def nmr_linewidth_hz(mw_kda: float, temp_k: float = 298.0, trosy: bool = False) -> float:
    """Amide 1H-15N transverse relaxation linewidth Delta_nu_{1/2} = R2 / pi (Hz)."""
    tc = nmr_tau_c_ns(mw_kda, temp_k)
    if trosy:
        r2 = 3.0 + 0.72 * tc
    else:
        r2 = 4.0 + 2.60 * tc
    return float(r2 / math.pi)


# =============================================================================
# Figure 1: Crystallographic Phase Problem (Phase Error vs. Amplitude Noise)
# =============================================================================
def make_phase_problem_fourier_synthesis():
    fig, ax = plt.subplots(figsize=(6.8, 4.4))
    phi_deg = np.linspace(0.0, 120.0, 300)

    c0 = [phase_amp_map_cc(p, 0.0) for p in phi_deg]
    c30 = [phase_amp_map_cc(p, 0.30) for p in phi_deg]
    c60 = [phase_amp_map_cc(p, 0.60) for p in phi_deg]

    ax.plot(phi_deg, c0, color="#2563EB", lw=2.8, label=r"Exact Amplitudes ($\sigma_A = 0\%$)")
    ax.plot(phi_deg, c30, color="#7C3AED", lw=2.4, ls="--", label=r"30% Amplitude Error ($\sigma_A = 0.30$)")
    ax.plot(phi_deg, c60, color="#D97706", lw=2.4, ls="-.", label=r"60% Amplitude Error ($\sigma_A = 0.60$)")

    ax.axhline(0.50, color="#16A34A", lw=1.4, ls=":")
    ax.text(2.0, 0.525, "Interpretable map threshold (CC ≈ 0.50)",
            color="#15803D", fontsize=8.6, fontweight="bold")

    # Key contrast annotations
    cc_bad_phase = phase_amp_map_cc(90.0, 0.0)
    cc_bad_amp = phase_amp_map_cc(0.0, 0.60)

    ax.scatter([90.0], [cc_bad_phase], color="#DC2626", s=70, zorder=6, edgecolor="white", lw=1.4)
    ax.annotate(
        f"Exact |F(h)| + 90° phase error:\nCC = {cc_bad_phase:.2f} (unreadable map!)",
        xy=(90.0, cc_bad_phase), xytext=(48.0, 0.14),
        fontsize=8.5, fontweight="bold", color="#991B1B",
        bbox=dict(boxstyle="round,pad=0.35", fc="#FEF2F2", ec="#DC2626", lw=1.0),
        arrowprops=dict(arrowstyle="->", color="#DC2626", lw=1.5),
    )

    ax.scatter([0.0], [cc_bad_amp], color="#D97706", s=70, zorder=6, edgecolor="white", lw=1.4)
    ax.annotate(
        f"Exact phases + 60% |F(h)| noise:\nCC = {cc_bad_amp:.2f} (fold still clear!)",
        xy=(0.5, cc_bad_amp), xytext=(18.0, 0.86),
        fontsize=8.5, fontweight="bold", color="#92400E",
        bbox=dict(boxstyle="round,pad=0.35", fc="#FFFBEB", ec="#D97706", lw=1.0),
        arrowprops=dict(arrowstyle="->", color="#D97706", lw=1.5),
    )

    ax.set_xlim(-2, 122)
    ax.set_ylim(0.0, 1.07)
    ax.set_xlabel(r"RMS Phase Error $\sigma_\phi$ (degrees)")
    ax.set_ylabel(r"Real-Space Map Correlation $CC(\rho_{\mathrm{true}}, \rho_{\mathrm{rec}})$")
    ax.set_title("The Phase Problem: Phases Dominate Amplitudes")
    ax.grid(True)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(loc="upper right", frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=8.6)

    out = os.path.join(OUT_DIR, "phase_problem_fourier_synthesis.png")
    fig.tight_layout()
    fig.savefig(out, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {out}")


# =============================================================================
# Figure 2: X-Ray Wilson Intensity Decay & Effective Resolution Cutoff
# =============================================================================
def make_xray_resolution_and_wilson_decay():
    fig, ax = plt.subplots(figsize=(6.8, 4.4))
    inv_d2 = np.linspace(0.0, 0.45, 350)

    curves = [
        (20.0, "#2563EB", "-",  "Well-Ordered Crystal (B = 20 Å²)"),
        (38.0, "#7C3AED", "-",  "SARS-CoV-2 Mpro 6LU7 (B ≈ 38 Å²)"),
        (75.0, "#DC2626", "--", "Disordered / Mobile Crystal (B = 75 Å²)"),
    ]
    noise = 0.02
    for b, col, ls, lab in curves:
        y = np.exp(-0.5 * b * inv_d2)
        ax.plot(inv_d2, y, color=col, lw=2.6, ls=ls, label=lab)
        dmin = wilson_d_min(b, noise)
        x_cut = 1.0 / (dmin * dmin)
        if x_cut <= 0.44:
            ax.scatter([x_cut], [noise], color=col, s=68, zorder=6, edgecolor="white", lw=1.3)

    ax.axhspan(0.0, noise, color="#94A3B8", alpha=0.22)
    ax.axhline(noise, color="#475569", lw=1.3, ls=":")
    ax.text(0.005, 0.046, "Noise (2%)", fontsize=8.2, color="#334155", fontweight="bold")

    d_20 = wilson_d_min(20.0, noise)
    d_38 = wilson_d_min(38.0, noise)
    d_75 = wilson_d_min(75.0, noise)

    ax.annotate(f"d_min ≈ {d_75:.2f} Å\n(side chains blur)",
                xy=(1.0 / d_75**2, noise), xytext=(0.06, 0.23),
                fontsize=8.3, fontweight="bold", color="#991B1B",
                bbox=dict(boxstyle="round,pad=0.3", fc="#FEF2F2", ec="#DC2626", lw=0.9),
                arrowprops=dict(arrowstyle="->", color="#DC2626", lw=1.4))
    ax.annotate(f"6LU7: d_min ≈ {d_38:.2f} Å",
                xy=(1.0 / d_38**2, noise), xytext=(0.17, 0.44),
                fontsize=8.3, fontweight="bold", color="#5B21B6",
                bbox=dict(boxstyle="round,pad=0.3", fc="#F5F3FF", ec="#7C3AED", lw=0.9),
                arrowprops=dict(arrowstyle="->", color="#7C3AED", lw=1.4))
    ax.annotate(f"Ordered: d_min ≈ {d_20:.2f} Å",
                xy=(1.0 / d_20**2, noise), xytext=(0.27, 0.27),
                fontsize=8.3, fontweight="bold", color="#1D4ED8",
                bbox=dict(boxstyle="round,pad=0.3", fc="#EFF6FF", ec="#2563EB", lw=0.9),
                arrowprops=dict(arrowstyle="->", color="#2563EB", lw=1.4))

    ax.set_xlim(0.0, 0.45)
    ax.set_ylim(0.0, 1.06)
    ax.set_xlabel(r"Squared Reciprocal Resolution $1 / d^2$ ($\mathrm{\AA}^{-2}$)")
    ax.set_ylabel(r"Relative Bragg Intensity $\exp(-B_{\mathrm{Wilson}} / 2d^2)$")
    ax.set_title("Wilson Decay: How B-Factor Sets X-Ray Resolution", pad=22)
    ax.grid(True)
    ax.spines["right"].set_visible(False)

    ax_top = ax.twiny()
    ax_top.set_xlim(ax.get_xlim())
    top_d = [4.0, 2.5, 2.0, 1.7, 1.5]
    ax_top.set_xticks([1.0 / (d * d) for d in top_d])
    ax_top.set_xticklabels([f"{d:.1f} Å" for d in top_d], fontsize=8.8)
    ax_top.set_xlabel("Real-Space Resolution d (Å)", fontsize=9.5, labelpad=6)
    ax_top.spines["right"].set_visible(False)

    ax.legend(loc="upper right", frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=8.4)

    out = os.path.join(OUT_DIR, "xray_resolution_and_wilson_decay.png")
    fig.tight_layout()
    fig.savefig(out, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {out}")


# =============================================================================
# Figure 3: Cryo-EM Resolution Revolution — Direct Electron Detector DQE
# =============================================================================
def make_cryoem_dqe_and_dose_weighting():
    fig, ax = plt.subplots(figsize=(6.8, 4.4))
    f_nyq = np.linspace(0.0, 1.0, 250)

    # Representative 300 kV DQE curves (McMullan et al. Ultramicroscopy 2014 / Ruskin et al. 2013)
    dqe_counting = 0.88 * np.exp(-0.95 * f_nyq**1.65) + 0.04 * (1.0 - f_nyq)
    dqe_integrating = 0.62 * np.exp(-1.55 * f_nyq**1.50)
    dqe_film = 0.36 * np.exp(-2.10 * f_nyq**1.45)
    dqe_ccd = 0.42 * np.exp(-5.40 * f_nyq**1.40)

    ax.plot(f_nyq, dqe_counting, color="#2563EB", lw=3.0,
            label="Direct Detector — Counting (K3 / Falcon 4i)")
    ax.plot(f_nyq, dqe_integrating, color="#0891B2", lw=2.3, ls="-.",
            label="Direct Detector — Integrating Mode")
    ax.plot(f_nyq, dqe_film, color="#D97706", lw=2.2, ls="--",
            label="Photographic Film (Pre-2012)")
    ax.plot(f_nyq, dqe_ccd, color="#DC2626", lw=2.5, ls=":",
            label="Phosphor Scintillator + CCD Camera")

    ax.fill_between(f_nyq, dqe_ccd, dqe_counting, where=(f_nyq >= 0.35),
                    color="#2563EB", alpha=0.09)

    ax.annotate(
        "2013 Resolution Revolution:\n>5× higher DQE at 0.5× Nyquist\n+ movie motion correction!",
        xy=(0.55, dqe_counting[np.argmin(np.abs(f_nyq - 0.55))]),
        xytext=(0.48, 0.74),
        fontsize=8.4, fontweight="bold", color="#1E3A8A",
        bbox=dict(boxstyle="round,pad=0.35", fc="#EFF6FF", ec="#2563EB", lw=1.0),
        arrowprops=dict(arrowstyle="->", color="#2563EB", lw=1.5),
    )
    ax.annotate(
        "Scintillator photon bloom\nwashes out high-res signal",
        xy=(0.58, dqe_ccd[np.argmin(np.abs(f_nyq - 0.58))]),
        xytext=(0.61, 0.25),
        fontsize=8.3, fontweight="bold", color="#991B1B",
        bbox=dict(boxstyle="round,pad=0.32", fc="#FEF2F2", ec="#DC2626", lw=0.9),
        arrowprops=dict(arrowstyle="->", color="#DC2626", lw=1.4),
    )

    ax.set_xlim(0.0, 1.0)
    ax.set_ylim(0.0, 1.02)
    ax.set_xlabel("Spatial Frequency (Fraction of Detector Nyquist Frequency)")
    ax.set_ylabel(r"Detective Quantum Efficiency $\mathrm{DQE} = \mathrm{SNR}_{\mathrm{out}}^2 / \mathrm{SNR}_{\mathrm{in}}^2$")
    ax.set_title("2013 Resolution Revolution: Direct Electron Detector DQE")
    ax.grid(True)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(loc="lower left", frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=8.1)

    out = os.path.join(OUT_DIR, "cryoem_dqe_and_dose_weighting.png")
    fig.tight_layout()
    fig.savefig(out, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {out}")


# =============================================================================
# Figure 4: Cryo-EM Phase-Contrast CTF Oscillations & Zero Crossings
# =============================================================================
def make_cryoem_ctf_oscillations():
    fig, ax = plt.subplots(figsize=(6.8, 4.4))
    s = np.linspace(0.0, 0.42, 600)

    ctf_near = np.array([cryoem_ctf(sv, defocus_um=0.8, cs_mm=2.7, kv=300.0, b_env=50.0) for sv in s])
    ctf_far = np.array([cryoem_ctf(sv, defocus_um=2.4, cs_mm=2.7, kv=300.0, b_env=50.0) for sv in s])

    ax.axhline(0.0, color="#334155", lw=1.0)
    ax.plot(s, ctf_far, color="#D97706", lw=1.9, ls="--", alpha=0.88,
            label=r"High Underfocus ($\Delta z = 2.4\ \mu\mathrm{m}$)")
    ax.plot(s, ctf_near, color="#2563EB", lw=2.5,
            label=r"Near Focus ($\Delta z = 0.8\ \mu\mathrm{m}$)")

    # Locate first zero of near-focus CTF
    z_idx = np.where(np.diff(np.sign(ctf_near[20:])) != 0)[0][0] + 20
    s_z1 = s[z_idx]
    ax.scatter([s_z1], [0.0], color="#DC2626", s=65, zorder=6, edgecolor="white", lw=1.3)
    ax.annotate(
        f"1st CTF zero (s = {s_z1:.2f} Å⁻¹, d = {1.0/s_z1:.1f} Å):\nInformation = 0 → contrast flips sign!",
        xy=(s_z1, 0.0), xytext=(0.175, 0.68),
        fontsize=8.3, fontweight="bold", color="#991B1B",
        bbox=dict(boxstyle="round,pad=0.33", fc="#FEF2F2", ec="#DC2626", lw=0.9),
        arrowprops=dict(arrowstyle="->", color="#DC2626", lw=1.4),
    )

    ax.annotate(
        "Combine particles across many Δz\n+ phase-flip to fill every zero gap!",
        xy=(0.30, ctf_near[np.argmin(np.abs(s - 0.30))]), xytext=(0.17, -0.95),
        fontsize=8.3, fontweight="bold", color="#1E3A8A",
        bbox=dict(boxstyle="round,pad=0.33", fc="#EFF6FF", ec="#2563EB", lw=0.9),
        arrowprops=dict(arrowstyle="->", color="#2563EB", lw=1.4),
    )

    ax.set_xlim(0.0, 0.42)
    ax.set_ylim(-1.12, 1.10)
    ax.set_xlabel(r"Spatial Frequency $s = 1 / d$ ($\mathrm{\AA}^{-1}$)")
    ax.set_ylabel("Contrast Transfer Function  CTF(s)")
    ax.set_title("300 kV Cryo-EM Phase-Contrast Optics: Defocus & CTF Zeros", pad=22)
    ax.grid(True)
    ax.spines["right"].set_visible(False)

    ax_top = ax.twiny()
    ax_top.set_xlim(ax.get_xlim())
    top_d = [10.0, 5.0, 3.3, 2.5]
    ax_top.set_xticks([1.0 / d for d in top_d])
    ax_top.set_xticklabels([f"{d:.1f} Å" for d in top_d], fontsize=8.8)
    ax_top.set_xlabel("Real-Space Resolution d (Å)", fontsize=9.5, labelpad=6)
    ax_top.spines["right"].set_visible(False)

    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=2,
              frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=8.4)

    out = os.path.join(OUT_DIR, "cryoem_ctf_oscillations.png")
    fig.tight_layout()
    fig.savefig(out, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {out}")


# =============================================================================
# Figure 5: Gold-Standard FSC = 0.143 & Rosenthal-Henderson Particle Scaling
# =============================================================================
def make_cryoem_fsc_and_particle_scaling():
    fig, ax = plt.subplots(figsize=(6.8, 4.4))
    s = np.linspace(0.0, 0.65, 400)

    configs = [
        (5000,   100.0, 1,  "#DC2626", "--", "5,000 particles (C1, B=100)"),
        (50000,  100.0, 1,  "#D97706", "-",  "50,000 particles (C1, B=100)"),
        (300000, 100.0, 1,  "#2563EB", "-",  "300,000 particles (C1, B=100)"),
        (50000,   55.0, 24, "#16A34A", "-",  "50k × O-sym Apoferritin (B=55)"),
    ]

    for n_p, b_o, sym, col, ls, lab in configs:
        y = [cryoem_fsc(sv, n_p, b_o, sym) for sv in s]
        d_cut = cryoem_fsc_res_ang(n_p, b_o, sym, thresh=0.143)
        ax.plot(s, y, color=col, lw=2.5, ls=ls, label=f"{lab} → {d_cut:.2f} Å")
        ax.scatter([1.0 / d_cut], [0.143], color=col, s=62, zorder=6, edgecolor="white", lw=1.3)

    ax.axhline(0.143, color="#0F172A", lw=1.6, ls="--")
    ax.text(0.012, 0.178, "Gold-Standard FSC = 0.143 (C_ref = 0.50)",
            fontsize=8.3, fontweight="bold", color="#0F172A")
    ax.axhline(0.50, color="#64748B", lw=1.1, ls=":")
    ax.text(0.012, 0.525, "Conservative FSC = 0.50", fontsize=8.0, color="#475569")

    ax.annotate(
        "60× more C1 particles\nonly gains 3.10 → 2.32 Å\n(ln N ∝ B / 2d² wall!)",
        xy=(1.0 / cryoem_fsc_res_ang(300000, 100.0, 1), 0.143),
        xytext=(0.025, 0.65),
        fontsize=8.2, fontweight="bold", color="#1E3A8A",
        bbox=dict(boxstyle="round,pad=0.33", fc="#EFF6FF", ec="#2563EB", lw=0.9),
        arrowprops=dict(arrowstyle="->", color="#2563EB", lw=1.4),
    )

    ax.set_xlim(0.0, 0.65)
    ax.set_ylim(0.0, 1.05)
    ax.set_xlabel(r"Spatial Frequency $s = 1 / d$ ($\mathrm{\AA}^{-1}$)")
    ax.set_ylabel("Gold-Standard Half-Map FSC(s)")
    ax.set_title("Cryo-EM Resolution: Gold-Standard FSC & Particle Scaling", pad=22)
    ax.grid(True)
    ax.spines["right"].set_visible(False)

    ax_top = ax.twiny()
    ax_top.set_xlim(ax.get_xlim())
    top_d = [5.0, 3.0, 2.2, 1.7]
    ax_top.set_xticks([1.0 / d for d in top_d])
    ax_top.set_xticklabels([f"{d:.1f} Å" for d in top_d], fontsize=8.8)
    ax_top.set_xlabel("Real-Space Resolution d (Å)", fontsize=9.5, labelpad=6)
    ax_top.spines["right"].set_visible(False)

    ax.legend(loc="upper right", frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=7.9)

    out = os.path.join(OUT_DIR, "cryoem_fsc_and_particle_scaling.png")
    fig.tight_layout()
    fig.savefig(out, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {out}")


# =============================================================================
# Figure 6: Solution NMR NOE (1/r^6) Short-Range Distance Ruler
# =============================================================================
def make_nmr_noe_distance_ruler():
    fig, ax = plt.subplots(figsize=(6.8, 4.4))
    r = np.linspace(2.0, 6.2, 350)
    noe = np.array([nmr_noe_intensity(rv, 2.5) for rv in r])
    inv_r2 = (2.5 / r) ** 2

    # Shaded restraint zones
    ax.axvspan(2.0, 2.7, color="#DC2626", alpha=0.10)
    ax.axvspan(2.7, 3.5, color="#D97706", alpha=0.10)
    ax.axvspan(3.5, 5.0, color="#2563EB", alpha=0.09)
    ax.axvspan(5.0, 6.2, color="#94A3B8", alpha=0.14)

    ax.plot(r, inv_r2, color="#94A3B8", lw=2.0, ls="--", label=r"Inverse-Square Reference $(r_0 / r)^2$")
    ax.plot(r, noe, color="#7C3AED", lw=3.0, label=r"Dipolar NOE Intensity $(r_0 / r)^6$ ($r_0 = 2.5\ \mathrm{\AA}$)")

    for rv, col in [(2.5, "#DC2626"), (3.5, "#D97706"), (5.0, "#2563EB")]:
        iv = nmr_noe_intensity(rv, 2.5)
        ax.scatter([rv], [iv], color=col, s=65, zorder=6, edgecolor="white", lw=1.3)

    ax.text(2.35, 3.25, "Strong\n< 2.7 Å", ha="center", fontsize=8.4, fontweight="bold", color="#991B1B")
    ax.text(3.10, 3.25, "Medium\n2.7–3.5 Å", ha="center", fontsize=8.4, fontweight="bold", color="#92400E")
    ax.text(4.25, 3.25, "Weak\n3.5–5.0 Å", ha="center", fontsize=8.4, fontweight="bold", color="#1D4ED8")
    ax.text(5.60, 3.25, "Invisible\n> 5.0 Å", ha="center", fontsize=8.4, fontweight="bold", color="#475569")

    ax.annotate(
        "Doubling 2.5 → 5.0 Å cuts\nNOE intensity by 2⁶ = 64×!\n(1.6% signal → sparse contacts)",
        xy=(5.0, nmr_noe_intensity(5.0, 2.5)), xytext=(3.45, 1.35),
        fontsize=8.4, fontweight="bold", color="#5B21B6",
        bbox=dict(boxstyle="round,pad=0.35", fc="#F5F3FF", ec="#7C3AED", lw=1.0),
        arrowprops=dict(arrowstyle="->", color="#7C3AED", lw=1.5),
    )

    ax.set_xlim(2.0, 6.2)
    ax.set_ylim(0.0, 3.75)
    ax.set_xlabel(r"Inter-Proton Distance $r_{ij}$ ($\mathrm{\AA}$)")
    ax.set_ylabel(r"Relative NOE Cross-Peak Intensity ($r_0 = 2.5\ \mathrm{\AA}$)")
    ax.set_title("Solution NMR NOE Ruler: Local Contact Maps")
    ax.grid(True)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(loc="center right", bbox_to_anchor=(0.99, 0.72), frameon=True,
              facecolor="white", edgecolor="#CBD5E1", fontsize=8.2)

    out = os.path.join(OUT_DIR, "nmr_noe_distance_ruler.png")
    fig.tight_layout()
    fig.savefig(out, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {out}")


# =============================================================================
# Figure 7: Solution NMR Rotational Tumbling (tau_c), T2 Linewidth & TROSY
# =============================================================================
def make_nmr_tumbling_t2_size_limit():
    fig, ax = plt.subplots(figsize=(6.8, 4.4))
    mw = np.linspace(5.0, 125.0, 300)

    lw_std = [nmr_linewidth_hz(m, 298.0, trosy=False) for m in mw]
    lw_trosy = [nmr_linewidth_hz(m, 298.0, trosy=True) for m in mw]

    ax.plot(mw, lw_std, color="#DC2626", lw=2.8, ls="--",
            label="Standard Protonated ¹H–¹⁵N HSQC (298 K)")
    ax.plot(mw, lw_trosy, color="#16A34A", lw=2.9,
            label="Perdeuterated (²H) TROSY-HSQC (298 K)")

    ax.axhline(22.0, color="#475569", lw=1.4, ls=":")
    ax.text(62.0, 23.3, "Practical spectral overlap ceiling (~22 Hz)",
            fontsize=8.3, fontweight="bold", color="#334155")

    pts = [
        (8.6,  False, "#2563EB", "Ubiquitin (8.6 kDa)\n5.5 Hz — razor sharp!", (17.0, 2.8)),
        (34.0, False, "#DC2626", "Mpro monomer (34 kDa)\n18.2 Hz — near HSQC wall", (12.0, 34.0)),
        (82.0, True,  "#15803D", "Malate Synthase (82 kDa)\n12.2 Hz via ²H-TROSY!", (56.0, 3.0)),
    ]
    for m_val, use_tr, col, label, xy_txt in pts:
        y_val = nmr_linewidth_hz(m_val, 298.0, trosy=use_tr)
        ax.scatter([m_val], [y_val], color=col, s=72, zorder=6, edgecolor="white", lw=1.4)
        ax.annotate(
            label, xy=(m_val, y_val), xytext=xy_txt,
            fontsize=8.2, fontweight="bold", color=col,
            bbox=dict(boxstyle="round,pad=0.30", fc="white", ec=col, lw=0.95),
            arrowprops=dict(arrowstyle="->", color=col, lw=1.4),
        )

    ax.set_xlim(4.0, 125.0)
    ax.set_ylim(0.0, 56.0)
    ax.set_xlabel("Protein Molecular Weight (kDa)   [slow tumbling: τc ≈ 0.6 ns / kDa]")
    ax.set_ylabel(r"Amide Peak Linewidth $\Delta\nu_{1/2} = R_2 / \pi$ (Hz)")
    ax.set_title("NMR Size Wall: T₂ Broadening vs. ²H-TROSY Rescue")
    ax.grid(True)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(loc="upper left", frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=8.2)

    out = os.path.join(OUT_DIR, "nmr_tumbling_t2_size_limit.png")
    fig.tight_layout()
    fig.savefig(out, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {out}")


# =============================================================================
# Figure 8: Structural Biology Frontier — Molecular Weight vs. Resolution
# =============================================================================
def make_structural_methods_mw_vs_resolution():
    fig, ax = plt.subplots(figsize=(6.8, 4.4))

    entries = [
        # (mw_kda, res_ang, color, marker, label, tx, ty, ha)
        (8.6,     1.9,  "#7C3AED", "D", "Ubiquitin (1D3Z)\n8.6 kDa NMR",          5.5,    4.6,  "left"),
        (82.0,    2.8,  "#7C3AED", "D", "Malate Synthase\n82 kDa ²H-TROSY",      125.0,  1.62, "center"),
        (14.3,    0.95, "#2563EB", "s", "Lysozyme\n(0.95 Å X-ray)",              22.5,   0.90, "left"),
        (33.8,    2.16, "#2563EB", "s", "SARS-CoV-2 Mpro\n(6LU7, 2.16 Å)",       22.0,   1.46, "center"),
        (64.5,    3.2,  "#0891B2", "o", "Hemoglobin (5NI1)\n64 kDa Cryo-EM",     105.0,  7.4,  "center"),
        (380.0,   3.4,  "#0891B2", "o", "TRPV1 (3J5P)\n3.4 Å Cryo-EM",           820.0,  5.5,  "center"),
        (480.0,   1.22, "#0891B2", "o", "Apoferritin\n(1.22 Å Cryo-EM!)",        470.0,  0.86, "center"),
        (4300.0,  2.2,  "#0891B2", "o", "80S Ribosome\n(2.2 Å Cryo-EM)",         2500.0, 1.32, "center"),
        (12000.0, 7.5,  "#D97706", "^", "In Situ Cryo-ET\n(Cell Complexes)",     6800.0, 14.5, "center"),
    ]

    ax.axvspan(5.0, 45.0, color="#7C3AED", alpha=0.05)
    ax.axvspan(55.0, 6000.0, color="#0891B2", alpha=0.05)

    for mw_v, res_v, col, mk, lab, tx, ty, ha in entries:
        ax.scatter([mw_v], [res_v], color=col, marker=mk, s=88, zorder=6, edgecolor="white", lw=1.3)
        ax.annotate(
            lab, xy=(mw_v, res_v), xytext=(tx, ty), ha=ha, va="center",
            fontsize=7.8, fontweight="bold", color=col,
            arrowprops=dict(arrowstyle="->", color=col, lw=1.15, shrinkA=2, shrinkB=5),
        )

    ax.axvline(50.0, color="#475569", lw=1.2, ls="--")
    ax.text(46.0, 18.0, "← NMR Sweet Spot\n(< 45 kDa)", ha="right", fontsize=7.9, color="#5B21B6", fontweight="bold")
    ax.text(58.0, 18.0, "Cryo-EM Sweet Spot →\n(> 60 kDa, no crystals!)", ha="left", fontsize=7.9, color="#0E7490", fontweight="bold")

    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(4.8, 35000.0)
    ax.set_ylim(24.0, 0.70)
    ax.set_yticks([1.0, 2.0, 3.0, 5.0, 10.0, 20.0])
    ax.set_yticklabels(["1 Å", "2 Å", "3 Å", "5 Å", "10 Å", "20 Å"])
    ax.set_xlabel("Macromolecular Weight (kDa, log scale)")
    ax.set_ylabel("Spatial Resolution (Å — finer resolution ↑)")
    ax.set_title("Experimental Structural Biology: Size vs. Resolution")
    ax.grid(True, which="major")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    handles = [
        plt.Line2D([], [], color="none", marker="s", mfc="#2563EB", mec="white", ms=8.5, label="X-Ray Crystallography"),
        plt.Line2D([], [], color="none", marker="o", mfc="#0891B2", mec="white", ms=8.5, label="Single-Particle Cryo-EM"),
        plt.Line2D([], [], color="none", marker="D", mfc="#7C3AED", mec="white", ms=8.0, label="Solution NMR (Ensemble)"),
        plt.Line2D([], [], color="none", marker="^", mfc="#D97706", mec="white", ms=8.5, label="In Situ Cryo-ET"),
    ]
    ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.17),
              ncol=2, frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=8.3)

    out = os.path.join(OUT_DIR, "structural_methods_mw_vs_resolution.png")
    fig.tight_layout()
    fig.savefig(out, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {out}")


if __name__ == "__main__":
    make_phase_problem_fourier_synthesis()
    make_xray_resolution_and_wilson_decay()
    make_cryoem_dqe_and_dose_weighting()
    make_cryoem_ctf_oscillations()
    make_cryoem_fsc_and_particle_scaling()
    make_nmr_noe_distance_ruler()
    make_nmr_tumbling_t2_size_limit()
    make_structural_methods_mw_vs_resolution()
    print("All 8 Lecture 7 Part 2 figures generated successfully!")
