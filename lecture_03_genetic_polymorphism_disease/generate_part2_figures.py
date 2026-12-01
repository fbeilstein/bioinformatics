#!/usr/bin/env python3
"""
Generate 6 reproducible, publication-grade single-panel 200-DPI figures for
Lecture 3, Part 2: Instrumental Methods (Genetic Polymorphism & Disease).

Leaves all 5 existing Part 3 figures and all wiki_* images untouched.
Creates 6 standalone single-panel figures in lecture_03_genetic_polymorphism_disease/images/:
  1. wes_exon_spikes_and_valleys.png
  2. gc_bias_and_fold80.png
  3. reference_capture_bias_tm.png
  4. library_saturation_duplicates.png
  5. overdispersed_exome_depth.png
  6. umi_duplex_error_floor.png
"""

from pathlib import Path
import numpy as np
from scipy.stats import poisson, nbinom, binom
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT_DIR = Path(__file__).resolve().parent / "images"
OUT_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10,
    "axes.titlesize": 11.4,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.9,
    "axes.edgecolor": "#475569",
    "axes.linewidth": 0.9,
    "xtick.labelsize": 8.9,
    "ytick.labelsize": 8.9,
    "legend.fontsize": 8.2,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
})

C_BLUE = "#2563EB"
C_PURPLE = "#7C3AED"
C_TEAL = "#0D9488"
C_GREEN = "#16A34A"
C_ORANGE = "#EA580C"
C_RED = "#DC2626"
C_SLATE = "#334155"
C_MUTED = "#64748B"


# ---------------------------------------------------------------------------
# Exact Physical Models (exported for JS-vs-Python cross-checks)
# ---------------------------------------------------------------------------

def capture_alt_aaf(bait_len=100, var_bp=1, stringency=1.0):
    """
    Thermodynamic mismatch destabilization model for solution-phase hybridization capture.
    Each disrupted bp lowers duplex T_m roughly proportional to 1 / bait_len, reducing
    ALT capture probability via Boltzmann factor exp(-stringency * delta_G_eff).
    Returns (delta_tm_c, rel_alt_eff, expected_het_aaf).
    """
    # Empirical SantaLucia-like scaling: ~0.95 C per mismatch per 100 nt for SNPs,
    # larger bubble penalty for multi-bp indels
    eff_mm = 1.0 + 0.72 * (var_bp - 1)
    delta_tm = (95.0 / bait_len) * eff_mm
    # Relative capture affinity of ALT vs REF probe duplex
    rel_eff = float(np.exp(-0.125 * stringency * delta_tm))
    het_aaf = rel_eff / (1.0 + rel_eff)
    return float(delta_tm), rel_eff, float(het_aaf)


def unique_molecules(raw_reads, unique_pool):
    """Exact Lander-Waterman finite-library recovery U(R) = M * (1 - exp(-R / M))."""
    raw_reads = np.asarray(raw_reads, dtype=float)
    return unique_pool * (1.0 - np.exp(-raw_reads / unique_pool))


def nb_params_from_fold80(mean_depth, fold80):
    """
    Map target mean depth and empirical Fold-80 uniformity penalty (1.2 .. 2.5)
    to Negative Binomial dispersion r (higher r -> tighter/more uniform coverage).
    """
    # Fold-80 ~ 1.0 + 1.15 / sqrt(r)  =>  r = (1.15 / max(0.12, fold80 - 1.0))^2
    r = (1.15 / max(0.12, fold80 - 1.0)) ** 2
    p = r / (r + mean_depth)
    return float(r), float(p)


def nb_tail_ge(k_min, mean_depth, fold80):
    """Exact P(DP >= k_min) under overdispersed Negative Binomial exome coverage."""
    r, p = nb_params_from_fold80(mean_depth, fold80)
    return float(1.0 - nbinom.cdf(k_min - 1, r, p))


def poisson_tail_ge(k_min, mean_depth):
    """Exact P(DP >= k_min) under ideal uniform Poisson WGS coverage."""
    return float(1.0 - poisson.cdf(k_min - 1, mean_depth))


# ---------------------------------------------------------------------------
# Figure 1: Synthetic BRCA1-Like Exome Depth Profile (Spikes vs. Valleys)
# ---------------------------------------------------------------------------

def fig1_wes_exon_spikes():
    rng = np.random.default_rng(31)
    pos_kb = np.linspace(0, 126, 2520)  # 50 bp resolution across 126 kb BRCA1 locus
    # Low off-target intronic background (~3-4x median)
    depth = rng.poisson(3.2, size=len(pos_kb)).astype(float)

    # 14 representative targeted BRCA1 exons (including big Exon 11 ~3.4 kb near 56 kb!)
    exons = [
        (6.0, 0.25, 180), (14.5, 0.22, 260), (22.0, 0.30, 340), (31.0, 0.28, 410),
        (41.5, 0.35, 310), (54.0, 3.40, 890), (68.0, 0.32, 460), (77.5, 0.24, 290),
        (86.0, 0.36, 520), (96.0, 0.25, 380), (104.5, 0.30, 620), (112.0, 0.28, 430),
        (118.5, 0.40, 350), (123.0, 0.55, 220),
    ]
    for center, width, peak in exons:
        # Flat exon top + smooth ~0.25 kb near-bait overhang shoulders!
        dist = np.maximum(0.0, np.abs(pos_kb - center) - width / 2.0)
        contrib = peak * np.exp(-0.5 * (dist / 0.22) ** 2)
        depth += contrib * rng.normal(1.0, 0.04, size=len(pos_kb))
    depth = np.maximum(0.0, depth)

    fig, ax = plt.subplots(figsize=(6.6, 4.3), dpi=200)
    ax.fill_between(pos_kb, 0, depth, color=C_BLUE, alpha=0.22)
    ax.plot(pos_kb, depth, color=C_BLUE, lw=1.15, label="Exome read depth (BRCA1-like 126 kb)")
    ax.axhline(15, color=C_RED, ls="--", lw=1.5, label="Practice 3 filter cutoff (DP = 15×)")

    # Annotate Exon 11 spike and off-target intronic valley
    ax.annotate("Targeted Exon 11\n(~900× peak + shoulders)",
                xy=(54.5, 890), xytext=(72, 820),
                fontsize=8.0, fontweight="bold", color=C_BLUE,
                arrowprops=dict(arrowstyle="->", color=C_BLUE, lw=1.3),
                bbox=dict(boxstyle="round,pad=0.22", fc="white", ec=C_BLUE, alpha=0.95))
    ax.annotate("Off-target intronic valley\n(median ~4× → rs12516 DP=2!)",
                xy=(36.0, 4.0), xytext=(8, 620),
                fontsize=7.9, fontweight="bold", color=C_RED,
                arrowprops=dict(arrowstyle="->", color=C_RED, lw=1.3),
                bbox=dict(boxstyle="round,pad=0.22", fc="#FEF2F2", ec="#FCA5A5", alpha=0.96))

    ax.set_xlim(0, 126)
    ax.set_ylim(0, 1040)
    ax.set_xlabel("Genomic Position Across 126 kb BRCA1 Locus (kb)")
    ax.set_ylabel("Sequencing Read Depth (×)")
    ax.set_title("Exome Capture Depth: Sharp Exon Spikes & Intronic Valleys", pad=8)
    ax.legend(loc="upper right", framealpha=0.96, fontsize=7.9)
    ax.grid(True, alpha=0.24)

    fig.subplots_adjust(left=0.12, right=0.975, top=0.90, bottom=0.14)
    fig.savefig(OUT_DIR / "wes_exon_spikes_and_valleys.png", dpi=200)
    plt.close(fig)


# ---------------------------------------------------------------------------
# Figure 2: GC-Content Coverage Bias & Fold-80 Uniformity
# ---------------------------------------------------------------------------

def fig2_gc_bias_and_fold80():
    gc = np.linspace(20, 84, 240)
    # Uniform modern capture kit (Fold-80 ~ 1.38) vs legacy skewed kit (Fold-80 ~ 2.35)
    rel_good = 1.12 * np.exp(-0.5 * ((gc - 48.0) / 18.5) ** 2)
    rel_poor = 1.32 * np.exp(-0.5 * ((gc - 47.0) / 12.0) ** 2)

    fig, ax = plt.subplots(figsize=(6.6, 4.3), dpi=200)
    ax.axvspan(68, 84, color="#FEF2F2", alpha=0.75, zorder=0)
    ax.plot(gc, rel_good, "-", color=C_GREEN, lw=2.6, label="Uniform capture kit (Fold-80 ≈ 1.4)")
    ax.plot(gc, rel_poor, "--", color=C_ORANGE, lw=2.3, label="Skewed / high-PCR kit (Fold-80 ≈ 2.4)")
    ax.axhline(1.0, color=C_MUTED, ls=":", lw=1.2, label="Ideal uniform mean (1.0×)")
    ax.axhline(0.2, color=C_RED, ls="-.", lw=1.2)
    ax.text(21.5, 0.22, "Coverage dropout risk (< 0.2× mean)", fontsize=7.8, fontweight="bold", color=C_RED)

    ax.annotate("GC-rich 1st exons &\nCpG islands (>70% GC)\n→ silent coverage holes!",
                xy=(74, 0.16), xytext=(62.0, 1.06),
                fontsize=7.9, fontweight="bold", color=C_RED,
                arrowprops=dict(arrowstyle="->", color=C_RED, lw=1.3),
                bbox=dict(boxstyle="round,pad=0.24", fc="white", ec=C_RED, alpha=0.95))

    ax.set_xlim(20, 84)
    ax.set_ylim(0, 1.48)
    ax.set_xlabel("Targeted Exon GC Content (%)")
    ax.set_ylabel("Relative Normalized Read Depth (× Mean)")
    ax.set_title("GC-Content Dropout & Target Uniformity (Fold-80 Penalty)", pad=8)
    ax.legend(loc="upper left", framealpha=0.96, fontsize=7.8)
    ax.grid(True, alpha=0.25)

    fig.subplots_adjust(left=0.11, right=0.975, top=0.90, bottom=0.14)
    fig.savefig(OUT_DIR / "gc_bias_and_fold80.png", dpi=200)
    plt.close(fig)


# ---------------------------------------------------------------------------
# Figure 3: Reference Capture Bias (Thermodynamic Mismatch -> Shifted AAF)
# ---------------------------------------------------------------------------

def fig3_reference_capture_bias():
    var_lens = np.arange(0, 13)  # 0 = REF/REF control, 1 = SNP, 2..12 = Indels
    fig, ax = plt.subplots(figsize=(6.6, 4.3), dpi=200)

    for bait_len, col, ls, lbl in [
        (120, C_GREEN,  "-",  "120 nt RNA/DNA bait (tolerant)"),
        (90,  C_BLUE,   "--", "90 nt bait (standard WES)"),
        (65,  C_RED,    "-.", "65 nt short probe (high bias!)"),
    ]:
        aafs = [0.50 if v == 0 else capture_alt_aaf(bait_len, v, 1.0)[2] for v in var_lens]
        ax.plot(var_lens, np.array(aafs) * 100.0, ls=ls, marker="o", ms=4.6, color=col, lw=2.3, label=lbl)

    ax.axhline(50.0, color=C_MUTED, ls=":", lw=1.2)
    # Mark Practice 3 rs3092994 SNP at var_bp=1 (~47.5% AAF)
    _, _, aaf_snp = capture_alt_aaf(90, 1, 1.0)
    ax.scatter([1], [aaf_snp * 100.0], s=72, color=C_PURPLE, edgecolors="white", lw=1.5, zorder=7)
    ax.annotate("SNP mismatch (e.g. rs3092994):\nAAF shifts 50% → ~47%",
                xy=(1, aaf_snp * 100.0), xytext=(2.8, 48.2),
                fontsize=7.9, fontweight="bold", color=C_PURPLE,
                arrowprops=dict(arrowstyle="->", color=C_PURPLE, lw=1.3),
                bbox=dict(boxstyle="round,pad=0.22", fc="#F5F3FF", ec="#DDD6FE", alpha=0.96))

    ax.annotate("Larger indels destabilize\nprobe duplex → severe\nALT under-capture!",
                xy=(7, capture_alt_aaf(65, 7, 1.0)[2] * 100.0), xytext=(0.45, 27.0),
                fontsize=7.9, fontweight="bold", color=C_RED,
                arrowprops=dict(arrowstyle="->", color=C_RED, lw=1.3),
                bbox=dict(boxstyle="round,pad=0.22", fc="#FEF2F2", ec="#FCA5A5", alpha=0.96))

    ax.set_xlim(-0.3, 12.4)
    ax.set_ylim(16, 54)
    ax.set_xticks([0, 1, 3, 6, 9, 12])
    ax.set_xticklabels(["0\n(No var)", "1 bp\n(SNP)", "3 bp\n(Codon)", "6 bp\n(Indel)", "9 bp\n(Indel)", "12 bp\n(Indel)"], fontsize=8.3)
    ax.set_xlabel("Disrupted Variant Size Under Reference-Designed Bait")
    ax.set_ylabel("Expected Heterozygote ALT Fraction (%)")
    ax.set_title("Reference Capture Bias: Bait Mismatches Pull Het AAF < 50%", pad=8)
    ax.legend(loc="lower left", framealpha=0.96, fontsize=7.9)
    ax.grid(True, alpha=0.25)

    fig.subplots_adjust(left=0.11, right=0.975, top=0.90, bottom=0.16)
    fig.savefig(OUT_DIR / "reference_capture_bias_tm.png", dpi=200)
    plt.close(fig)


# ---------------------------------------------------------------------------
# Figure 4: Post-Capture PCR & Library Complexity Saturation
# ---------------------------------------------------------------------------

def fig4_library_saturation():
    raw_r = np.linspace(0, 350, 260)
    fig, ax = plt.subplots(figsize=(6.6, 4.3), dpi=200)

    ax.plot(raw_r, raw_r, ":", color=C_MUTED, lw=1.4, label="Ideal zero-duplicate line (U = R)")
    for m_pool, col, ls, lbl in [
        (300, C_GREEN,  "-",  "High-complexity capture (M = 300 molecules)"),
        (120, C_BLUE,   "--", "Moderate capture (M = 120 molecules)"),
        (45,  C_RED,    "-.", "Low-input / over-PCR library (M = 45)"),
    ]:
        u = unique_molecules(raw_r, m_pool)
        ax.plot(raw_r, u, ls=ls, color=col, lw=2.5, label=lbl)

    # Mark Practice 3 ~11% duplicate operating point (R/M ~ 0.24 => dup ~ 11%)
    r_p3 = 72.0
    u_p3 = float(unique_molecules(r_p3, 300.0))
    ax.scatter([r_p3], [u_p3], s=64, color=C_PURPLE, edgecolors="white", lw=1.4, zorder=6)
    ax.annotate("NA12878 BRCA1 (~11% dups):\nstill near linear regime",
                xy=(r_p3, u_p3), xytext=(12, 136),
                fontsize=7.9, fontweight="bold", color=C_PURPLE,
                arrowprops=dict(arrowstyle="->", color=C_PURPLE, lw=1.3),
                bbox=dict(boxstyle="round,pad=0.22", fc="#F5F3FF", ec="#DDD6FE", alpha=0.96))

    ax.annotate("Saturated plateau:\nextra reads = 85%+ dups!",
                xy=(285, 46), xytext=(205, 72),
                fontsize=7.9, fontweight="bold", color=C_RED,
                arrowprops=dict(arrowstyle="->", color=C_RED, lw=1.3),
                bbox=dict(boxstyle="round,pad=0.22", fc="#FEF2F2", ec="#FCA5A5", alpha=0.96))

    ax.set_xlim(0, 350)
    ax.set_ylim(0, 260)
    ax.set_xlabel("Raw Sequenced Reads per Targeted Locus R")
    ax.set_ylabel("Unique Deduplicated Depth U(R) = M(1 − e⁻ᴿ/ᴹ)")
    ax.set_title("Post-Capture PCR Saturation & FLAG 0x400 Duplicate Yield", pad=8)
    ax.legend(loc="upper left", framealpha=0.96, fontsize=7.8)
    ax.grid(True, alpha=0.25)

    fig.subplots_adjust(left=0.11, right=0.975, top=0.90, bottom=0.14)
    fig.savefig(OUT_DIR / "library_saturation_duplicates.png", dpi=200)
    plt.close(fig)


# ---------------------------------------------------------------------------
# Figure 5: Poisson WGS vs. Overdispersed Negative-Binomial WES Depth
# ---------------------------------------------------------------------------

def fig5_overdispersed_exome():
    k = np.arange(0, 220)
    fig, ax = plt.subplots(figsize=(6.6, 4.3), dpi=200)

    # 30x WGS (tight Poisson) vs 30x WES (heavy left tail!) vs 100x clinical WES
    p_wgs = poisson.pmf(k, 30)
    r30, p30 = nb_params_from_fold80(30, 1.75)
    p_wes30 = nbinom.pmf(k, r30, p30)
    r100, p100 = nb_params_from_fold80(100, 1.75)
    p_wes100 = nbinom.pmf(k, r100, p100)

    pct_wgs = poisson_tail_ge(20, 30) * 100.0
    pct_wes30 = nb_tail_ge(20, 30, 1.75) * 100.0
    pct_wes100 = nb_tail_ge(20, 100, 1.75) * 100.0

    ax.plot(k, p_wgs, "-", color=C_GREEN, lw=2.5, label=f"30× WGS Poisson ({pct_wgs:.1f}% ≥ 20×)")
    ax.fill_between(k, 0, p_wgs, color=C_GREEN, alpha=0.12)

    ax.plot(k, p_wes30, "--", color=C_RED, lw=2.3, label=f"30× WES Fold-80=1.75 ({pct_wes30:.1f}% ≥ 20×!)")
    ax.fill_between(k, 0, p_wes30, where=(k < 20), color=C_RED, alpha=0.25)

    ax.plot(k, p_wes100, "-", color=C_BLUE, lw=2.5, label=f"100× Clinical WES ({pct_wes100:.1f}% ≥ 20×)")
    ax.fill_between(k, 0, p_wes100, color=C_BLUE, alpha=0.12)

    ax.axvline(20, color=C_PURPLE, ls="--", lw=1.6)
    ax.annotate("Clinical DP ≥ 20× cutoff\n(30× WES fails 36% of exons!)",
                xy=(20, 0.036), xytext=(56, 0.055),
                fontsize=7.9, fontweight="bold", color=C_PURPLE,
                arrowprops=dict(arrowstyle="->", color=C_PURPLE, lw=1.3),
                bbox=dict(boxstyle="round,pad=0.22", fc="#F5F3FF", ec="#DDD6FE", alpha=0.96))

    ax.set_xlim(0, 210)
    ax.set_ylim(0, 0.082)
    ax.set_xlabel("Sequencing Read Depth at Targeted Exon Base (×)")
    ax.set_ylabel("Probability Density P(DP = k)")
    ax.set_title("Why Clinical WES Targets 100× While WGS Needs Only 30×", pad=8)
    ax.legend(loc="upper right", framealpha=0.96, fontsize=7.8)
    ax.grid(True, alpha=0.25)

    fig.subplots_adjust(left=0.12, right=0.975, top=0.90, bottom=0.14)
    fig.savefig(OUT_DIR / "overdispersed_exome_depth.png", dpi=200)
    plt.close(fig)


# ---------------------------------------------------------------------------
# Figure 6: Breaking the Sequencing Error Floor (UMIs & Duplex Consensus)
# ---------------------------------------------------------------------------

def fig6_umi_duplex_floor():
    fig, ax = plt.subplots(figsize=(6.6, 4.3), dpi=200)

    methods = [
        "Raw Illumina\nSBS (Q30)",
        "Single-Strand\nUMI (SSCS)",
        "Duplex UMI\nConsensus (DCS)",
    ]
    rates = [1e-3, 1e-5, 1e-7]
    cols = [C_RED, C_ORANGE, C_GREEN]
    x = np.arange(len(methods))

    bars = ax.bar(x, rates, width=0.52, color=cols, alpha=0.84, edgecolor="white", lw=1.2, zorder=3)
    for xi, rv, col in zip(x, rates, cols):
        lbl = f"{rv:.0e}\n(Q{int(-10*np.log10(rv))})"
        ax.text(xi, rv * 1.45, lbl, ha="center", va="bottom", fontsize=8.3, fontweight="bold", color=col)

    # Overlay clinical VAF detection horizons
    horizons = [
        (0.50,  C_BLUE,   "Germline Het VAF = 50% (NA12878 WES)"),
        (0.05,  C_PURPLE, "Tumor Biopsy Subclone VAF = 5%"),
        (0.001, C_TEAL,   "ctDNA Liquid Biopsy VAF = 0.1% (needs UMI/Duplex!)"),
    ]
    for yv, col, txt in horizons:
        ax.axhline(yv, color=col, ls="--", lw=1.4, zorder=4)
        ax.text(2.42, yv * 1.18, txt, ha="right", va="bottom", fontsize=7.7, fontweight="bold", color=col)

    ax.set_yscale("log")
    ax.set_xlim(-0.55, 2.52)
    ax.set_ylim(2e-8, 3.0)
    ax.set_xticks(x)
    ax.set_xticklabels(methods, fontsize=8.8, fontweight="bold")
    ax.set_ylabel("Per-Base False-Positive Error Floor / VAF (log)")
    ax.set_title("UMI & Duplex Consensus Break the Q30 Error Floor for ctDNA", pad=8)
    ax.grid(True, axis="y", which="major", alpha=0.25)

    fig.subplots_adjust(left=0.13, right=0.975, top=0.90, bottom=0.15)
    fig.savefig(OUT_DIR / "umi_duplex_error_floor.png", dpi=200)
    plt.close(fig)


if __name__ == "__main__":
    print("Generating Lecture 3 Part 2 figures...")
    fig1_wes_exon_spikes()
    fig2_gc_bias_and_fold80()
    fig3_reference_capture_bias()
    fig4_library_saturation()
    fig5_overdispersed_exome()
    fig6_umi_duplex_floor()
    print(f"All 6 figures generated cleanly in {OUT_DIR}")
