#!/usr/bin/env python3
"""
Generate 4 reproducible, publication-grade 200-DPI figures for
Lecture 1, Part 2: Instrumental Methods (The Molecular Blueprint).

Leaves all 4 existing Part 3 figures and all wiki_* images untouched.
Creates 8 new figures in lecture_01_the_molecular_blueprint/images/:
  1a. library_prep_construct.png
  1b. shotgun_insert_distribution.png
  2a. illumina_phasing_decay.png
  2b. illumina_2color_polyg.png
  3a. nanopore_squiggle_homopolymer.png
  3b. pacbio_hifi_consensus_gain.png
  4a. lander_waterman_coverage.png
  4b. kmer_survival_error_rate.png
"""

from pathlib import Path
from math import comb
import numpy as np
from scipy.stats import poisson
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.patches import FancyBboxPatch, Rectangle

OUT_DIR = Path(__file__).resolve().parent / "images"
OUT_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10,
    "axes.titlesize": 11.2,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.8,
    "axes.edgecolor": "#475569",
    "axes.linewidth": 0.9,
    "xtick.labelsize": 8.8,
    "ytick.labelsize": 8.8,
    "legend.fontsize": 8.3,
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
# Exact Physical Models (also used for JS-vs-Python cross-checks)
# ---------------------------------------------------------------------------

def simulate_phasing_markov(n_cycles=150, p_ph=0.0022, p_pre=0.0012, sigma_opt=0.14):
    """Exact 1D Markov chain for Illumina cluster phasing & pre-phasing."""
    max_pos = n_cycles + 25
    dist = np.zeros(max_pos)
    dist[0] = 1.0
    p_norm = 1.0 - p_ph - p_pre

    sync = np.zeros(n_cycles)
    lag1 = np.zeros(n_cycles)
    lead1 = np.zeros(n_cycles)
    phred = np.zeros(n_cycles)

    for t in range(1, n_cycles + 1):
        nxt = np.zeros(max_pos)
        nxt += p_ph * dist
        nxt[1:] += p_norm * dist[:-1]
        nxt[2:] += p_pre * dist[:-2]
        dist = nxt
        f_sync = dist[t]
        sync[t - 1] = f_sync
        lag1[t - 1] = dist[t - 1]
        lead1[t - 1] = dist[t + 1]
        snr = f_sync / (sigma_opt + 0.52 * (1.0 - f_sync))
        p_err = min(0.75, max(1e-4, 0.75 * np.exp(-0.5 * snr * snr)))
        phred[t - 1] = -10.0 * np.log10(p_err)

    return sync, lag1, lead1, phred


def pacbio_hifi_error(n_passes, p_single=0.10):
    """Exact binomial majority-vote error probability across n independent SMRTbell passes."""
    half = n_passes // 2
    if n_passes % 2 == 1:
        p_err = sum(comb(n_passes, k) * (p_single ** k) * ((1.0 - p_single) ** (n_passes - k))
                    for k in range(half + 1, n_passes + 1))
    else:
        p_err = 0.5 * comb(n_passes, half) * (p_single ** half) * ((1.0 - p_single) ** half)
        p_err += sum(comb(n_passes, k) * (p_single ** k) * ((1.0 - p_single) ** (n_passes - k))
                     for k in range(half + 1, n_passes + 1))
    return float(max(p_err, 1e-12))


# ---------------------------------------------------------------------------
# Figure 1a & 1b: Shotgun Library Construct & Insert Distribution (split)
# ---------------------------------------------------------------------------

def fig1_library_prep_and_paired_end():
    # Figure 1a: Construct & 3 insert-length regimes
    fig, ax = plt.subplots(figsize=(7.6, 4.3), dpi=200)
    ax.set_xlim(0, 10.8)
    ax.set_ylim(0.1, 6.15)
    ax.axis("off")
    ax.set_title("Paired-End Library Construct & Insert Regimes (L = 150 bp)", pad=8)

    # Top bar: Full library construct anatomy
    ax.text(0.15, 5.72, "Ligated DNA Molecule (Flow-Cell Ready):", fontsize=8.8, fontweight="bold", color=C_SLATE)
    blocks = [
        (0.15, 1.25, "#7C3AED", "P5"),
        (1.40, 0.90, "#A855F7", "i5"),
        (2.30, 0.95, "#2563EB", "Rd1"),
        (3.25, 4.30, "#0D9488", "Genomic Insert (I bp)"),
        (7.55, 0.95, "#EA580C", "Rd2"),
        (8.50, 0.90, "#F97316", "i7"),
        (9.40, 1.25, "#DC2626", "P7"),
    ]
    for x0, w, col, lbl in blocks:
        ax.add_patch(FancyBboxPatch((x0, 4.92), w - 0.05, 0.56, boxstyle="round,pad=0.04",
                                    fc=col, ec="white", lw=1.0))
        ax.text(x0 + (w - 0.05) / 2, 5.20, lbl, ha="center", va="center", color="white",
                fontsize=8.2 if len(lbl) < 10 else 8.6, fontweight="bold")

    # Three insert size regimes
    regimes = [
        (3.52, "1. Normal Gapped Pair  (I > 2L, e.g. I = 400 bp)", 4.4, 1.9, False, C_GREEN, "Pure DNA;\nunsequenced gap"),
        (2.02, "2. Overlapping Pair  (L < I < 2L, e.g. I = 220 bp)", 3.1, 2.0, False, C_BLUE, "Center overlap\nerror-corrects!"),
        (0.52, "3. Short Insert Read-Through  (I < L, e.g. I = 95 bp)", 1.65, 2.2, True, C_RED, "Adapter read-through\n→ fastp strips!"),
    ]
    for y0, title, ins_w, read_w, is_short, col, note in regimes:
        ax.text(0.15, y0 + 0.96, title, fontsize=8.5, fontweight="bold", color=col)
        x_mid = 3.75
        x_l = x_mid - ins_w / 2
        x_r = x_mid + ins_w / 2
        # Left adapter, insert, right adapter
        ax.add_patch(Rectangle((x_l - 1.12, y0 + 0.52), 1.12, 0.28, fc="#CBD5E1", ec=C_SLATE, lw=0.7))
        ax.add_patch(Rectangle((x_l, y0 + 0.52), ins_w, 0.28, fc="#CCFBF1", ec=C_TEAL, lw=1.0))
        ax.add_patch(Rectangle((x_r, y0 + 0.52), 1.12, 0.28, fc="#CBD5E1", ec=C_SLATE, lw=0.7))
        ax.text(x_l - 0.56, y0 + 0.66, "Adp A", ha="center", va="center", fontsize=7.0, color=C_SLATE)
        ax.text(x_r + 0.56, y0 + 0.66, "Adp B", ha="center", va="center", fontsize=7.0, color=C_SLATE)

        # Read 1 (5'->3' from x_l)
        r1_end = x_l + read_w
        if is_short:
            ax.annotate("", xy=(x_r, y0 + 0.34), xytext=(x_l, y0 + 0.34),
                        arrowprops=dict(arrowstyle="-", color=C_BLUE, lw=2.6))
            ax.annotate("", xy=(r1_end, y0 + 0.34), xytext=(x_r, y0 + 0.34),
                        arrowprops=dict(arrowstyle="-|>", color=C_RED, lw=2.8))
        else:
            ax.annotate("", xy=(r1_end, y0 + 0.34), xytext=(x_l, y0 + 0.34),
                        arrowprops=dict(arrowstyle="-|>", color=C_BLUE, lw=2.4))
        ax.text(x_l - 0.12, y0 + 0.34, "R1", ha="right", va="center", fontsize=7.8, fontweight="bold", color=C_BLUE)

        # Read 2 (3'<-5' from x_r)
        r2_end = x_r - read_w
        if is_short:
            ax.annotate("", xy=(x_l, y0 + 0.12), xytext=(x_r, y0 + 0.12),
                        arrowprops=dict(arrowstyle="-", color=C_ORANGE, lw=2.6))
            ax.annotate("", xy=(r2_end, y0 + 0.12), xytext=(x_l, y0 + 0.12),
                        arrowprops=dict(arrowstyle="-|>", color=C_RED, lw=2.8))
        else:
            ax.annotate("", xy=(r2_end, y0 + 0.12), xytext=(x_r, y0 + 0.12),
                        arrowprops=dict(arrowstyle="-|>", color=C_ORANGE, lw=2.4))
        ax.text(x_r + 0.12, y0 + 0.12, "R2", ha="left", va="center", fontsize=7.8, fontweight="bold", color=C_ORANGE)

        ax.text(7.55, y0 + 0.42, note, ha="left", va="center", fontsize=8.0,
                fontweight="bold" if is_short else "normal", color=col,
                bbox=dict(boxstyle="round,pad=0.24", fc="#FEF2F2" if is_short else "#F8FAFC",
                          ec="#FCA5A5" if is_short else "#CBD5E1"))

    fig.subplots_adjust(left=0.015, right=0.985, top=0.90, bottom=0.03)
    fig.savefig(OUT_DIR / "library_prep_construct.png", dpi=200)
    plt.close(fig)

    # Figure 1b: Fragment Insert Size Distribution showing short-insert tail + PCR dup callout
    fig2, ax2 = plt.subplots(figsize=(6.4, 4.3), dpi=200)
    x = np.linspace(40, 520, 300)
    pdf = (1.0 / (75 * np.sqrt(2 * np.pi))) * np.exp(-0.5 * ((x - 260) / 75) ** 2)
    ax2.plot(x, pdf * 1000, color=C_BLUE, lw=2.4, label="Sheared fragment sizes (μ = 260 bp)")
    ax2.fill_between(x, 0, pdf * 1000, where=(x < 150), color=C_RED, alpha=0.35, label="I < L: Adapter read-through!")
    ax2.fill_between(x, 0, pdf * 1000, where=(x >= 150) & (x <= 300), color=C_BLUE, alpha=0.14, label="L ≤ I ≤ 2L: Overlapping mates")
    ax2.fill_between(x, 0, pdf * 1000, where=(x > 300), color=C_GREEN, alpha=0.14, label="I > 2L: Gapped mates")
    ax2.axvline(150, color=C_RED, ls="--", lw=1.6)
    ax2.text(144, 5.5, "Read len\nL = 150 bp", ha="right", va="top", fontsize=8.3, fontweight="bold", color=C_RED)

    ax2.text(0.97, 0.46,
             "Two Library Consequences:\n"
             "• 50/50 strand sampling\n"
             "  → needs canonical k-mers!\n"
             "• Pre-seq PCR cycles\n"
             "  → clonal PCR duplicates",
             transform=ax2.transAxes, ha="right", va="center", fontsize=8.1, color=C_SLATE,
             bbox=dict(boxstyle="round,pad=0.28", fc="#FFF7ED", ec="#FDBA74", alpha=0.95))

    ax2.set_xlim(40, 520)
    ax2.set_ylim(0, 6.4)
    ax2.set_xlabel("Physical DNA Insert Length I (bp)")
    ax2.set_ylabel("Relative Density (×10⁻³)")
    ax2.set_title("Shotgun Insert Distribution & Strand/PCR Artifacts", pad=8)
    ax2.legend(loc="upper right", framealpha=0.95, fontsize=7.8)
    ax2.grid(True, alpha=0.25)

    fig2.subplots_adjust(left=0.12, right=0.975, top=0.90, bottom=0.14)
    fig2.savefig(OUT_DIR / "shotgun_insert_distribution.png", dpi=200)
    plt.close(fig2)


# ---------------------------------------------------------------------------
# Figure 2a & 2b: Illumina Phasing Decay & 2-Color Dark-Cycle Poly-G (split)
# ---------------------------------------------------------------------------

def fig2_illumina_phasing_and_2color():
    cycles = np.arange(1, 151)
    sync, lag1, lead1, phred = simulate_phasing_markov(150, p_ph=0.0022, p_pre=0.0012, sigma_opt=0.14)

    # Figure 2a: Phasing signal decay & 3'-end Phred Q drop
    fig0, ax0 = plt.subplots(figsize=(6.8, 4.3), dpi=200)
    l1, = ax0.plot(cycles, sync * 100, "-", color=C_BLUE, lw=2.4, label="In-phase cluster signal (%)")
    l2, = ax0.plot(cycles, (1.0 - sync) * 100, "--", color=C_ORANGE, lw=2.0, label="Phased + pre-phased crosstalk (%)")
    ax0.set_xlabel("Sequencing Cycle t (5' → 3' Read Position)")
    ax0.set_ylabel("Cluster Signal Composition (%)", color=C_BLUE, fontweight="bold")
    ax0.tick_params(axis="y", labelcolor=C_BLUE)
    ax0.set_xlim(1, 150)
    ax0.set_ylim(0, 108)
    ax0.grid(True, alpha=0.25)

    ax0r = ax0.twinx()
    l3, = ax0r.plot(cycles, phred, "-", color=C_RED, lw=2.5, label="Resulting Phred Q(t) (right axis)")
    ax0r.axhline(20, color=C_PURPLE, ls=":", lw=1.4)
    ax0r.text(6, 20.8, "Q20 trim threshold (fastp --cut_right)", ha="left", va="bottom",
              fontsize=8.0, fontweight="bold", color=C_PURPLE)
    ax0r.set_ylabel("Base Call Quality Score (Phred Q)", color=C_RED, fontweight="bold")
    ax0r.tick_params(axis="y", labelcolor=C_RED)
    ax0r.set_ylim(0, 44)

    ax0.set_title("Cycle Phasing/Pre-Phasing Drives 3'-End Quality Decay", pad=8)
    ax0.legend(handles=[l1, l2, l3], loc="upper right", bbox_to_anchor=(0.99, 0.98),
               framealpha=0.96, fontsize=7.9)
    fig0.subplots_adjust(left=0.11, right=0.89, top=0.90, bottom=0.14)
    fig0.savefig(OUT_DIR / "illumina_phasing_decay.png", dpi=200)
    plt.close(fig0)

    # Figure 2b: 2-Color Optical Plane (Red vs Green) explaining NovaSeq Poly-G
    fig1, ax1 = plt.subplots(figsize=(6.4, 4.3), dpi=200)
    rng = np.random.default_rng(42)
    clusters = [
        ("A (Red + Green)", (1.0, 1.0), C_ORANGE, "o"),
        ("C (Red only)",    (1.0, 0.05), C_RED, "s"),
        ("T (Green only)",  (0.05, 1.0), C_GREEN, "^"),
        ("G (DARK — no dye!)", (0.04, 0.04), C_SLATE, "D"),
    ]
    for lbl, (mx, my), col, mk in clusters:
        pts = rng.normal([mx, my], 0.095, size=(75, 2))
        ax1.scatter(pts[:, 0], pts[:, 1], c=col, s=24, alpha=0.68, marker=mk, edgecolors="white", lw=0.4, label=lbl)

    # Dead / past-insert clusters collapsing onto (0, 0)
    dead = rng.normal([0.02, 0.02], 0.045, size=(35, 2))
    ax1.scatter(dead[:, 0], dead[:, 1], facecolors="none", edgecolors=C_PURPLE, s=46, lw=1.3, zorder=5)
    ax1.annotate("Past-insert / dead cluster\nhas zero dye → lands on G!\n→ Spurious 'GGGGGGGG' tail",
                 xy=(0.08, 0.12), xytext=(0.40, 0.48),
                 fontsize=8.2, fontweight="bold", color=C_PURPLE,
                 arrowprops=dict(arrowstyle="->", color=C_PURPLE, lw=1.5),
                 bbox=dict(boxstyle="round,pad=0.26", fc="#F5F3FF", ec="#DDD6FE", alpha=0.96))

    ax1.axvline(0.52, color="#94A3B8", ls="--", lw=1.0)
    ax1.axhline(0.52, color="#94A3B8", ls="--", lw=1.0)
    ax1.set_xlim(-0.28, 1.38)
    ax1.set_ylim(-0.28, 1.42)
    ax1.set_xlabel("Red Laser Intensity (Normalized)")
    ax1.set_ylabel("Green Laser Intensity (Normalized)")
    ax1.set_title("2-Color SBS (NovaSeq/NextSeq): Dark Cycles → Poly-G", pad=8)
    ax1.legend(loc="upper center", ncol=2, framealpha=0.95, fontsize=7.8)
    ax1.grid(True, alpha=0.22)

    fig1.subplots_adjust(left=0.12, right=0.975, top=0.90, bottom=0.14)
    fig1.savefig(OUT_DIR / "illumina_2color_polyg.png", dpi=200)
    plt.close(fig1)


# ---------------------------------------------------------------------------
# Figure 3a & 3b: Nanopore Squiggle & PacBio HiFi Circular Consensus (split)
# ---------------------------------------------------------------------------

def fig3_nanopore_and_pacbio():
    rng = np.random.default_rng(11)

    # Figure 3a: Synthetic ONT ionic current squiggle with a 6-base homopolymer plateau
    fig0, ax0 = plt.subplots(figsize=(6.8, 4.3), dpi=200)
    events = [
        ("A", 112, 14), ("C", 96, 13), ("G", 81, 16), ("T", 104, 15),
        ("A", 115, 13), ("A", 115, 16), ("A", 115, 11), ("A", 115, 18), ("A", 115, 12), ("A", 115, 15),
        ("G", 84, 15), ("C", 98, 14), ("T", 106, 14),
    ]
    t_vals, i_vals = [], []
    t_cur = 0
    homo_start, homo_end = None, None
    for idx, (base, lvl, dur) in enumerate(events):
        if idx == 4:
            homo_start = t_cur
        if idx == 9:
            homo_end = t_cur + dur
        seg_t = np.arange(t_cur, t_cur + dur)
        seg_i = lvl + rng.normal(0, 1.85, size=dur)
        t_vals.append(seg_t)
        i_vals.append(seg_i)
        if idx < 4 or idx > 9:
            ax0.text(t_cur + dur / 2, lvl + 6.5, base, ha="center", va="bottom",
                     fontsize=8.6, fontweight="bold", color=C_BLUE)
        t_cur += dur

    t_all = np.concatenate(t_vals)
    i_all = np.concatenate(i_vals)
    ax0.axvspan(homo_start, homo_end, color="#FEF3C7", alpha=0.65, zorder=0)
    ax0.plot(t_all, i_all, color=C_SLATE, lw=1.45, zorder=3)
    ax0.axhline(115, xmin=homo_start / t_cur, xmax=homo_end / t_cur, color=C_ORANGE, ls="--", lw=1.6, zorder=4)
    ax0.text(0.5 * (homo_start + homo_end), 124.5, "Homopolymer 'AAAAAA' Plateau\n(5 vs. 6 vs. 7 A's? → Indel risk!)",
             ha="center", va="bottom", fontsize=8.2, fontweight="bold", color="#9A3412",
             bbox=dict(boxstyle="round,pad=0.22", fc="#FFF7ED", ec="#FDBA74"))
    ax0.text(0.02, 0.05, "Neural basecaller (Dorado)\ndecodes overlapping 5–9-mer states",
             transform=ax0.transAxes, ha="left", va="bottom", fontsize=8.0, color=C_SLATE,
             bbox=dict(boxstyle="round,pad=0.22", fc="#F8FAFC", ec="#CBD5E1"))

    ax0.set_xlim(0, t_cur)
    ax0.set_ylim(68, 138)
    ax0.set_xlabel("Translocation Time (samples @ 4–5 kHz, POD5 signal)")
    ax0.set_ylabel("Ionic Pore Current (pA)")
    ax0.set_title("Oxford Nanopore: Ionic Squiggle & Homopolymer Indels", pad=8)
    ax0.grid(True, alpha=0.25)

    fig0.subplots_adjust(left=0.11, right=0.975, top=0.90, bottom=0.14)
    fig0.savefig(OUT_DIR / "nanopore_squiggle_homopolymer.png", dpi=200)
    plt.close(fig0)

    # Figure 3b: PacBio SMRTbell HiFi Circular Consensus Phred Gain
    fig1, ax1 = plt.subplots(figsize=(6.4, 4.3), dpi=200)
    passes = np.arange(1, 16)
    for p_raw, col, ls, lbl in [
        (0.12, C_RED,    "--", "Raw CLR pass error 12% (Q9.2)"),
        (0.09, C_BLUE,   "-",  "Raw CLR pass error  9% (Q10.5)"),
        (0.06, C_GREEN,  "-.", "Raw CLR pass error  6% (Q12.2)"),
    ]:
        qs = [-10.0 * np.log10(pacbio_hifi_error(int(n), p_raw)) for n in passes]
        ax1.plot(passes, qs, ls=ls, marker="o", ms=4.5, color=col, lw=2.3, label=lbl)

    ax1.axhline(30, color=C_PURPLE, ls=":", lw=1.5)
    ax1.text(1.25, 31.0, "HiFi Q30 (99.9% accuracy)", ha="left", va="bottom",
             fontsize=8.2, fontweight="bold", color=C_PURPLE)
    ax1.axhline(20, color=C_MUTED, ls=":", lw=1.1)
    ax1.text(14.8, 20.6, "Q20 (99%)", ha="right", va="bottom", fontsize=7.9, color=C_MUTED)

    ax1.set_xlim(1, 15.3)
    ax1.set_ylim(5, 58)
    ax1.set_xticks([1, 3, 5, 7, 9, 11, 13, 15])
    ax1.set_xlabel("Number of Circular SMRTbell Passes Around Insert (ZMW)")
    ax1.set_ylabel("Consensus Read Quality (Phred Q)")
    ax1.set_title("PacBio SMRT HiFi: Multi-Pass Consensus Gain", pad=8)
    ax1.legend(loc="upper left", framealpha=0.95, fontsize=8.0)
    ax1.grid(True, alpha=0.25)

    fig1.subplots_adjust(left=0.11, right=0.975, top=0.90, bottom=0.14)
    fig1.savefig(OUT_DIR / "pacbio_hifi_consensus_gain.png", dpi=200)
    plt.close(fig1)


# ---------------------------------------------------------------------------
# Figure 4a & 4b: Lander-Waterman Coverage & 21-mer Survival (split)
# ---------------------------------------------------------------------------

def fig4_coverage_and_errors():
    # Figure 4a: Lander-Waterman Poisson Depth Distributions
    fig0, ax0 = plt.subplots(figsize=(6.6, 4.3), dpi=200)
    k = np.arange(0, 75)
    for cov, col, lbl in [
        (5,  C_RED,    "C = 5×   (0.67% uncovered — gaps!)"),
        (15, C_ORANGE, "C = 15×  (3×10⁻⁷ uncovered)"),
        (30, C_BLUE,   "C = 30×  (bacterial WGS sweet spot)"),
        (47, C_GREEN,  "C = 47×  (Practice 1 E. coli depth)"),
    ]:
        pmf = poisson.pmf(k, cov)
        ax0.plot(k, pmf, "-", color=col, lw=2.3, label=lbl)
        ax0.fill_between(k, 0, pmf, color=col, alpha=0.10)

    ax0.axvline(2, color=C_PURPLE, ls="--", lw=1.5)
    ax0.annotate("mash -m 2 cutoff\n(kills c=1 errors!)",
                 xy=(2.0, 0.140), xytext=(11.5, 0.150),
                 ha="left", va="center", fontsize=8.0, fontweight="bold", color=C_PURPLE,
                 arrowprops=dict(arrowstyle="->", color=C_PURPLE, lw=1.3),
                 bbox=dict(boxstyle="round,pad=0.22", fc="#F5F3FF", ec="#DDD6FE"))

    ax0.set_xlim(0, 74)
    ax0.set_ylim(0, 0.195)
    ax0.set_xlabel("Sequencing Depth k at a Genomic Position (reads)")
    ax0.set_ylabel(r"Poisson Fraction  $P(k) = e^{-C} C^k / k!$")
    ax0.set_title("Lander–Waterman Coverage (C = NL / G) & -m 2 Separation", pad=8)
    ax0.legend(loc="upper right", framealpha=0.95, fontsize=7.8)
    ax0.grid(True, alpha=0.25)

    fig0.subplots_adjust(left=0.13, right=0.975, top=0.90, bottom=0.14)
    fig0.savefig(OUT_DIR / "lander_waterman_coverage.png", dpi=200)
    plt.close(fig0)

    # Figure 4b: 21-mer Intact Survival vs Per-Base Error Rate Across Platforms
    fig1, ax1 = plt.subplots(figsize=(6.6, 4.3), dpi=200)
    e_pct = np.linspace(0.0, 6.0, 250)
    surv21 = ((1.0 - e_pct / 100.0) ** 21) * 100.0
    surv15 = ((1.0 - e_pct / 100.0) ** 15) * 100.0

    ax1.plot(e_pct, surv21, "-", color=C_BLUE, lw=2.6, label=r"$k = 21$ (Mash default): $(1-e)^{21}$")
    ax1.plot(e_pct, surv15, "--", color=C_TEAL, lw=2.0, label=r"$k = 15$ (divergent/viral): $(1-e)^{15}$")

    # Mark typical platform operating points on k=21 curve
    pts = [
        (0.15, C_GREEN,  "Illumina / HiFi\n(~0.15%, Q28–35)", (1.35, 91.5)),
        (1.0,  C_ORANGE, "Modern ONT R10.4\n(~1.0%, Q20)",     (2.35, 76.5)),
        (5.0,  C_RED,    "Legacy raw long read\n(~5% → 66% lost!)", (3.55, 58.0)),
    ]
    for ev, col, txt, (tx, ty) in pts:
        yv = ((1.0 - ev / 100.0) ** 21) * 100.0
        ax1.scatter([ev], [yv], s=58, c=[col], edgecolors="white", lw=1.4, zorder=6)
        ax1.annotate(txt, xy=(ev, yv), xytext=(tx, ty),
                     fontsize=8.0, fontweight="bold", color=col,
                     arrowprops=dict(arrowstyle="->", color=col, lw=1.2),
                     bbox=dict(boxstyle="round,pad=0.22", fc="white", ec=col, alpha=0.94))

    ax1.set_xlim(-0.1, 6.1)
    ax1.set_ylim(20, 105)
    ax1.set_xlabel("Per-Base Sequencing Error Rate e (%)")
    ax1.set_ylabel("Error-Free k-mer Survival Rate (%)")
    ax1.set_title("Why Base Quality Governs k-mer Survival & Bloom Filtering", pad=8)
    ax1.legend(loc="lower left", framealpha=0.95, fontsize=8.0)
    ax1.grid(True, alpha=0.25)

    fig1.subplots_adjust(left=0.11, right=0.975, top=0.90, bottom=0.14)
    fig1.savefig(OUT_DIR / "kmer_survival_error_rate.png", dpi=200)
    plt.close(fig1)


if __name__ == "__main__":
    print("Generating Lecture 1 Part 2 figures...")
    fig1_library_prep_and_paired_end()
    fig2_illumina_phasing_and_2color()
    fig3_nanopore_and_pacbio()
    fig4_coverage_and_errors()
    print(f"All 8 figures generated cleanly in {OUT_DIR}")
