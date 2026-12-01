#!/usr/bin/env python3
"""
Generate 6 reproducible, publication-grade single-panel 200-DPI figures for
Lecture 2, Part 2: Instrumental Methods (Evolutionary Divergence).

Leaves all 5 existing Part 3 figures and all wiki_* images untouched.
Creates 6 standalone single-panel figures in lecture_02_evolutionary_divergence/images/:
  1. repeat_collapse_vs_readlen.png
  2. n50_and_assembly_metrics.png
  3. hic_contact_map_scaffolding.png
  4. polishing_frameshift_rate.png
  5. lcms_peptide_ladder.png
  6. radiometric_fossil_calibration.png
"""

from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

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

AA_MASS = {
    "G": 57.021464, "A": 71.037114, "S": 87.032028, "P": 97.052764,
    "V": 99.068414, "T": 101.047679, "C": 103.009185, "I": 113.084064,
    "L": 113.084064, "N": 114.042927, "D": 115.026943, "Q": 128.058578,
    "K": 128.094963, "E": 129.042593, "M": 131.040485, "H": 137.058912,
    "F": 147.068414, "R": 156.101111, "Y": 163.063329, "W": 186.079313,
}
PROTON_MASS = 1.007276
H2O_MASS = 18.010565

HALF_LIFE_MYR = {
    "U238_Pb206": 4468.0,  # 4.468 Gyr
    "K40_Ar40":   1248.0,  # 1.248 Gyr
}


def orf_intact_prob(qv, gene_bp=1000, indel_frac=0.6):
    """Exact probability a gene_bp ORF escapes frameshift indels at consensus quality QV."""
    p_err = 10.0 ** (-qv / 10.0)
    p_indel = p_err * indel_frac
    return float((1.0 - p_indel) ** gene_bp)


def peptide_by_ions(seq):
    """Exact singly-charged monoisotopic b-ion and y-ion m/z arrays for peptide seq."""
    n = len(seq)
    b_ions = []
    acc = PROTON_MASS
    for i in range(n - 1):
        acc += AA_MASS[seq[i]]
        b_ions.append(acc)
    y_ions = []
    acc = H2O_MASS + PROTON_MASS
    for i in range(n - 1, 0, -1):
        acc += AA_MASS[seq[i]]
        y_ions.append(acc)
    return b_ions, y_ions


def radiometric_age(dp_ratio, system="U238_Pb206"):
    """Exact radiometric age in MYA from daughter/parent ratio D/P."""
    lam = np.log(2.0) / HALF_LIFE_MYR[system]
    return float(np.log(1.0 + dp_ratio) / lam)


def synthetic_hic_matrix(order=(0, 2, 1, 3), orient=(1, -1, 1, 1), bins_per_ctg=18):
    """Build deterministic chromosome Hi-C contact matrix P(s) ~ (1+s)^-1.05 with misassembly."""
    n_ctg = len(order)
    n_tot = n_ctg * bins_per_ctg
    true_pos = []
    for c_idx, ori in zip(order, orient):
        base = c_idx * bins_per_ctg
        seq = list(range(base, base + bins_per_ctg))
        if ori < 0:
            seq = seq[::-1]
        true_pos.extend(seq)
    true_pos = np.array(true_pos, dtype=float)
    dist = np.abs(true_pos[:, None] - true_pos[None, :])
    mat = 1.0 / ((1.0 + dist) ** 1.05)
    return mat


# ---------------------------------------------------------------------------
# Figure 1: Repeat Barrier vs. Read Length
# ---------------------------------------------------------------------------

def fig1_repeat_collapse():
    fig, ax = plt.subplots(figsize=(6.6, 4.3), dpi=200)

    repeats = [
        ("Microsatellites\n(STRs)", 0.04, 0.12, C_TEAL),
        ("Alu SINE\n(~300 bp)", 0.25, 0.35, C_BLUE),
        ("LINE-1\n(~6 kb)", 4.5, 7.0, C_ORANGE),
        ("rRNA / ERV\n(~8–15 kb)", 8.0, 16.0, C_ORANGE),
        ("Segmental Dups\n(20–300 kb)", 20.0, 300.0, C_RED),
        ("Centromere α-sat\n(0.5–5 Mb)", 500.0, 4500.0, C_PURPLE),
    ]
    y_pos = np.arange(len(repeats))
    for i, (lbl, lo, hi, col) in enumerate(repeats):
        ax.barh(i, hi - lo, left=lo, height=0.52, color=col, alpha=0.80, edgecolor="white", lw=1.0)
        ax.text(hi * 1.15, i, f"{lo:g}–{hi:g} kb" if hi < 1000 else f"{lo/1000:g}–{hi/1000:g} Mb",
                va="center", ha="left", fontsize=7.9, color=C_SLATE, fontweight="bold")

    # Read / scaffolding span vertical markers (staggered cleanly so zero overlap)
    spans = [
        (0.15, C_RED,    "--", "Illumina\n150 bp",   5.55, "center", 0.15),
        (20.0, C_BLUE,   "-.", "PacBio HiFi\n20 kb", 5.55, "right",  16.5),
        (100.0, C_GREEN, "-",  "UL-ONT\n100 kb",     5.55, "left",  120.0),
    ]
    for xv, col, ls, txt, ytxt, ha, xtxt in spans:
        ax.axvline(xv, color=col, ls=ls, lw=1.8, zorder=5)
        ax.text(xtxt, ytxt, txt, ha=ha, va="bottom", fontsize=7.8, fontweight="bold", color=col,
                bbox=dict(boxstyle="round,pad=0.18", fc="white", ec=col, alpha=0.95))

    ax.set_xscale("log")
    ax.set_xlim(0.02, 24000)
    ax.set_ylim(-0.6, 6.45)
    ax.set_yticks(y_pos)
    ax.set_yticklabels([r[0] for r in repeats], fontsize=8.4)
    ax.set_xlabel("Genomic Repeat / Read Span Length (kb, log scale)")
    ax.set_title("The Repeat Barrier: Reads Must Span Repeats", pad=8)
    ax.grid(True, axis="x", which="major", alpha=0.25)

    fig.subplots_adjust(left=0.22, right=0.975, top=0.90, bottom=0.14)
    fig.savefig(OUT_DIR / "repeat_collapse_vs_readlen.png", dpi=200)
    plt.close(fig)


# ---------------------------------------------------------------------------
# Figure 2: Cumulative Contig Length & N50 Staircase
# ---------------------------------------------------------------------------

def fig2_n50_metrics():
    fig, ax = plt.subplots(figsize=(6.6, 4.3), dpi=200)

    # Synthetic 100 Mb chromosome assembled by 3 technologies (sorted descending contig sizes in Mb)
    t2t = np.array([100.0])
    hifi_ul = np.array([42.0, 26.0, 16.0, 9.0, 4.5, 2.5])
    # Short-read draft: ~1800 fragmented contigs summing to 100 Mb (N50 ~ 0.09 Mb)
    rng = np.random.default_rng(7)
    sr_raw = rng.gamma(shape=1.4, scale=0.045, size=1600)
    sr = np.sort(sr_raw * (100.0 / sr_raw.sum()))[::-1]

    def cum_curve(arr):
        cs = np.cumsum(arr)
        n50_idx = int(np.searchsorted(cs, 50.0))
        return np.arange(1, len(arr) + 1), cs, n50_idx + 1, float(arr[n50_idx])

    x1, y1, l1, n1 = cum_curve(t2t)
    x2, y2, l2, n2 = cum_curve(hifi_ul)
    x3, y3, l3, n3 = cum_curve(sr)

    ax.step(np.concatenate([[1], x2]), np.concatenate([[0], y2]), where="post",
            color=C_BLUE, lw=2.5, label=f"HiFi + UL-ONT draft (L50={l2}, N50={n2:.0f} Mb)")
    ax.plot(x3, y3, "-", color=C_RED, lw=2.4, label=f"Short-read draft (L50={l3}, N50={n3*1000:.0f} kb)")
    ax.scatter([1], [100], s=85, color=C_GREEN, zorder=6, edgecolors="white", lw=1.4,
               label="T2T telomere-to-telomere (L50=1, N50=100 Mb)")

    ax.axhline(50, color=C_PURPLE, ls="--", lw=1.4)
    ax.text(1400, 51.8, "50% of genome (defines N50 & L50)", ha="right", va="bottom",
            fontsize=8.0, fontweight="bold", color=C_PURPLE)

    ax.scatter([l2, l3], [50, 50], s=48, c=[C_BLUE, C_RED], zorder=6, edgecolors="white", lw=1.2)
    ax.annotate(f"L50 = {l2} contigs\nN50 = {n2:.0f} Mb", xy=(l2, 50), xytext=(5.5, 30),
                fontsize=8.0, fontweight="bold", color=C_BLUE,
                arrowprops=dict(arrowstyle="->", color=C_BLUE, lw=1.2),
                bbox=dict(boxstyle="round,pad=0.22", fc="white", ec=C_BLUE, alpha=0.95))
    ax.annotate(f"L50 = {l3} contigs\nN50 ≈ {n3*1000:.0f} kb", xy=(l3, 50), xytext=(32, 68),
                fontsize=8.0, fontweight="bold", color=C_RED,
                arrowprops=dict(arrowstyle="->", color=C_RED, lw=1.2),
                bbox=dict(boxstyle="round,pad=0.22", fc="white", ec=C_RED, alpha=0.95))

    ax.set_xscale("log")
    ax.set_xlim(0.85, 2000)
    ax.set_ylim(0, 108)
    ax.set_xlabel("Cumulative Number of Longest Contigs (log scale)")
    ax.set_ylabel("Cumulative Assembled Length (% of 100 Mb Chr)")
    ax.set_title("Assembly Contiguity: Cumulative Length, N50 & L50", pad=8)
    ax.legend(loc="lower right", framealpha=0.96, fontsize=7.6)
    ax.grid(True, alpha=0.25)

    fig.subplots_adjust(left=0.11, right=0.975, top=0.90, bottom=0.14)
    fig.savefig(OUT_DIR / "n50_and_assembly_metrics.png", dpi=200)
    plt.close(fig)


# ---------------------------------------------------------------------------
# Figure 3: Hi-C Contact Heatmap Showing Misassembly Signatures
# ---------------------------------------------------------------------------

def fig3_hic_contact_map():
    # Order (0, 2, 1, 3) with contig 2 inverted -> classic off-diagonal block + butterfly!
    mat = synthetic_hic_matrix(order=(0, 2, 1, 3), orient=(1, -1, 1, 1), bins_per_ctg=18)
    log_mat = np.log10(mat + 1e-3)

    fig, ax = plt.subplots(figsize=(6.6, 4.3), dpi=200)
    im = ax.imshow(log_mat, cmap="YlOrRd", vmin=-1.9, vmax=0.0, aspect="equal", origin="upper")

    b = 18
    for cut in [b, 2 * b, 3 * b]:
        ax.axhline(cut - 0.5, color="#1E293B", ls="--", lw=0.9, alpha=0.75)
        ax.axvline(cut - 0.5, color="#1E293B", ls="--", lw=0.9, alpha=0.75)

    ticks = [b * 0.5, b * 1.5, b * 2.5, b * 3.5]
    lbls = ["Ctg 1 (+)", "Ctg 3 (−)", "Ctg 2 (+)", "Ctg 4 (+)"]
    ax.set_xticks(ticks)
    ax.set_xticklabels(lbls, fontsize=8.4, fontweight="bold")
    ax.set_yticks(ticks)
    ax.set_yticklabels(lbls, fontsize=8.4, fontweight="bold")

    # Annotate off-diagonal translocation join (Ctg 1 right end <-> Ctg 2 left end)
    ax.annotate("Swapped order:\nCtg 1 links to Ctg 2!", xy=(2 * b + 1, b - 2), xytext=(2.05 * b, 0.35 * b),
                fontsize=7.9, fontweight="bold", color=C_BLUE,
                arrowprops=dict(arrowstyle="->", color=C_BLUE, lw=1.4),
                bbox=dict(boxstyle="round,pad=0.22", fc="white", ec=C_BLUE, alpha=0.95))

    # Annotate inversion butterfly (Ctg 3 inverted relative to Ctg 4)
    ax.annotate("Inversion 'butterfly':\nflipped Ctg 3 (−)", xy=(3 * b + 1, b + 1), xytext=(2.15 * b, 1.55 * b),
                fontsize=7.9, fontweight="bold", color=C_PURPLE,
                arrowprops=dict(arrowstyle="->", color=C_PURPLE, lw=1.4),
                bbox=dict(boxstyle="round,pad=0.22", fc="white", ec=C_PURPLE, alpha=0.95))

    cbar = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    cbar.set_label(r"$\log_{10}$ Contact Frequency $P(s) \propto s^{-1}$", fontsize=8.5)
    ax.set_title("Hi-C Contact Map Exposes Mis-Ordered & Inverted Contigs", pad=8)

    fig.subplots_adjust(left=0.14, right=0.88, top=0.90, bottom=0.12)
    fig.savefig(OUT_DIR / "hic_contact_map_scaffolding.png", dpi=200)
    plt.close(fig)


# ---------------------------------------------------------------------------
# Figure 4: Consensus Polishing QV vs. Gene Frameshift Survival
# ---------------------------------------------------------------------------

def fig4_polishing_frameshifts():
    fig, ax = plt.subplots(figsize=(6.6, 4.3), dpi=200)
    qvs = np.linspace(18, 60, 240)
    intact_1k = np.array([orf_intact_prob(q, 1000, 0.6) * 100.0 for q in qvs])
    intact_3k = np.array([orf_intact_prob(q, 3000, 0.6) * 100.0 for q in qvs])

    ax.plot(qvs, intact_1k, "-", color=C_BLUE, lw=2.6, label="1,000 bp coding gene (typical CDS)")
    ax.plot(qvs, intact_3k, "--", color=C_ORANGE, lw=2.2, label="3,000 bp coding gene (long protein)")

    pts = [
        (22.0, C_RED,    "Unpolished ONT\n(~QV22 → 98% broken!)", (23.5, 22)),
        (33.0, C_ORANGE, "1-pass HiFi draft\n(~QV33 → 26% broken)", (20.5, 68)),
        (50.0, C_GREEN,  "Polished Ref / T2T\n(QV50 → 99.4% intact!)", (44.0, 74)),
    ]
    for qv, col, txt, (tx, ty) in pts:
        yv = orf_intact_prob(qv, 1000, 0.6) * 100.0
        ax.scatter([qv], [yv], s=60, c=[col], edgecolors="white", lw=1.4, zorder=6)
        ax.annotate(txt, xy=(qv, yv), xytext=(tx, ty),
                    fontsize=7.9, fontweight="bold", color=col,
                    arrowprops=dict(arrowstyle="->", color=col, lw=1.3),
                    bbox=dict(boxstyle="round,pad=0.22", fc="white", ec=col, alpha=0.95))

    ax.set_xlim(18, 60)
    ax.set_ylim(-3, 107)
    ax.set_xlabel("Assembly Consensus Quality Score (Phred QV)")
    ax.set_ylabel("Frameshift-Free Coding Genes (%)")
    ax.set_title("Why Hybrid Polishing Is Mandatory Before Translating Proteins", pad=8)
    ax.legend(loc="lower right", framealpha=0.96, fontsize=8.0)
    ax.grid(True, alpha=0.25)

    fig.subplots_adjust(left=0.11, right=0.975, top=0.90, bottom=0.14)
    fig.savefig(OUT_DIR / "polishing_frameshift_rate.png", dpi=200)
    plt.close(fig)


# ---------------------------------------------------------------------------
# Figure 5: Orbitrap MS/MS b/y-Ion Peptide Ladder (Human HBA1 P69905)
# ---------------------------------------------------------------------------

def fig5_lcms_peptide_ladder():
    # Real human HBA1 (P69905) tryptic peptide residues 18-32: VGAHAGEYGAEALER
    # Use crisp 8-mer fragment VGAHAGEY (or full short tryptic peptide MFLSFPTTK from HBA1!)
    seq = "MFLSFPTTK"  # Real human HBA1 (P69905) residues 33-41 tryptic peptide!
    b_ions, y_ions = peptide_by_ions(seq)

    fig, ax = plt.subplots(figsize=(6.6, 4.3), dpi=200)
    rng = np.random.default_rng(19)

    # Background noise peaks
    nz_mz = rng.uniform(120, 1060, size=45)
    nz_in = rng.uniform(3, 16, size=45)
    ax.vlines(nz_mz, 0, nz_in, color="#CBD5E1", lw=1.0, zorder=1)

    b_heights = [46, 62, 58, 72, 68, 54, 48, 42]
    y_heights = [55, 76, 88, 96, 82, 91, 78, 64]

    ax.vlines(b_ions, 0, b_heights, color=C_BLUE, lw=2.0, zorder=3, label="b-ions (N-term)")
    ax.vlines(y_ions, 0, y_heights, color=C_RED, lw=2.3, zorder=4, label="y-ions (C-term)")

    # Label prominent y-ions & consecutive amino-acid mass steps along top!
    y_lbl_seq = list(seq[::-1])  # y1=K, y2=KT, y3=KTT, ...
    for k in range(len(y_ions)):
        ax.text(y_ions[k], y_heights[k] + 2.2, f"y{k+1}", ha="center", va="bottom",
                fontsize=7.6, fontweight="bold", color=C_RED)

    # Draw 4 clean delta-m/z step brackets between y3->y4 (P), y4->y5 (F), y5->y6 (S), y6->y7 (L)
    steps = [
        (2, 3, "P\n97.05 Da"),
        (3, 4, "F\n147.07 Da"),
        (4, 5, "S\n87.03 Da"),
        (5, 6, "L\n113.08 Da"),
    ]
    for i0, i1, txt in steps:
        x0, x1 = y_ions[i0], y_ions[i1]
        ym = 106.0
        ax.annotate("", xy=(x1, ym), xytext=(x0, ym),
                    arrowprops=dict(arrowstyle="<->", color=C_PURPLE, lw=1.3))
        ax.text(0.5 * (x0 + x1), ym + 2.2, txt, ha="center", va="bottom",
                fontsize=7.4, fontweight="bold", color=C_PURPLE)

    ax.text(0.015, 0.96, "HBA1 (P69905) · M-F-L-S-F-P-T-T-K",
            transform=ax.transAxes, ha="left", va="top", fontsize=7.8, fontweight="bold", color=C_SLATE,
            bbox=dict(boxstyle="round,pad=0.22", fc="#F8FAFC", ec="#CBD5E1"))

    ax.set_xlim(110, 1040)
    ax.set_ylim(0, 146)
    ax.set_xlabel("Mass-to-Charge Ratio m/z (Th, monoisotopic [M+H]⁺)")
    ax.set_ylabel("Relative Ion Intensity (%)")
    ax.set_title("Orbitrap MS/MS Spectrum: Reading Sequence from Δ(m/z) Steps", pad=8)
    ax.legend(loc="upper right", ncol=2, framealpha=0.96, fontsize=7.6)
    ax.grid(True, axis="y", alpha=0.25)

    fig.subplots_adjust(left=0.11, right=0.975, top=0.90, bottom=0.14)
    fig.savefig(OUT_DIR / "lcms_peptide_ladder.png", dpi=200)
    plt.close(fig)


# ---------------------------------------------------------------------------
# Figure 6: Radiometric Dating Curve & Fossil Minimum-Age Bracket
# ---------------------------------------------------------------------------

def fig6_radiometric_fossil():
    fig, ax = plt.subplots(figsize=(6.6, 4.3), dpi=200)

    t_mya = np.linspace(0, 650, 300)
    lam_u = np.log(2.0) / HALF_LIFE_MYR["U238_Pb206"]
    lam_k = np.log(2.0) / HALF_LIFE_MYR["K40_Ar40"]
    dp_u = np.exp(lam_u * t_mya) - 1.0
    dp_k = np.exp(lam_k * t_mya) - 1.0

    ax.plot(t_mya, dp_u * 100.0, "-", color=C_BLUE, lw=2.5, label=r"$^{238}\mathrm{U}\rightarrow^{206}\mathrm{Pb}$ zircon ($t_{1/2}=4.47$ Gyr)")
    ax.plot(t_mya, dp_k * 100.0, "--", color=C_ORANGE, lw=2.2, label=r"$^{40}\mathrm{K}\rightarrow^{40}\mathrm{Ar}$ volcanic ash ($t_{1/2}=1.25$ Gyr)")

    # Mark vertebrate calibration points from Practice 2 Homework!
    calibs = [
        (87,  "Mouse\n(87 MYA)",     (55, 22),  C_TEAL),
        (319, "Chicken\n(319 MYA)",  (210, 29), C_BLUE),
        (375, "Tiktaalik\n(375 MYA)",(265, 14), C_PURPLE),
        (563, "Lamprey\n(563 MYA)",  (485, 21), C_RED),
    ]
    for tm, lbl, (tx, ty), col in calibs:
        yv = (np.exp(lam_u * tm) - 1.0) * 100.0
        ax.scatter([tm], [yv], s=58, c=[col], edgecolors="white", lw=1.4, zorder=6)
        ax.annotate(lbl, xy=(tm, yv), xytext=(tx, ty),
                    fontsize=7.8, fontweight="bold", color=col,
                    arrowprops=dict(arrowstyle="->", color=col, lw=1.2),
                    bbox=dict(boxstyle="round,pad=0.20", fc="white", ec=col, alpha=0.95))

    # Shaded soft older tail illustrating hard minimum fossil bound at Tiktaalik 375 MYA
    ax.axvspan(375, 435, color="#EDE9FE", alpha=0.55, zorder=0)
    ax.axvline(375, color=C_PURPLE, ls=":", lw=1.4)
    ax.text(405, 13.5, "Hard min →\nsoft older tail", ha="center", va="center",
            fontsize=7.4, fontweight="bold", color=C_PURPLE)

    ax.set_xlim(0, 640)
    ax.set_ylim(0, 46)
    ax.set_xlabel("Geological Age t (Millions of Years Ago, MYA)")
    ax.set_ylabel("Daughter / Parent Isotope Ratio D/P (%)")
    ax.set_title("Radiometric Isotope Clocks Bracket Practice 2 Fossil Ages", pad=8)
    ax.legend(loc="upper left", framealpha=0.96, fontsize=7.9)
    ax.grid(True, alpha=0.25)

    fig.subplots_adjust(left=0.11, right=0.975, top=0.90, bottom=0.14)
    fig.savefig(OUT_DIR / "radiometric_fossil_calibration.png", dpi=200)
    plt.close(fig)


if __name__ == "__main__":
    print("Generating Lecture 2 Part 2 figures...")
    fig1_repeat_collapse()
    fig2_n50_metrics()
    fig3_hic_contact_map()
    fig4_polishing_frameshifts()
    fig5_lcms_peptide_ladder()
    fig6_radiometric_fossil()
    print(f"All 6 figures generated cleanly in {OUT_DIR}")
