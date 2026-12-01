"""
Generate 6 standalone single-panel 200-DPI Matplotlib figures for Lecture 4, Part 2
(Instrumental Methods: Bulk RNA-Seq — Poly-A Selection, RIN, Fragmentation,
Hexamer Bias, Natural Duplicates, and Biological Replicates vs. Sequencing Depth).

All mathematical curves share exact closed-form models with the two Part 2
interactive browser labs (rna_prep_bias_lab.html and rnaseq_design_budget_lab.html).
"""

import os
import math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import norm

OUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "images")
os.makedirs(OUT_DIR, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.5,
    "axes.titlesize": 11.0,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.8,
    "axes.edgecolor": "#334155",
    "axes.linewidth": 0.9,
    "xtick.color": "#1e293b",
    "ytick.color": "#1e293b",
    "text.color": "#0f172a",
    "figure.facecolor": "white",
    "axes.facecolor": "white",
})


# =============================================================================
# Shared exact physics/statistics helpers (cross-checked against JS labs)
# =============================================================================
def rin_decay_lambda(rin: float, protocol: str = "polya") -> float:
    """Strand-break cleavage rate lambda(RIN) along a normalized transcript [0, 1]."""
    lam = 0.08 * ((10.0 - float(rin)) ** 1.85)
    if protocol == "ribo":
        return 0.06 * lam
    return lam


def gene_body_coverage(x: np.ndarray, rin: float, protocol: str = "polya") -> np.ndarray:
    """
    Mean-normalized 5' -> 3' gene-body coverage C(x) for x in [0, 1].
    Under Poly-A capture, a fragment at x stays tethered to the 3' poly-A tail
    with probability exp(-lambda * (1 - x)). Exact integral mean on [0, 1] is
    (1 - exp(-lambda)) / lambda.
    """
    lam = rin_decay_lambda(rin, protocol)
    if lam < 1e-6:
        return np.ones_like(x, dtype=float)
    raw = np.exp(-lam * (1.0 - x))
    mean_val = (1.0 - math.exp(-lam)) / lam
    return raw / mean_val


def effective_length(length_bp: float, frag_mean: float) -> float:
    """kallisto-style geometric effective transcript length."""
    return max(0.0, float(length_bp) - float(frag_mean) + 1.0)


def unique_coord_occupancy(k_reads: float, m_slots: float) -> float:
    """
    Exact expected unique start coordinates when K independent fragments land
    uniformly across M valid slots: M * (1 - (1 - 1/M)^K), computed accurately
    via expm1 for large M.
    """
    if m_slots <= 0 or k_reads <= 0:
        return 0.0
    return float(m_slots * (-math.expm1(k_reads * math.log1p(-1.0 / m_slots))))


def wald_de_power(n_rep: float, depth_m: float, mu_at_20m: float,
                  alpha_disp: float, fold_change: float,
                  p_cut: float = 0.001) -> float:
    """
    Exact asymptotic two-sided Negative Binomial Wald test power for balanced
    2-group design (n_rep per group) at depth_m million reads per sample.
    """
    mu = mu_at_20m * (depth_m / 20.0)
    se_beta = math.sqrt((2.0 / n_rep) * (1.0 / mu + alpha_disp))
    beta = abs(math.log(fold_change))
    delta = beta / se_beta
    z_crit = norm.ppf(1.0 - p_cut / 2.0)
    return float((1.0 - norm.cdf(z_crit - delta)) + norm.cdf(-z_crit - delta))


# =============================================================================
# Figure 1: Cellular RNA Mass Budget vs. Enriched Sequencing Read Yield
# =============================================================================
def make_rna_composition_enrichment():
    fig, ax = plt.subplots(figsize=(6.8, 4.4), dpi=200)

    categories = [
        "Total Cellular RNA\n(Unenriched)",
        "Poly-A Selected\n(Oligo-dT Beads)",
        "rRNA-Depleted\n(Total RNA-Seq)",
    ]
    y_pos = np.arange(len(categories))[::-1]

    # Percentages summing to 100%
    rrna   = np.array([82.0,  2.0,  5.0])
    trna   = np.array([13.0,  0.0,  2.0])
    intron = np.array([ 1.5,  5.0, 38.0])
    mrna   = np.array([ 3.5, 93.0, 55.0])

    h = 0.52
    c_mrna   = "#2563EB"
    c_intron = "#0891B2"
    c_trna   = "#F59E0B"
    c_rrna   = "#DC2626"

    b1 = ax.barh(y_pos, mrna, height=h, color=c_mrna, label="Mature Exonic mRNA")
    b2 = ax.barh(y_pos, intron, left=mrna, height=h, color=c_intron, label="Pre-mRNA Introns & lncRNA")
    b3 = ax.barh(y_pos, trna, left=mrna + intron, height=h, color=c_trna, label="tRNA / Small RNA")
    b4 = ax.barh(y_pos, rrna, left=mrna + intron + trna, height=h, color=c_rrna, label="Ribosomal RNA (rRNA)")

    # Crisp internal percentage labels (only where segment wide enough)
    for idx in range(len(categories)):
        y = y_pos[idx]
        segs = [
            (0.0, mrna[idx], f"{mrna[idx]:.1f}%" if idx == 0 else f"{mrna[idx]:.0f}%"),
            (mrna[idx], intron[idx], f"{intron[idx]:.0f}%"),
            (mrna[idx] + intron[idx], trna[idx], f"{trna[idx]:.0f}%"),
            (mrna[idx] + intron[idx] + trna[idx], rrna[idx], f"{rrna[idx]:.0f}%"),
        ]
        for left, width, txt in segs:
            if width >= 11.0:
                ax.text(left + width / 2.0, y, txt, ha="center", va="center",
                        color="white", fontweight="bold", fontsize=9.2)

    # Callout for Total RNA mRNA sliver (3.5%)
    ax.annotate("Only ~3.5% mRNA!\n(>95% reads wasted)",
                xy=(2.2, y_pos[0] + h / 2.0), xytext=(15.0, y_pos[0] + 0.44),
                fontsize=8.3, fontweight="bold", color="#1E40AF",
                arrowprops=dict(arrowstyle="->", color="#1E40AF", lw=1.2),
                bbox=dict(boxstyle="round,pad=0.25", fc="#EFF6FF", ec="#93C5FD", lw=0.9))

    # Callout for Ribo-depletion intronic share
    ax.annotate("Retains FFPE, lncRNA\n& nascent introns",
                xy=(74.0, y_pos[2] - h / 2.0), xytext=(56.0, y_pos[2] - 0.80),
                fontsize=8.2, fontweight="bold", color="#0E7490",
                arrowprops=dict(arrowstyle="->", color="#0E7490", lw=1.2),
                bbox=dict(boxstyle="round,pad=0.25", fc="#ECFEFF", ec="#67E8F9", lw=0.9))

    ax.set_yticks(y_pos)
    ax.set_yticklabels(categories, fontsize=9.2, fontweight="bold")
    ax.set_xlim(0, 100)
    ax.set_ylim(-1.12, 2.92)
    ax.set_xlabel("Share of RNA Mass / Sequenced Reads (%)")
    ax.set_title("Total Cellular RNA vs. Enriched Bulk RNA-Seq Libraries", pad=10)
    ax.grid(axis="x", linestyle="--", alpha=0.35)
    ax.set_axisbelow(True)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.15), ncol=2,
              frameon=True, facecolor="#F8FAFC", edgecolor="#CBD5E1", fontsize=8.4)

    plt.tight_layout()
    out = os.path.join(OUT_DIR, "rna_composition_enrichment.png")
    plt.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(fig)
    print("Saved:", out)


# =============================================================================
# Figure 2: RIN RNA Degradation & 3' Coverage Bias (Poly-A vs. Ribo-Depletion)
# =============================================================================
def make_rin_degradation_3prime_bias():
    fig, ax = plt.subplots(figsize=(6.8, 4.4), dpi=200)

    x = np.linspace(0.0, 1.0, 300)
    xp = x * 100.0

    c_intact = gene_body_coverage(x, 9.5, "polya")
    c_mod    = gene_body_coverage(x, 6.0, "polya")
    c_ffpe   = gene_body_coverage(x, 3.0, "polya")
    c_ribo   = gene_body_coverage(x, 3.0, "ribo")

    ax.plot(xp, c_intact, color="#16A34A", lw=2.3, label="Poly-A, Intact RNA (RIN 9.5)")
    ax.plot(xp, c_mod,    color="#D97706", lw=2.3, label="Poly-A, Partially Degraded (RIN 6.0)")
    ax.plot(xp, c_ffpe,   color="#DC2626", lw=2.5, label="Poly-A, Degraded / FFPE (RIN 3.0)")
    ax.plot(xp, c_ribo,   color="#2563EB", lw=2.2, ls="--", label="rRNA-Depleted Rescue (RIN 3.0)")

    ax.fill_between(xp, 0, c_ffpe, where=(xp >= 75), color="#DC2626", alpha=0.10)
    ax.axhline(1.0, color="#64748B", lw=1.0, ls=":", alpha=0.7)

    ax.annotate("FFPE + Poly-A:\n19x 3'/5' skew!\n(5' exons drop out)",
                xy=(93.0, c_ffpe[int(0.93 * 299)]), xytext=(48.0, 2.52),
                fontsize=8.3, fontweight="bold", color="#991B1B",
                arrowprops=dict(arrowstyle="->", color="#DC2626", lw=1.3),
                bbox=dict(boxstyle="round,pad=0.28", fc="#FEF2F2", ec="#FCA5A5", lw=0.9))

    ax.annotate("Ribo-depletion stays\nflat across gene body",
                xy=(24.0, c_ribo[int(0.24 * 299)]), xytext=(8.0, 1.56),
                fontsize=8.2, fontweight="bold", color="#1E40AF",
                arrowprops=dict(arrowstyle="->", color="#2563EB", lw=1.2),
                bbox=dict(boxstyle="round,pad=0.25", fc="#EFF6FF", ec="#93C5FD", lw=0.9))

    ax.set_xlim(0, 100)
    ax.set_ylim(0, 3.45)
    ax.set_xlabel("Transcript Body Position (0% = 5' Cap   →   100% = 3' Poly-A Tail)")
    ax.set_ylabel("Relative Coverage (Mean = 1.0)")
    ax.set_title("RNA Integrity (RIN) & 3' Coverage Bias Under Poly-A Capture", pad=10)
    ax.grid(True, linestyle="--", alpha=0.35)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    ax.legend(loc="upper left", frameon=True, facecolor="#F8FAFC", edgecolor="#CBD5E1", fontsize=8.0)

    plt.tight_layout()
    out = os.path.join(OUT_DIR, "rin_degradation_3prime_bias.png")
    plt.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(fig)
    print("Saved:", out)


# =============================================================================
# Figure 3: Controlled Fragmentation & kallisto Effective Length
# =============================================================================
def make_fragmentation_effective_length():
    fig, ax = plt.subplots(figsize=(6.8, 4.4), dpi=200)

    L = np.linspace(100, 3200, 500)
    for lf, col, ls, lbl in [
        (150, "#16A34A", "--", "Short fragments (L_frag = 150 bp)"),
        (200, "#2563EB", "-",  "Standard Illumina (L_frag = 200 bp, kallisto -l 200)"),
        (350, "#7C3AED", "-.", "Long inserts (L_frag = 350 bp)"),
    ]:
        ratio = np.array([effective_length(x, lf) / x * 100.0 for x in L])
        ax.plot(L, ratio, color=col, lw=2.3, ls=ls, label=lbl)

    # Shaded SPRI bead cutoff zone
    ax.axvspan(100, 200, color="#EF4444", alpha=0.14)
    ax.axvline(200, color="#DC2626", lw=1.2, ls=":")
    ax.text(225, 11.0, "SPRI cutoff (~200 bp):\nmiRNAs & short RNAs lost",
            fontsize=8.0, color="#991B1B", fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.22", fc="#FEF2F2", ec="#FCA5A5", lw=0.8))

    # Real GSE135568 yeast transcript markers on the 200 bp curve
    yeast_genes = [
        ("HSP12\n(~450 bp)", 450, (760, 42)),
        ("SSA1\n(1,929 bp)", 1929, (1520, 48)),
        ("HSP104\n(2,727 bp)", 2727, (2380, 52)),
    ]
    for name, lbp, xy_txt in yeast_genes:
        y_val = effective_length(lbp, 200) / lbp * 100.0
        ax.scatter([lbp], [y_val], color="#1D4ED8", s=46, zorder=6, edgecolor="white", lw=1.0)
        ax.annotate(f"{name}\n({y_val:.0f}%)",
                    xy=(lbp, y_val), xytext=xy_txt,
                    fontsize=7.9, fontweight="bold", color="#1E3A8A",
                    arrowprops=dict(arrowstyle="->", color="#2563EB", lw=1.1),
                    bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="#BFDBFE", lw=0.8))

    ax.set_xlim(100, 3200)
    ax.set_ylim(0, 108)
    ax.set_xlabel("Mature Transcript Length $\\ell_t$ (bp)")
    ax.set_ylabel("Effective Length Ratio $\\tilde{\\ell}_t / \\ell_t$ (%)")
    ax.set_title("Fragmentation Geometry & kallisto Effective Length ($\\tilde{\\ell}_t = \\ell_t - \\bar{L}_{\\mathrm{frag}} + 1$)", pad=10)
    ax.grid(True, linestyle="--", alpha=0.35)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    ax.legend(loc="lower right", frameon=True, facecolor="#F8FAFC", edgecolor="#CBD5E1", fontsize=8.0)

    plt.tight_layout()
    out = os.path.join(OUT_DIR, "fragmentation_effective_length.png")
    plt.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(fig)
    print("Saved:", out)


# =============================================================================
# Figure 4: Random Hexamer (N6) 5' Priming Bias Wave (FastQC Signature)
# =============================================================================
def make_hexamer_priming_bias():
    fig, ax = plt.subplots(figsize=(6.8, 4.4), dpi=200)

    pos = np.arange(1, 31)
    # Realistic Hansen et al. (2010) random-hexamer bias profile on yeast (~38% GC)
    # Equilibrium: A=31%, T=31%, G=19%, C=19%
    dG = np.array([+12.5, -4.0, +4.5, -2.5, +3.5, +5.0, +2.0, -1.8, +1.5, -0.9, +0.6, -0.3] + [0.0] * 18)
    dC = np.array([ +6.0, +4.5, -5.5, +4.0, -2.0, +2.5, -2.2, +1.5, -0.8, +0.7, -0.4, +0.2] + [0.0] * 18)
    dA = np.array([-10.5, +2.5, +3.5, -4.0, +2.0, -5.5, +1.2, +1.0, -0.9, +0.4, -0.2, +0.1] + [0.0] * 18)
    dT = -(dG + dC + dA)  # exact sum-to-100% conservation!

    rng = np.random.default_rng(42)
    jit = rng.normal(0, 0.25, size=(3, 30))
    jit[:, :12] *= 0.25
    A = 31.0 + dA + jit[0]
    T = 31.0 + dT + jit[1]
    G = 19.0 + dG + jit[2]
    C = 100.0 - (A + T + G)

    ax.axvspan(1, 12.5, color="#F59E0B", alpha=0.13)
    ax.axvline(12.5, color="#B45309", lw=1.2, ls="--")

    ax.plot(pos, A, color="#16A34A", lw=2.1, marker="o", ms=3.5, label="A (eq. 31%)")
    ax.plot(pos, T, color="#DC2626", lw=2.1, marker="s", ms=3.5, label="T (eq. 31%)")
    ax.plot(pos, G, color="#0F172A", lw=2.1, marker="^", ms=3.6, label="G (eq. 19%)")
    ax.plot(pos, C, color="#2563EB", lw=2.1, marker="D", ms=3.2, label="C (eq. 19%)")

    ax.text(6.6, 42.0, "Random Hexamer (N₆)\nPriming Footprint (Pos 1–12)\nFastQC flags RED — NORMAL!",
            ha="center", va="top", fontsize=8.0, fontweight="bold", color="#92400E",
            bbox=dict(boxstyle="round,pad=0.25", fc="#FFFBEB", ec="#FCD34D", lw=0.9))

    ax.text(21.5, 42.0, "Equilibrium Transcriptome\n(S. cerevisiae ~38% GC)",
            ha="center", va="top", fontsize=8.1, fontweight="bold", color="#334155",
            bbox=dict(boxstyle="round,pad=0.25", fc="#F8FAFC", ec="#CBD5E1", lw=0.9))

    ax.set_xlim(0.7, 30.3)
    ax.set_ylim(8, 45.5)
    ax.set_xticks([1, 5, 10, 12, 15, 20, 25, 30])
    ax.set_xlabel("Read Position from 5' End (bp)")
    ax.set_ylabel("Per-Base Nucleotide Fraction (%)")
    ax.set_title("Reverse Transcription Random-Hexamer Priming Bias Across Read 5' Ends", pad=10)
    ax.grid(True, linestyle="--", alpha=0.35)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    ax.legend(loc="lower right", ncol=2, frameon=True, facecolor="#F8FAFC", edgecolor="#CBD5E1", fontsize=8.2)

    plt.tight_layout()
    out = os.path.join(OUT_DIR, "hexamer_priming_bias.png")
    plt.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(fig)
    print("Saved:", out)


# =============================================================================
# Figure 5: Bulk RNA-Seq Natural Duplicates & Coordinate Deduplication Paradox
# =============================================================================
def make_natural_duplicates_saturation():
    fig, ax = plt.subplots(figsize=(6.8, 4.4), dpi=200)

    K = np.logspace(1, 5.6, 300)  # 10 to ~400,000 reads
    m_se = effective_length(1929, 200)          # 1,730 unique 5' start coordinates (SSA1)
    m_pe = m_se * 40.0                          # 69,200 paired-end (start, insert-len) slots

    u_se = np.array([unique_coord_occupancy(k, m_se) for k in K])
    u_pe = np.array([unique_coord_occupancy(k, m_pe) for k in K])

    ax.loglog(K, K, color="#16A34A", lw=2.2, ls="--", label="True Expression / UMI-Aware Count (y = K)")
    ax.loglog(K, u_pe, color="#D97706", lw=2.3, label="Paired-End Coord. Dedup (M ≈ 69,200 slots)")
    ax.loglog(K, u_se, color="#DC2626", lw=2.5, label="Single-End Coord. Dedup (M = 1,730 starts)")

    # Shade catastrophic compression gap at high expression
    ax.fill_between(K, u_se, K, where=(K >= 5000), color="#DC2626", alpha=0.08)

    # Mark real yeast heat-shock genes
    for gname, k_val, y_txt in [
        ("YDR130C\n(320)", 320, 28),
        ("HSP104\n(100k)", 100_000, 120),
        ("SSA1\n(310k)", 310_000, 3200),
    ]:
        ax.axvline(k_val, color="#64748B", lw=0.9, ls=":", alpha=0.75)

    ax.text(320, 16, "YDR130C\n(320)", ha="center", va="bottom", fontsize=7.8,
            color="#334155", fontweight="bold")
    ax.text(85_000, 16, "HSP104\n(100k)", ha="right", va="bottom", fontsize=7.8,
            color="#334155", fontweight="bold")
    ax.text(280_000, 16, "SSA1\n(310k)", ha="right", va="bottom", fontsize=7.8,
            color="#991B1B", fontweight="bold")

    # SSA1 compression annotation (placed cleanly in open lower-middle space)
    u_se_ssa1 = unique_coord_occupancy(310_000, m_se)
    u_pe_ssa1 = unique_coord_occupancy(310_000, m_pe)
    ax.scatter([310_000, 310_000], [u_se_ssa1, u_pe_ssa1],
               color=["#DC2626", "#D97706"], s=44, zorder=6, edgecolor="white", lw=0.9)
    ax.annotate(f"SSA1 (310k reads):\nSE dedup keeps {u_se_ssa1:,.0f} (179x loss!)\nPE dedup keeps {u_pe_ssa1:,.0f} (4.5x loss!)",
                xy=(310_000, u_se_ssa1), xytext=(1500, 180),
                fontsize=7.9, fontweight="bold", color="#991B1B",
                arrowprops=dict(arrowstyle="->", color="#DC2626", lw=1.3),
                bbox=dict(boxstyle="round,pad=0.25", fc="#FEF2F2", ec="#FCA5A5", lw=0.9))

    ax.set_xlim(10, 480_000)
    ax.set_ylim(10, 600_000)
    ax.set_xlabel("True Biological Transcript Count K (Reads on 1,929 bp Gene)")
    ax.set_ylabel("Surviving Count After Coordinate Deduplication")
    ax.set_title("The Bulk RNA-Seq Deduplication Paradox: Natural Start-Site Collisions", pad=10)
    ax.grid(True, which="major", linestyle="--", alpha=0.35)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    ax.legend(loc="upper left", frameon=True, facecolor="#F8FAFC", edgecolor="#CBD5E1", fontsize=7.9)

    plt.tight_layout()
    out = os.path.join(OUT_DIR, "natural_duplicates_saturation.png")
    plt.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(fig)
    print("Saved:", out)


# =============================================================================
# Figure 6: Biological Replicates vs. Sequencing Depth (Fixed-Budget Power)
# =============================================================================
def make_replicates_vs_depth_power():
    fig, ax = plt.subplots(figsize=(6.8, 4.4), dpi=200)

    # Moderate yeast gene: mu=80 at 20M reads, biological dispersion alpha=0.014, 1.5x FC
    mu_20m = 80.0
    alpha_disp = 0.014
    fc = 1.5

    # Strategy A: Scale biological replicates n = 2..10 at 20 M reads/sample (total = 2*n*20)
    n_a = np.arange(2, 11)
    tot_a = 2 * n_a * 20.0
    pow_a = np.array([wald_de_power(n, 20.0, mu_20m, alpha_disp, fc) * 100.0 for n in n_a])

    # Strategy B: Scale biological replicates n = 3..20 at 10 M reads/sample (total = 2*n*10)
    n_b = np.arange(3, 21)
    tot_b = 2 * n_b * 10.0
    pow_b = np.array([wald_de_power(n, 10.0, mu_20m, alpha_disp, fc) * 100.0 for n in n_b])

    # Strategy C: Keep n = 3 fixed, scale sequencing depth D = 10..66.7 M (total = 6*D)
    d_c = np.linspace(10.0, 66.7, 60)
    tot_c = 6.0 * d_c
    pow_c = np.array([wald_de_power(3.0, d, mu_20m, alpha_disp, fc) * 100.0 for d in d_c])

    # Asymptotic infinite-depth ceiling at n = 3 (1/mu -> 0, only alpha remains)
    se_inf = math.sqrt((2.0 / 3.0) * alpha_disp)
    delta_inf = abs(math.log(fc)) / se_inf
    z_crit = norm.ppf(1.0 - 0.001 / 2.0)
    pow_ceil = ((1.0 - norm.cdf(z_crit - delta_inf)) + norm.cdf(-z_crit - delta_inf)) * 100.0

    ax.plot(tot_b, pow_b, color="#16A34A", lw=2.3, marker="^", ms=4.2,
            label="More Replicates at 10 M/sample (n = 3 → 20)")
    ax.plot(tot_a, pow_a, color="#2563EB", lw=2.4, marker="o", ms=4.8,
            label="More Replicates at 20 M/sample (n = 2 → 10)")
    ax.plot(tot_c, pow_c, color="#DC2626", lw=2.5,
            label="Fixed n = 3, Deeper Sequencing (D = 10 → 67 M)")

    ax.axhline(pow_ceil, color="#DC2626", lw=1.1, ls="--", alpha=0.7)
    ax.text(392, pow_ceil + 2.2, f"n = 3 Infinite-Depth Ceiling ({pow_ceil:.0f}%)",
            ha="right", va="bottom", fontsize=7.9, color="#991B1B", fontweight="bold")

    # Compare all three at the exact same 240 M total read budget!
    ax.axvline(240, color="#64748B", lw=1.0, ls=":", alpha=0.8)
    p_b240 = wald_de_power(12, 10.0, mu_20m, alpha_disp, fc) * 100.0
    p_a240 = wald_de_power(6, 20.0, mu_20m, alpha_disp, fc) * 100.0
    p_c240 = wald_de_power(3, 40.0, mu_20m, alpha_disp, fc) * 100.0
    ax.annotate(f"Same 240 M Read Budget:\n• n=12 @ 10M → {p_b240:.0f}% power\n• n=6  @ 20M → {p_a240:.0f}% power\n• n=3  @ 40M → {p_c240:.0f}% power",
                xy=(240, p_a240), xytext=(255, 16.0),
                fontsize=7.9, fontweight="bold", color="#1E3A8A",
                arrowprops=dict(arrowstyle="->", color="#2563EB", lw=1.2),
                bbox=dict(boxstyle="round,pad=0.28", fc="#EFF6FF", ec="#93C5FD", lw=0.9))

    ax.set_xlim(55, 410)
    ax.set_ylim(0, 126)
    ax.set_yticks([0, 20, 40, 60, 80, 100])
    ax.set_xlabel("Total Experiment Sequencing Budget (Million Reads = 2n × Depth)")
    ax.set_ylabel("DE Detection Power for 1.5x Fold Change (%)")
    ax.set_title("Biological Replicates Beat Sequencing Depth ($\\alpha = 0.014$, $\\mu_{20\\mathrm{M}} = 80$, $p < 10^{-3}$)", pad=10)
    ax.grid(True, linestyle="--", alpha=0.35)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    ax.legend(loc="upper left", frameon=True, facecolor="#F8FAFC", edgecolor="#CBD5E1", fontsize=7.9)

    plt.tight_layout()
    out = os.path.join(OUT_DIR, "replicates_vs_depth_power.png")
    plt.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(fig)
    print("Saved:", out)


if __name__ == "__main__":
    make_rna_composition_enrichment()
    make_rin_degradation_3prime_bias()
    make_fragmentation_effective_length()
    make_hexamer_priming_bias()
    make_natural_duplicates_saturation()
    make_replicates_vs_depth_power()
    print("All 6 Lecture 4 Part 2 figures generated successfully!")
