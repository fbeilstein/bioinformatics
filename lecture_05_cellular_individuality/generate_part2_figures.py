"""
Generate 6 standalone single-panel 200-DPI Matplotlib figures for Lecture 5, Part 2
(Instrumental Methods: Droplet Microfluidics, Close-Packed Hydrogel Beads,
RT Capture Efficiency, Sequencing Saturation, MT- Apoptotic Leakage, and
Cell Hashing Super-Loading Economics).

All mathematical curves share exact closed-form kernels with the two Part 2
interactive browser labs (microfluidic_droplet_lab.html and
apoptosis_leakage_hashing_lab.html). Leaves all 10 existing Part 3/4 PNGs untouched.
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
# Shared exact microfluidic/single-cell helpers (cross-checked against JS labs)
# =============================================================================
def bead_distribution(mode: str = "packed"):
    """Return (P(0 beads), P(1 bead), P(>=2 beads)) for a microfluidic droplet."""
    if mode == "poisson":
        e1 = math.exp(-1.0)
        return (e1, e1, 1.0 - 2.0 * e1)
    # Close-packed deformable hydrogel beads (Abate / 10x Chromium ~82% single-bead)
    return (0.12, 0.82, 0.06)


def droplet_joint_outcomes(lam: float, bead_mode: str = "packed"):
    """Exact joint encapsulation outcomes for Poisson cells (rate lam) x beads."""
    pb0, pb1, pb2 = bead_distribution(bead_mode)
    pc0 = math.exp(-lam)
    pc1 = lam * pc0
    pc2 = 1.0 - pc0 - pc1
    singlet_gem = pc1 * pb1
    multiplet_gem = pc2 * pb1
    cell_recovery = math.exp(-lam) * pb1  # fraction of loaded cells -> clean 1-cell+1-bead GEM
    cond_multiplet = pc2 / (1.0 - pc0) if lam > 1e-12 else 0.0
    return {
        "empty": pc0 * pb0,
        "bead_only": pc0 * (pb1 + pb2),
        "cell_lost_no_bead": (pc1 + pc2) * pb0,
        "singlet_gem": singlet_gem,
        "multiplet_gem": multiplet_gem,
        "multi_bead_cell": (pc1 + pc2) * pb2,
        "cell_recovery": cell_recovery,
        "cond_multiplet": cond_multiplet,
    }


def transcript_detection_prob(m_copies: float, q_eff: float) -> float:
    """Probability >=1 copy is reverse-transcribed inside a 1-nL droplet."""
    return float(1.0 - (1.0 - q_eff) ** m_copies)


def umi_saturation_yield(raw_reads: float, unique_pool: float):
    """Finite-pool UMI discovery U(R) = M(1 - exp(-R/M)) and saturation 1 - U/R."""
    if raw_reads <= 0 or unique_pool <= 0:
        return 0.0, 0.0
    u = float(unique_pool * (-math.expm1(-raw_reads / unique_pool)))
    sat = float(1.0 - u / raw_reads)
    return u, sat


def mt_leakage_pct(f_leak: float, mt0_frac: float = 0.020) -> float:
    """Two-compartment apoptotic cytoplasmic leakage model (returns % MT)."""
    num = mt0_frac
    den = mt0_frac + (1.0 - mt0_frac) * (1.0 - f_leak)
    return float(100.0 * num / den)


def hashing_superloading_metrics(n_recovered: float, n_samples: int,
                                 rate_per_1k: float = 0.008):
    """
    10x Chromium multiplet scaling (~0.8% per 1,000 recovered barcodes) with
    S equal-proportion multiplexed samples (HTO Cell Hashing or donor SNPs).
    """
    rho_tot = min(0.45, rate_per_1k * (n_recovered / 1000.0))
    clean_singlets = n_recovered * (1.0 - rho_tot)
    total_doublets = n_recovered * rho_tot
    resolved_doublets = total_doublets * ((n_samples - 1.0) / n_samples)
    hidden_doublets = total_doublets / n_samples
    retained = clean_singlets + hidden_doublets
    hidden_rate = hidden_doublets / retained if retained > 0 else 0.0
    return {
        "rho_tot": rho_tot,
        "clean_singlets": clean_singlets,
        "resolved_doublets": resolved_doublets,
        "hidden_doublets": hidden_doublets,
        "hidden_rate": hidden_rate,
    }


# =============================================================================
# Figure 1: The "Fruit Smoothie" Bulk Paradox vs. Single-Cell Individuality
# =============================================================================
def make_bulk_vs_single_cell_simpson():
    fig, ax = plt.subplots(figsize=(6.8, 4.4), dpi=200)

    x = np.linspace(0, 10, 500)
    # Tissue A: Heterogeneous PBMCs (50% T-cells at x=2.0 + 50% Monocytes at x=8.0) -> Mean = 5.0
    pdf_t = 0.50 * norm.pdf(x, loc=2.0, scale=0.62)
    pdf_m = 0.50 * norm.pdf(x, loc=8.0, scale=0.62)
    pdf_a = pdf_t + pdf_m

    # Tissue B: Homogeneous intermediate state (100% cells around x=5.0) -> Exact same Mean = 5.0!
    pdf_b = norm.pdf(x, loc=5.0, scale=0.72)

    ax.fill_between(x, 0, pdf_a, color="#2563EB", alpha=0.18)
    ax.plot(x, pdf_a, color="#2563EB", lw=2.5, label="Heterogeneous Tissue (50% Low + 50% High cells)")
    ax.fill_between(x, 0, pdf_b, color="#D97706", alpha=0.14)
    ax.plot(x, pdf_b, color="#D97706", lw=2.3, ls="--", label="Homogeneous Tissue (100% Intermediate cells)")

    # Identical bulk RNA-seq average at x = 5.0
    ax.axvline(5.0, color="#DC2626", lw=2.4, ls="-")
    ax.annotate("Bulk RNA-Seq reads ONLY\nthis single average (μ = 5.0)!\nBoth tissues look IDENTICAL.",
                xy=(5.0, 0.54), xytext=(5.55, 0.56),
                fontsize=8.1, fontweight="bold", color="#991B1B",
                arrowprops=dict(arrowstyle="->", color="#DC2626", lw=1.3),
                bbox=dict(boxstyle="round,pad=0.28", fc="#FEF2F2", ec="#FCA5A5", lw=0.9))

    ax.text(2.0, 0.36, "Subpopulation 1\n(e.g. T cells)", ha="center", va="bottom",
            fontsize=8.1, fontweight="bold", color="#1E40AF")
    ax.text(8.0, 0.36, "Subpopulation 2\n(e.g. Monocytes)", ha="center", va="bottom",
            fontsize=8.1, fontweight="bold", color="#1E40AF")

    ax.set_xlim(0, 10)
    ax.set_ylim(0, 0.74)
    ax.set_xlabel("Marker Gene Expression Level (log-normalized units)")
    ax.set_ylabel("Single-Cell Population Density")
    ax.set_title("The Bulk 'Fruit Smoothie' Paradox: Identical Averages, Opposite Biology", pad=10)
    ax.grid(True, linestyle="--", alpha=0.35)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(loc="upper left", frameon=True, facecolor="#F8FAFC", edgecolor="#CBD5E1", fontsize=8.0)

    plt.tight_layout()
    out = os.path.join(OUT_DIR, "bulk_vs_single_cell_simpson.png")
    plt.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(fig)
    print("Saved:", out)


# =============================================================================
# Figure 2: Breaking the Double-Poisson Barrier (Close-Packed Hydrogel Beads)
# =============================================================================
def make_bead_subpoisson_vs_poisson():
    fig, ax = plt.subplots(figsize=(6.8, 4.4), dpi=200)

    labels = ["0 Beads\n(Cell Lost!)", "1 Bead\n(Productive GEM!)", "≥ 2 Beads\n(Multi-Barcode)"]
    x = np.arange(len(labels))
    w = 0.34

    p_pois = [v * 100.0 for v in bead_distribution("poisson")]
    p_pack = [v * 100.0 for v in bead_distribution("packed")]

    b1 = ax.bar(x - w / 2, p_pois, width=w, color="#94A3B8", edgecolor="#475569", lw=1.0,
                label="Random Poisson Rigid Beads (λ_bead = 1.0)")
    b2 = ax.bar(x + w / 2, p_pack, width=w, color="#2563EB", edgecolor="#1E40AF", lw=1.0,
                label="Close-Packed Hydrogel Beads (10x Chromium)")

    for bar, col in [(b1, "#334155"), (b2, "#1E3A8A")]:
        for rect in bar:
            h = rect.get_height()
            ax.text(rect.get_x() + rect.get_width() / 2.0, h + 1.8, f"{h:.1f}%",
                    ha="center", va="bottom", fontsize=9.0, fontweight="bold", color=col)

    ax.annotate("2.2x higher single-bead\nyield → ~65–78% cell\nrecovery instead of 35%!",
                xy=(1 + w / 2, p_pack[1]), xytext=(1.55, 67.0),
                fontsize=8.1, fontweight="bold", color="#166534",
                arrowprops=dict(arrowstyle="->", color="#16A34A", lw=1.3),
                bbox=dict(boxstyle="round,pad=0.28", fc="#F0FDF4", ec="#86EFAC", lw=0.9))

    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=9.2, fontweight="bold")
    ax.set_ylim(0, 104)
    ax.set_ylabel("Share of Generated Oil Droplets (%)")
    ax.set_title("Sub-Poisson Hydrogel Bead Packing Breaks the 36.8% Poisson Ceiling", pad=10)
    ax.grid(axis="y", linestyle="--", alpha=0.35)
    ax.set_axisbelow(True)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(loc="upper left", frameon=True, facecolor="#F8FAFC", edgecolor="#CBD5E1", fontsize=8.1)

    plt.tight_layout()
    out = os.path.join(OUT_DIR, "bead_subpoisson_vs_poisson.png")
    plt.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(fig)
    print("Saved:", out)


# =============================================================================
# Figure 3: In-Droplet RT Capture Efficiency (q) & Transcript Detection
# =============================================================================
def make_capture_efficiency_and_gene_detection():
    fig, ax = plt.subplots(figsize=(6.8, 4.4), dpi=200)

    m = np.arange(1, 61)
    curves = [
        (0.40, "#7C3AED", "-",  "Plate FACS Smart-seq2 (q ≈ 40%)"),
        (0.22, "#16A34A", "-",  "10x Chromium 3' v3 (q ≈ 22%)"),
        (0.12, "#2563EB", "-",  "10x Chromium 3' v2 / PBMC3k (q ≈ 12%)"),
        (0.05, "#D97706", "--", "Early Drop-seq (q ≈ 5%)"),
    ]
    for q, col, ls, lbl in curves:
        p = np.array([transcript_detection_prob(x, q) * 100.0 for x in m])
        ax.plot(m, p, color=col, lw=2.3, ls=ls, label=lbl)

    # Shaded low-copy TF dropout zone
    ax.axvspan(1, 8, color="#EF4444", alpha=0.10)
    ax.axvline(5, color="#DC2626", lw=1.1, ls=":")
    p5_v2 = transcript_detection_prob(5, 0.12) * 100.0
    ax.scatter([5], [p5_v2], color="#2563EB", s=46, zorder=6, edgecolor="white", lw=1.0)
    ax.annotate(f"Low-copy TF (m = 5 copies):\n10x v2 detects only {p5_v2:.0f}%\n({100 - p5_v2:.0f}% technical zeros!)",
                xy=(5, p5_v2), xytext=(15.5, 22.0),
                fontsize=8.0, fontweight="bold", color="#991B1B",
                arrowprops=dict(arrowstyle="->", color="#DC2626", lw=1.2),
                bbox=dict(boxstyle="round,pad=0.26", fc="#FEF2F2", ec="#FCA5A5", lw=0.9))

    ax.axhline(95.0, color="#64748B", lw=1.0, ls="--", alpha=0.7)
    ax.text(35.0, 93.2, "95% reliable detection", ha="center", va="top",
            fontsize=7.8, color="#475569", fontweight="bold")

    ax.set_xlim(1, 60)
    ax.set_ylim(0, 108)
    ax.set_xlabel("True Cellular mRNA Abundance m (Molecules per Cell)")
    ax.set_ylabel("Gene Detection Probability  1 − (1 − q)ᵐ  (%)")
    ax.set_title("Physical Origin of 97% Sparsity: In-Droplet RT Capture Efficiency (q)", pad=10)
    ax.grid(True, linestyle="--", alpha=0.35)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(loc="lower right", frameon=True, facecolor="#F8FAFC", edgecolor="#CBD5E1", fontsize=8.0)

    plt.tight_layout()
    out = os.path.join(OUT_DIR, "capture_efficiency_and_gene_detection.png")
    plt.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(fig)
    print("Saved:", out)


# =============================================================================
# Figure 4: Sequencing Saturation & Marginal New-UMI Yield per Cell
# =============================================================================
def make_sequencing_saturation_curve():
    fig, ax = plt.subplots(figsize=(6.8, 4.4), dpi=200)

    reads_k = np.linspace(1.0, 100.0, 300)  # thousands of raw reads/cell
    reads = reads_k * 1000.0

    # Two cell sizes: Resting lymphocyte (M = 4,000 captured cDNAs) vs Large monocyte/tumor (M = 16,000)
    sat_lym = np.array([umi_saturation_yield(r, 4000.0)[1] * 100.0 for r in reads])
    sat_mon = np.array([umi_saturation_yield(r, 16000.0)[1] * 100.0 for r in reads])

    ax.plot(reads_k, sat_lym, color="#DC2626", lw=2.4, label="Resting Lymphocyte (M = 4,000 captured cDNAs)")
    ax.plot(reads_k, sat_mon, color="#2563EB", lw=2.4, label="Large Monocyte / Tumor Cell (M = 16,000 cDNAs)")

    # Sweet-spot band (20k - 50k reads/cell)
    ax.axvspan(20, 50, color="#16A34A", alpha=0.11)
    ax.text(35, 22.0, "10x Recommended\nSweet Spot\n(20k–50k reads/cell)",
            ha="center", va="bottom", fontsize=8.0, fontweight="bold", color="#166534",
            bbox=dict(boxstyle="round,pad=0.25", fc="#F0FDF4", ec="#86EFAC", lw=0.9))

    # PBMC3k actual depth (~69k reads/cell)
    ax.axvline(69, color="#7C3AED", lw=1.4, ls="--")
    s69_lym = umi_saturation_yield(69000.0, 4000.0)[1] * 100.0
    s69_mon = umi_saturation_yield(69000.0, 16000.0)[1] * 100.0
    ax.scatter([69, 69], [s69_lym, s69_mon], color=["#DC2626", "#2563EB"], s=44, zorder=6, edgecolor="white", lw=0.9)
    ax.annotate(f"PBMC3k (~69k reads/cell):\nLymphocyte {s69_lym:.0f}% saturated\nMonocyte {s69_mon:.0f}% saturated",
                xy=(69, s69_mon), xytext=(55.5, 42.0),
                fontsize=7.9, fontweight="bold", color="#5B21B6",
                arrowprops=dict(arrowstyle="->", color="#7C3AED", lw=1.2),
                bbox=dict(boxstyle="round,pad=0.26", fc="#F5F3FF", ec="#C4B5FD", lw=0.9))

    ax.set_xlim(0, 100)
    ax.set_ylim(0, 106)
    ax.set_xlabel("Raw Sequenced Reads per Cell (Thousands)")
    ax.set_ylabel("Sequencing Saturation  1 − U(R) / R  (%)")
    ax.set_title("PCR Duplicate Saturation: Diminishing UMI Yield Beyond 50k Reads/Cell", pad=10)
    ax.grid(True, linestyle="--", alpha=0.35)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(loc="lower right", frameon=True, facecolor="#F8FAFC", edgecolor="#CBD5E1", fontsize=8.0)

    plt.tight_layout()
    out = os.path.join(OUT_DIR, "sequencing_saturation_curve.png")
    plt.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(fig)
    print("Saved:", out)


# =============================================================================
# Figure 5: Apoptotic Cytoplasmic Leakage -> Mitochondrial RNA % Spike
# =============================================================================
def make_ambient_soup_and_mt_leakage():
    fig, ax = plt.subplots(figsize=(6.8, 4.4), dpi=200)

    f = np.linspace(0.0, 0.985, 400)
    fp = f * 100.0
    mt_pbmc = np.array([mt_leakage_pct(x, 0.020) for x in f])
    mt_card = np.array([mt_leakage_pct(x, 0.080) for x in f])

    ax.plot(fp, mt_pbmc, color="#2563EB", lw=2.5, label="PBMC Baseline (Intact 2.0% MT- RNA)")
    ax.plot(fp, mt_card, color="#D97706", lw=2.2, ls="--", label="High-Metabolic Tissue (Intact 8.0% MT- RNA)")

    # Mark PBMC3k 3-MAD cutoff (4.43% at ~56% cytoplasmic loss) & Homework Q3 (50% MT at 98% loss)
    f_mad = 1.0 - (0.020 / 0.0443 - 0.020) / 0.980
    f_50  = 1.0 - (0.020 / 0.5000 - 0.020) / 0.980
    ax.scatter([f_mad * 100.0, f_50 * 100.0], [4.43, 50.0],
               color=["#16A34A", "#DC2626"], s=52, zorder=6, edgecolor="white", lw=1.0)

    ax.axhline(4.43, color="#16A34A", lw=1.1, ls=":")
    ax.annotate(f"PBMC3k 3-MAD Cutoff (4.43%)\n≈ {f_mad*100:.0f}% cytoplasmic RNA lost",
                xy=(f_mad * 100.0, 4.43), xytext=(22.0, 22.0),
                fontsize=8.0, fontweight="bold", color="#166534",
                arrowprops=dict(arrowstyle="->", color="#16A34A", lw=1.2),
                bbox=dict(boxstyle="round,pad=0.25", fc="#F0FDF4", ec="#86EFAC", lw=0.9))

    ax.annotate(f"Apoptotic Husk (50% MT, HW Q3):\n{f_50*100:.1f}% cytoplasm leaked out;\n~1 μm mitochondria stay trapped!",
                xy=(f_50 * 100.0, 50.0), xytext=(36.0, 48.0),
                fontsize=8.0, fontweight="bold", color="#991B1B",
                arrowprops=dict(arrowstyle="->", color="#DC2626", lw=1.3),
                bbox=dict(boxstyle="round,pad=0.26", fc="#FEF2F2", ec="#FCA5A5", lw=0.9))

    ax.set_xlim(0, 100)
    ax.set_ylim(0, 68)
    ax.set_xlabel("Fraction of Soluble Cytoplasmic mRNA Leaked Out f_leak (%)")
    ax.set_ylabel("Observed Mitochondrial Fraction pct_counts_mt (%)")
    ax.set_title("Membrane Rupture Physics: How Cytoplasmic Leakage Drives MT-% Spikes", pad=10)
    ax.grid(True, linestyle="--", alpha=0.35)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(loc="upper left", frameon=True, facecolor="#F8FAFC", edgecolor="#CBD5E1", fontsize=8.0)

    plt.tight_layout()
    out = os.path.join(OUT_DIR, "ambient_soup_and_mt_leakage.png")
    plt.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(fig)
    print("Saved:", out)


# =============================================================================
# Figure 6: Super-Loading & Cell Hashing (HTO) Doublet-Removal Economics
# =============================================================================
def make_superloading_hashing_economics():
    fig, ax = plt.subplots(figsize=(6.8, 4.4), dpi=200)

    n_k = np.linspace(2.0, 35.0, 200)  # thousands of recovered barcodes/lane
    n_cells = n_k * 1000.0

    for s_plex, col, ls, lbl in [
        (1,  "#DC2626", "-",  "1 Sample (Standard Unhashed Lane)"),
        (4,  "#D97706", "--", "4-Plex Cell Hashing / Donors (75% doublets caught)"),
        (8,  "#2563EB", "-",  "8-Plex Cell Hashing / Donors (87.5% caught)"),
        (16, "#16A34A", "-.", "16-Plex Donor Pool / demuxlet (93.8% caught)"),
    ]:
        hid = np.array([hashing_superloading_metrics(n, s_plex)["hidden_rate"] * 100.0 for n in n_cells])
        ax.plot(n_k, hid, color=col, lw=2.3, ls=ls, label=lbl)

    ax.axhline(5.0, color="#475569", lw=1.1, ls=":")
    ax.text(15.2, 5.4, "5% practical hidden-doublet ceiling", ha="center", va="bottom",
            fontsize=7.8, color="#334155", fontweight="bold")

    # Highlight 25k super-loading comparison: 1-plex (20%) vs 8-plex (3.0%)
    r1 = hashing_superloading_metrics(25000, 1)["hidden_rate"] * 100.0
    r8 = hashing_superloading_metrics(25000, 8)["hidden_rate"] * 100.0
    ax.scatter([25, 25], [r1, r8], color=["#DC2626", "#2563EB"], s=48, zorder=6, edgecolor="white", lw=1.0)
    ax.annotate(f"Super-Loading 25k cells/lane:\n• Unhashed: {r1:.0f}% hidden doublets!\n• 8-Plex HTO: only {r8:.1f}% hidden\n  (20k clean singlets, ~6–8x cheaper!)",
                xy=(25, r8), xytext=(19.2, 10.6),
                fontsize=7.9, fontweight="bold", color="#1E3A8A",
                arrowprops=dict(arrowstyle="->", color="#2563EB", lw=1.3),
                bbox=dict(boxstyle="round,pad=0.28", fc="#EFF6FF", ec="#93C5FD", lw=0.9))

    ax.set_xlim(2, 35)
    ax.set_ylim(0, 32)
    ax.set_xlabel("Target Recovered Barcodes per 10x Chromium Lane (Thousands)")
    ax.set_ylabel("Unresolved Hidden Intra-Sample Doublet Rate (%)")
    ax.set_title("Super-Loading Economics: Cell Hashing (HTO) & Donor Multiplexing", pad=10)
    ax.grid(True, linestyle="--", alpha=0.35)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(loc="upper left", frameon=True, facecolor="#F8FAFC", edgecolor="#CBD5E1", fontsize=7.9)

    plt.tight_layout()
    out = os.path.join(OUT_DIR, "superloading_hashing_economics.png")
    plt.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(fig)
    print("Saved:", out)


if __name__ == "__main__":
    make_bulk_vs_single_cell_simpson()
    make_bead_subpoisson_vs_poisson()
    make_capture_efficiency_and_gene_detection()
    make_sequencing_saturation_curve()
    make_ambient_soup_and_mt_leakage()
    make_superloading_hashing_economics()
    print("All 6 Lecture 5 Part 2 figures generated successfully!")
