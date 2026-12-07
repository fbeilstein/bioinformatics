#!/usr/bin/env python3
"""Generate standalone single-panel Part 1 (Biological Mechanisms) figures for Lecture 3."""

import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as patches

OUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "images")
os.makedirs(OUT_DIR, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10.5,
    "axes.titlesize": 11.8,
    "axes.titleweight": "bold",
    "axes.labelsize": 10.6,
    "axes.edgecolor": "#334155",
    "axes.linewidth": 1.0,
    "xtick.color": "#1e293b",
    "ytick.color": "#1e293b",
    "figure.facecolor": "white",
    "axes.facecolor": "#fcfdfe",
    "grid.color": "#cbd5e1",
    "grid.linestyle": "--",
    "grid.alpha": 0.55,
})


def fig1_hwe_parabola():
    """Standalone Plot 1: HWE genotype priors (1-f)^2, 2f(1-f), f^2 + rare-allele Het/Hom odds."""
    fig, ax = plt.subplots(figsize=(6.4, 4.4), dpi=220)
    fig.subplots_adjust(top=0.89, bottom=0.14, left=0.13, right=0.96)

    f = np.linspace(0, 1.0, 400)
    p00 = (1.0 - f) ** 2
    p01 = 2.0 * f * (1.0 - f)
    p11 = f ** 2

    ax.plot(f, p00, color="#2563eb", lw=2.5, label=r"$P(0/0) = (1-f)^2$ (Hom Ref)")
    ax.plot(f, p01, color="#16a34a", lw=2.6, label=r"$P(0/1) = 2f(1-f)$ (Het)")
    ax.plot(f, p11, color="#dc2626", lw=2.5, label=r"$P(1/1) = f^2$ (Hom Alt)")

    ax.axvspan(0.0, 0.05, color="#fef3c7", alpha=0.55, zorder=0)
    ax.axvline(0.01, color="#d97706", ls="--", lw=1.3)

    # Highlight f = 0.01 (Homework Task 3!)
    ax.scatter([0.01, 0.01], [2*0.01*0.99, 0.01**2], color=["#16a34a", "#dc2626"], s=52, zorder=6, edgecolor="white", lw=0.9)
    ax.annotate("Rare allele (f = 0.01):\nP(0/1) = 0.0198\nP(1/1) = 0.0001\n→ Het is 198× more likely!",
                xy=(0.015, 0.03), xytext=(0.14, 0.14),
                fontsize=8.1, fontweight="bold", color="#92400e",
                bbox=dict(boxstyle="round,pad=0.28", fc="#fffbeb", ec="#f59e0b", lw=0.9),
                arrowprops=dict(arrowstyle="->", color="#d97706", lw=1.2))

    ax.annotate("Max Het = 0.50\nat f = 0.50", xy=(0.5, 0.5), xytext=(0.56, 0.62),
                fontsize=8.1, fontweight="bold", color="#15803d",
                arrowprops=dict(arrowstyle="->", color="#16a34a", lw=1.1))

    ax.set_xlim(0, 1.0)
    ax.set_ylim(-0.02, 1.04)
    ax.set_xlabel("Population Alternate Allele Frequency $f$")
    ax.set_ylabel("Genotype Prior Probability $P(G)$")
    ax.set_title("Hardy–Weinberg Equilibrium (HWE) Diploid Priors")
    ax.grid(True)
    ax.legend(loc="upper center", bbox_to_anchor=(0.50, 0.99), fontsize=8.0,
              frameon=True, facecolor="white", framealpha=0.95)

    out_p = os.path.join(OUT_DIR, "part1_hwe_parabola.png")
    fig.savefig(out_p, dpi=220)
    plt.close(fig)
    print("Saved:", out_p)


def fig2_allele_freq_spectrum():
    """Standalone Plot 2: Allele Frequency vs. Clinical Effect (Mutation-Selection Balance)."""
    fig, ax = plt.subplots(figsize=(6.4, 4.4), dpi=220)
    fig.subplots_adjust(top=0.89, bottom=0.14, left=0.14, right=0.96)

    # Conceptual gnomAD / clinical effect landscape (log AF vs odds ratio / penetrance)
    af_grid = np.logspace(-5.3, -0.25, 300)

    # Shaded clinical zones
    ax.axvspan(5e-6, 1e-3, color="#fee2e2", alpha=0.45, zorder=0)
    ax.axvspan(1e-3, 1e-2, color="#fef9c3", alpha=0.40, zorder=0)
    ax.axvspan(1e-2, 0.6, color="#dcfce7", alpha=0.40, zorder=0)
    ax.axvline(0.01, color="#15803d", ls="--", lw=1.5)
    ax.axvline(0.001, color="#b91c1c", ls=":", lw=1.3)

    # Representative clinical loci + NA12878 BRCA1 variants
    pts = [
        ("BRCA1 Pathogenic\n(C61G, 43071077 T>TC)\nf ≈ 10⁻⁵ – 10⁻⁴", 5e-5, 18.0, "#dc2626", (1.2e-5, 6.0)),
        ("Moderate Risk\n(CHEK2, ATM)",                                3e-3, 3.2,  "#d97706", (1.3e-3, 8.2)),
        ("GWAS Common Risk\n(SNP array hits)",                         0.15, 1.25, "#7c3aed", (2.8e-2, 4.2)),
        ("NA12878 BRCA1 SNPs\n(rs1799966, rs16942,\nrs799917 — Benign ★★★)", 0.31, 1.0, "#15803d", (1.8e-2, 0.42)),
    ]
    for label, x, y, col, (tx, ty) in pts:
        ax.scatter([x], [y], s=85, color=col, edgecolor="white", lw=1.1, zorder=6)
        ax.annotate(label, xy=(x, y), xytext=(tx, ty),
                    fontsize=7.9, fontweight="bold", color=col,
                    bbox=dict(boxstyle="round,pad=0.22", fc="white", ec=col, lw=0.8, alpha=0.95),
                    arrowprops=dict(arrowstyle="->", color=col, lw=1.1))

    ax.text(3.2e-5, 36, "Ultra-Rare\n(Purifying Selection\nf ≈ μ / s)", ha="center", va="top",
            fontsize=7.9, fontweight="bold", color="#991b1b")
    ax.text(0.088, 36, "Common SNPs (MAF ≥ 1%)\nOverwhelmingly Benign\n(ACMG BA1 / BS1 rule!)",
            ha="center", va="top", fontsize=7.8, fontweight="bold", color="#166534")

    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(5e-6, 0.65)
    ax.set_ylim(0.25, 48)
    ax.set_xlabel("Population Allele Frequency $f$ (gnomAD, log scale)")
    ax.set_ylabel("Disease Odds Ratio / Effect Size (log)")
    ax.set_title("Mutation–Selection Balance: Why High-Risk Alleles Stay Rare")
    ax.grid(True, which="major")

    out_p = os.path.join(OUT_DIR, "part1_allele_freq_spectrum.png")
    fig.savefig(out_p, dpi=220)
    plt.close(fig)
    print("Saved:", out_p)


def fig3_brca1_domain_map():
    """Standalone Plot 3: Exact BRCA1 (1,863 aa) functional domains vs NA12878 Benign SNPs."""
    fig, ax = plt.subplots(figsize=(8.6, 3.6), dpi=220)
    fig.subplots_adjust(top=0.86, bottom=0.14, left=0.04, right=0.96)

    ax.set_xlim(-35, 1945)
    ax.set_ylim(0.7, 9.5)
    ax.axis("off")
    ax.set_title("BRCA1 Protein (1,863 aa, 23 Exons): Pathogenic Hotspots vs. NA12878 Benign Missense SNPs",
                 fontsize=11.4, fontweight="bold", pad=6)

    # Backbone bar (y=4.5..5.6)
    ax.add_patch(patches.FancyBboxPatch((0, 4.65), 1863, 0.85, boxstyle="round,pad=0.02,rounding_size=0.15",
                                        fc="#e2e8f0", ec="#64748b", lw=1.2))
    # Exon 11 bracket (~aa 224 - 1365 = 3.4 kb!)
    ax.add_patch(patches.Rectangle((224, 4.65), 1141, 0.85, fc="#f1f5f9", ec="#94a3b8", lw=1.0, ls="--"))
    ax.text(795, 5.08, "Exon 11 (~3.4 kb · disordered scaffold · high missense tolerance)",
            ha="center", va="center", fontsize=8.4, fontweight="bold", color="#475569")

    # Functional domains
    domains = [
        (1,    109,  "#dc2626", "RING\n(Zn²⁺)\nBARD1"),
        (1391, 1424, "#7c3aed", "CC\nPALB2"),
        (1646, 1736, "#dc2626", "BRCT 1"),
        (1760, 1855, "#b91c1c", "BRCT 2"),
    ]
    for s, e, col, lbl in domains:
        ax.add_patch(patches.FancyBboxPatch((s, 4.40), e - s, 1.35, boxstyle="round,pad=0.02,rounding_size=0.15",
                                            fc=col, ec="#1e293b", lw=1.1, zorder=4))
        cx = 0.5 * (s + e)
        if e - s < 70:
            ax.text(cx, 6.25, lbl, ha="center", va="bottom", fontsize=7.6, fontweight="bold", color=col)
        else:
            ax.text(cx, 5.08, lbl, ha="center", va="center", fontsize=6.7, fontweight="bold", color="white", zorder=5)

    # Pathogenic hotspots (TOP annotations in red)
    path_vars = [
        (61,   "C61G (Pathogenic)\ndisrupts Zn²⁺ RING!",      (240, 8.1)),
        (1613, "chr17:43,071,077 T>TC\n(Pathogenic frameshift → NMD!)", (1180, 8.2)),
        (1775, "M1775R (Pathogenic)\ndisrupts BRCT fold!",    (1680, 8.1)),
    ]
    for pos, txt, (tx, ty) in path_vars:
        ax.scatter([pos], [5.85], s=58, color="#dc2626", marker="v", zorder=7)
        ax.annotate(txt, xy=(pos, 5.95), xytext=(tx, ty), ha="center",
                    fontsize=7.7, fontweight="bold", color="#991b1b",
                    bbox=dict(boxstyle="round,pad=0.22", fc="#fef2f2", ec="#f87171", lw=0.85),
                    arrowprops=dict(arrowstyle="->", color="#dc2626", lw=1.1))

    # NA12878 Benign ★★★ missense SNPs (BOTTOM annotations in green!)
    benign_vars = [
        (871,  "rs799917\n(P871L)",    (520,  1.65)),
        (1038, "rs16941\n(E1038G)",    (880,  1.65)),
        (1183, "rs16942\n(K1183R)",    (1240, 1.65)),
        (1613, "rs1799966 (S1613G)\n43,071,077 T>C · Benign ★★★", (1640, 1.65)),
    ]
    for pos, txt, (tx, ty) in benign_vars:
        ax.scatter([pos], [4.30], s=55, color="#16a34a", marker="^", zorder=7)
        ax.annotate(txt, xy=(pos, 4.20), xytext=(tx, ty), ha="center",
                    fontsize=7.6, fontweight="bold", color="#166534",
                    bbox=dict(boxstyle="round,pad=0.20", fc="#f0fdf4", ec="#4ade80", lw=0.85),
                    arrowprops=dict(arrowstyle="->", color="#16a34a", lw=1.05))

    ax.text(0, 3.85, "N-term (aa 1)", ha="left", fontsize=7.8, color="#475569", fontweight="bold")
    ax.text(1920, 3.85, "C-term (1,863)", ha="right", fontsize=7.8, color="#475569", fontweight="bold")

    out_p = os.path.join(OUT_DIR, "part1_brca1_domain_map.png")
    fig.savefig(out_p, dpi=220)
    plt.close(fig)
    print("Saved:", out_p)


def fig4_brca1_penetrance_age():
    """Standalone Plot 4: Age-dependent incomplete penetrance of pathogenic BRCA1 carriers."""
    fig, ax = plt.subplots(figsize=(6.4, 4.4), dpi=220)
    fig.subplots_adjust(top=0.89, bottom=0.14, left=0.13, right=0.96)

    age = np.array([20, 30, 40, 50, 60, 70, 80])
    # Kuchenbaecker et al. JAMA 2017 cumulative risks (%)
    brca_breast = np.array([0.2, 4.0, 21.0, 44.0, 59.0, 67.0, 72.0])
    brca_ovar   = np.array([0.0, 0.5,  2.5, 11.0, 26.0, 38.0, 44.0])
    pop_breast  = np.array([0.0, 0.1,  0.5,  2.0,  5.0,  9.0, 12.5])

    ax.plot(age, brca_breast, color="#dc2626", lw=2.8, marker="o", ms=5.5, label="BRCA1 carrier — Breast cancer (~72% by 80)")
    ax.plot(age, brca_ovar,   color="#7c3aed", lw=2.5, marker="s", ms=5.0, label="BRCA1 carrier — Ovarian cancer (~44% by 80)")
    ax.plot(age, pop_breast,  color="#64748b", lw=2.0, ls="--", marker="^", ms=4.5, label="General population — Breast (~12.5%)")

    ax.fill_between(age, brca_breast, 100, color="#f1f5f9", alpha=0.55)
    ax.annotate("Incomplete penetrance:\n~28% of carriers never\ndevelop breast cancer!",
                xy=(75, 72), xytext=(42, 81),
                fontsize=8.0, fontweight="bold", color="#334155",
                bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#94a3b8", lw=0.85),
                arrowprops=dict(arrowstyle="->", color="#475569", lw=1.1))

    ax.set_xlim(20, 82)
    ax.set_ylim(0, 100)
    ax.set_xlabel("Age (years)")
    ax.set_ylabel("Cumulative Cancer Risk (%)")
    ax.set_title("Incomplete, Age-Dependent Penetrance in BRCA1 Carriers")
    ax.grid(True)
    ax.legend(loc="upper left", bbox_to_anchor=(0.01, 0.72), fontsize=7.8,
              frameon=True, facecolor="white", framealpha=0.95)

    out_p = os.path.join(OUT_DIR, "part1_brca1_penetrance_age.png")
    fig.savefig(out_p, dpi=220)
    plt.close(fig)
    print("Saved:", out_p)


def fig5_germline_vs_somatic_vaf():
    """Standalone Plot 5: Diploid Germline VAF vs Somatic Tumor Subclones & ctDNA."""
    fig, ax = plt.subplots(figsize=(6.4, 4.4), dpi=220)
    fig.subplots_adjust(top=0.89, bottom=0.14, left=0.13, right=0.96)

    vaf = np.linspace(0, 100, 600)
    # Stylized density distributions illustrating the 3 clinical regimes
    germline = (0.95 * np.exp(-0.5 * ((vaf - 50.0) / 3.8) ** 2) +
                0.70 * np.exp(-0.5 * ((vaf - 99.0) / 2.2) ** 2))
    somatic  = (0.62 * np.exp(-0.5 * ((vaf - 18.0) / 3.5) ** 2) +
                0.35 * np.exp(-0.5 * ((vaf - 8.5) / 2.2) ** 2))
    ctdna    =  0.85 * np.exp(-0.5 * ((vaf - 1.2) / 0.9) ** 2)

    ax.fill_between(vaf, 0, germline, color="#2563eb", alpha=0.22)
    ax.plot(vaf, germline, color="#1d4ed8", lw=2.4, label="Germline Diploid (NA12878: 50% Het, 100% Hom)")

    ax.fill_between(vaf, 0, somatic, color="#f97316", alpha=0.28)
    ax.plot(vaf, somatic, color="#ea580c", lw=2.3, ls="--", label="Tumor Biopsy (purity + subclones: 5–25% VAF)")

    ax.fill_between(vaf, 0, ctdna, color="#dc2626", alpha=0.35)
    ax.plot(vaf, ctdna, color="#b91c1c", lw=2.2, label="Liquid Biopsy ctDNA (0.1–2% → needs Duplex UMI!)")

    ax.axvline(50, color="#1d4ed8", ls=":", lw=1.2, alpha=0.7)
    ax.text(50, 1.01, "Diploid 0/1\n(HWE holds)", ha="center", va="bottom", fontsize=7.9, fontweight="bold", color="#1d4ed8")
    ax.text(17, 0.67, "Somatic\n500× panel", ha="center", va="bottom", fontsize=7.9, fontweight="bold", color="#c2410c")
    ax.annotate("ctDNA 0.1–1%\n(20,000× UMI!)", xy=(1.8, 0.72), xytext=(12, 0.96),
                fontsize=7.8, fontweight="bold", color="#991b1b",
                arrowprops=dict(arrowstyle="->", color="#dc2626", lw=1.1))

    ax.set_xlim(0, 102)
    ax.set_ylim(0, 1.48)
    ax.set_xlabel("Observed Variant Allele Fraction — VAF (%)")
    ax.set_ylabel("Relative Variant Density")
    ax.set_title("Why Tumor Purity & ctDNA Break Diploid HWE Calling")
    ax.grid(True)
    ax.legend(loc="upper right", fontsize=7.5,
              frameon=True, facecolor="white", framealpha=0.95)

    out_p = os.path.join(OUT_DIR, "part1_germline_vs_somatic_vaf.png")
    fig.savefig(out_p, dpi=220)
    plt.close(fig)
    print("Saved:", out_p)


if __name__ == "__main__":
    fig1_hwe_parabola()
    fig2_allele_freq_spectrum()
    fig3_brca1_domain_map()
    fig4_brca1_penetrance_age()
    fig5_germline_vs_somatic_vaf()
    print("ALL_L3_PART1_FIGURES_GENERATED")
