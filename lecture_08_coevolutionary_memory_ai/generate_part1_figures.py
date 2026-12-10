#!/usr/bin/env python3
"""Generate standalone single-panel biological figures for Lecture 8 Part 1."""

import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Circle, Rectangle

OUT_DIR = "/data/python_scripts/bioinformatics/lecture_08_coevolutionary_memory_ai/images"
os.makedirs(OUT_DIR, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 11.2,
    "axes.titlesize": 12.6,
    "axes.titleweight": "bold",
    "axes.labelsize": 11.2,
    "axes.edgecolor": "#334155",
    "axes.linewidth": 1.1,
    "xtick.color": "#334155",
    "ytick.color": "#334155",
    "figure.facecolor": "white",
    "axes.facecolor": "white",
})


def plot_global_epistasis_cliff():
    """Two-state Boltzmann sigmoid showing marginal stability & global epistasis cliff."""
    RT = 0.592  # kcal/mol at 298 K
    dg = np.linspace(-6.5, 4.5, 500)
    frac = 1.0 / (1.0 + np.exp(dg / RT))

    dg_wt = -4.0
    ddg_a = 2.3
    ddg_b = 2.3
    dg_a = dg_wt + ddg_a
    dg_ab = dg_wt + ddg_a + ddg_b  # ΔΔG_int = 0 (no physical contact!)

    f_wt = 1.0 / (1.0 + np.exp(dg_wt / RT))
    f_a = 1.0 / (1.0 + np.exp(dg_a / RT))
    f_ab = 1.0 / (1.0 + np.exp(dg_ab / RT))
    f_add_pred = f_a * f_a

    fig, ax = plt.subplots(figsize=(8.2, 4.8), dpi=220)

    ax.axvspan(-6.5, -1.2, color="#DCFCE7", alpha=0.55, zorder=0)
    ax.axvspan(-1.2, 1.2, color="#FEF3C7", alpha=0.65, zorder=0)
    ax.axvspan(1.2, 4.5, color="#FEE2E2", alpha=0.55, zorder=0)

    ax.text(-4.1, 0.12, "Buffered Plateau\n(Folded & Bright)", ha="center", va="center",
            fontsize=10.2, fontweight="bold", color="#166534")
    ax.text(0.0, 0.12, "Unfolding\nCliff", ha="center", va="center",
            fontsize=10.2, fontweight="bold", color="#92400E")
    ax.text(2.95, 0.12, "Denatured &\nDegraded / Dark", ha="center", va="center",
            fontsize=10.2, fontweight="bold", color="#991B1B")

    ax.axvline(0.0, color="#94A3B8", ls="--", lw=1.2, zorder=1)
    ax.axhline(0.5, color="#94A3B8", ls=":", lw=1.0, zorder=1)

    ax.plot(dg, frac, color="#1D4ED8", lw=3.0, zorder=3,
            label=r"Two-state Boltzmann: $f(\Delta G) = [1 + e^{\Delta G / RT}]^{-1}$")

    ax.scatter([dg_wt], [f_wt], s=110, color="#16A34A", edgecolor="white", linewidth=1.8, zorder=5)
    ax.scatter([dg_a], [f_a], s=110, color="#D97706", edgecolor="white", linewidth=1.8, zorder=5)
    ax.scatter([dg_ab], [f_ab], s=125, color="#DC2626", edgecolor="white", linewidth=1.8, zorder=5)
    ax.scatter([dg_ab], [f_add_pred], s=95, facecolors="white", edgecolors="#64748B",
               linewidth=2.0, linestyle="--", zorder=5)

    # Step 1 arrow
    ax.annotate("", xy=(dg_a - 0.12, f_a + 0.015), xytext=(dg_wt + 0.12, f_wt),
                arrowprops=dict(arrowstyle="->", color="#D97706", lw=2.0, connectionstyle="arc3,rad=-0.18"))
    ax.text(-2.85, 1.05, r"$+\Delta\Delta G_A = +2.3$", ha="center", fontsize=9.8,
            fontweight="bold", color="#B45309")

    # Step 2 arrow
    ax.annotate("", xy=(dg_ab - 0.12, f_ab + 0.03), xytext=(dg_a + 0.12, f_a - 0.01),
                arrowprops=dict(arrowstyle="->", color="#DC2626", lw=2.0, connectionstyle="arc3,rad=-0.22"))
    ax.text(-0.85, 0.99, r"$+\Delta\Delta G_B = +2.3$ ($\Delta\Delta G_{\mathrm{int}} = 0$)",
            ha="left", fontsize=9.3, fontweight="bold", color="#B91C1C")

    # Vertical epistasis gap arrow
    ax.annotate("", xy=(dg_ab, f_ab + 0.035), xytext=(dg_ab, f_add_pred - 0.035),
                arrowprops=dict(arrowstyle="<->", color="#7C3AED", lw=2.3))
    ax.text(dg_ab + 0.25, 0.62,
            f"Global Epistasis!\nExpected: {f_add_pred*100:.0f}%\nObserved: {f_ab*100:.0f}%",
            ha="left", va="center", fontsize=9.8, fontweight="bold", color="#5B21B6",
            bbox=dict(boxstyle="round,pad=0.35", facecolor="#F5F3FF", edgecolor="#C4B5FD", lw=1.1))

    # Point labels (zero spine touch!)
    ax.annotate(f"WT\n($\\Delta G = -4.0$, {f_wt*100:.1f}%)",
                xy=(dg_wt, f_wt), xytext=(-5.05, 0.78),
                fontsize=9.4, fontweight="bold", color="#166534", ha="center",
                arrowprops=dict(arrowstyle="->", color="#16A34A", lw=1.3))
    ax.annotate(f"Single A or B\n($\\Delta G = -1.7$, {f_a*100:.1f}%)",
                xy=(dg_a, f_a), xytext=(-3.20, 0.62),
                fontsize=9.4, fontweight="bold", color="#92400E", ha="center",
                arrowprops=dict(arrowstyle="->", color="#D97706", lw=1.3))
    ax.annotate(f"Double A+B\n($\\Delta G = +0.6$, {f_ab*100:.1f}%)",
                xy=(dg_ab, f_ab), xytext=(2.65, 0.35),
                fontsize=9.4, fontweight="bold", color="#991B1B", ha="center",
                arrowprops=dict(arrowstyle="->", color="#DC2626", lw=1.3))
    ax.text(dg_ab + 0.20, f_add_pred + 0.02, "Additive expectation", fontsize=8.8, color="#475569")

    ax.set_xlim(-6.5, 4.5)
    ax.set_ylim(-0.04, 1.13)
    ax.set_xlabel(r"Folding Free Energy $\Delta G_{\mathrm{fold}}$ (kcal/mol)  [more negative = more stable]")
    ax.set_ylabel(r"Fraction Folded & Functional $f(\Delta G)$")
    ax.set_title("Marginal Stability & the Global Epistasis Folding Cliff")
    ax.legend(loc="lower left", bbox_to_anchor=(0.01, 0.25), frameon=True, framealpha=0.95, fontsize=9.3)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="y", color="#E2E8F0", lw=0.7)

    plt.tight_layout()
    plt.savefig(os.path.join(OUT_DIR, "part1_global_epistasis_cliff.png"), dpi=220)
    plt.close(fig)


def plot_direct_vs_indirect_coevolution():
    """Single-panel conceptual + quantitative comparison of Direct 3D contacts vs Transitive Ghosts."""
    fig, ax = plt.subplots(figsize=(8.6, 4.7), dpi=220)
    ax.set_xlim(0, 10.4)
    ax.set_ylim(0, 6.2)
    ax.axis("off")

    ax.text(5.2, 5.92, "Direct 3D Spatial Coupling vs. Transitive Indirect Correlation",
            ha="center", va="center", fontsize=13.0, fontweight="bold", color="#0F172A")

    # Left card: 3-residue contact triad
    card_l = FancyBboxPatch((0.20, 0.40), 4.55, 5.10, boxstyle="round,pad=0.14",
                            facecolor="#F8FAFC", edgecolor="#CBD5E1", lw=1.3)
    ax.add_patch(card_l)
    ax.text(2.48, 5.20, "3D Protein Contact Geometry", ha="center", va="center",
            fontsize=11.3, fontweight="bold", color="#1E293B")

    p1 = (1.10, 2.95)
    p2 = (2.48, 4.35)
    p3 = (3.86, 2.95)

    ax.plot([p1[0], p2[0]], [p1[1], p2[1]], color="#16A34A", lw=4.0, zorder=2)
    ax.plot([p2[0], p3[0]], [p2[1], p3[1]], color="#16A34A", lw=4.0, zorder=2)
    ax.plot([p1[0], p3[0]], [p1[1], p3[1]], color="#DC2626", lw=2.6, ls="--", zorder=2)

    for (x, y), lbl, col in [(p1, "Site 1\n(i)", "#2563EB"),
                             (p2, "Site 2\n(k)", "#7C3AED"),
                             (p3, "Site 3\n(j)", "#2563EB")]:
        c = Circle((x, y), 0.46, facecolor=col, edgecolor="white", lw=2.2, zorder=4)
        ax.add_patch(c)
        ax.text(x, y, lbl, ha="center", va="center", fontsize=9.5, fontweight="bold", color="white", zorder=5)

    ax.text(1.38, 3.92, "Direct\n< 8 Å", ha="center", va="center", fontsize=9.0,
            fontweight="bold", color="#15803D",
            bbox=dict(boxstyle="round,pad=0.2", fc="#DCFCE7", ec="#86EFAC"))
    ax.text(3.58, 3.92, "Direct\n< 8 Å", ha="center", va="center", fontsize=9.0,
            fontweight="bold", color="#15803D",
            bbox=dict(boxstyle="round,pad=0.2", fc="#DCFCE7", ec="#86EFAC"))

    # Place red ghost callout cleanly BELOW the circles with upward arrow to dashed line
    ax.annotate("Indirect Ghost (> 14 Å)\nNo physical contact!",
                xy=(2.48, 2.90), xytext=(2.48, 1.98), ha="center", va="center",
                fontsize=9.0, fontweight="bold", color="#B91C1C",
                bbox=dict(boxstyle="round,pad=0.25", fc="#FEE2E2", ec="#FCA5A5"),
                arrowprops=dict(arrowstyle="->", color="#DC2626", lw=1.5))

    ax.text(2.48, 0.98,
            "Because 1 ↔ 2 and 2 ↔ 3 co-evolve,\n"
            "sites 1 and 3 correlate in an MSA\n"
            "even though they never touch in 3D!",
            ha="center", va="center", fontsize=9.1, color="#334155")

    # Right card: Horizontal grouped bar comparison
    card_r = FancyBboxPatch((5.05, 0.40), 5.15, 5.10, boxstyle="round,pad=0.14",
                            facecolor="#F8FAFC", edgecolor="#CBD5E1", lw=1.3)
    ax.add_patch(card_r)
    ax.text(7.62, 5.20, "Inferred Pair Coupling Score", ha="center", va="center",
            fontsize=11.3, fontweight="bold", color="#1E293B")

    # Clean well-spaced legend at top of right card
    ax.add_patch(Rectangle((5.28, 4.68), 0.26, 0.18, facecolor="#F59E0B", edgecolor="none"))
    ax.text(5.60, 4.77, "Local Mutual Info (MI)", va="center", fontsize=8.5, color="#334155", fontweight="bold")
    ax.add_patch(Rectangle((7.78, 4.68), 0.26, 0.18, facecolor="#7C3AED", edgecolor="none"))
    ax.text(8.10, 4.77, "Global Potts / Attn", va="center", fontsize=8.5, color="#334155", fontweight="bold")

    x_base = 6.72
    x_span = 2.85
    rows = [
        ("Pair (1, 2)\nTrue Contact", 0.92, 0.94, 4.08),
        ("Pair (2, 3)\nTrue Contact", 0.89, 0.91, 2.80),
        ("Pair (1, 3)\nIndirect Ghost", 0.68, 0.07, 1.52),
    ]

    ax.plot([x_base, x_base], [1.02, 4.52], color="#64748B", lw=1.1)
    for lbl, mi_v, global_v, yc in rows:
        ax.text(x_base - 0.12, yc, lbl, ha="right", va="center", fontsize=8.9,
                fontweight="bold", color="#0F172A")
        ax.add_patch(Rectangle((x_base, yc + 0.04), x_span * mi_v, 0.28,
                               facecolor="#F59E0B", alpha=0.90))
        ax.text(x_base + x_span * mi_v + 0.07, yc + 0.18, f"{mi_v:.2f}",
                va="center", fontsize=8.6, color="#B45309", fontweight="bold")
        ax.add_patch(Rectangle((x_base, yc - 0.30), x_span * global_v, 0.28,
                               facecolor="#7C3AED", alpha=0.92))
        ax.text(x_base + x_span * global_v + 0.07, yc - 0.16, f"{global_v:.2f}",
                va="center", fontsize=8.6, color="#5B21B6", fontweight="bold")

    ax.annotate("False positive\neliminated!", xy=(x_base + x_span * 0.07 + 0.45, 1.36),
                xytext=(8.78, 0.82), ha="center", va="center",
                fontsize=8.7, fontweight="bold", color="#5B21B6",
                bbox=dict(boxstyle="round,pad=0.22", fc="#F5F3FF", ec="#C4B5FD"),
                arrowprops=dict(arrowstyle="->", color="#7C3AED", lw=1.3))

    plt.tight_layout()
    plt.savefig(os.path.join(OUT_DIR, "part1_direct_vs_indirect_coevolution.png"), dpi=220)
    plt.close(fig)


def plot_boltzmann_selection_landscape():
    """Mutation-selection Boltzmann equilibrium across buried core vs surface loops."""
    rng = np.random.default_rng(42)

    ddg_surf = rng.normal(0.15, 0.65, 55)
    ll_surf = -1.15 * ddg_surf + rng.normal(0.0, 0.65, 55)

    ddg_semi = rng.normal(1.6, 1.0, 50)
    ll_semi = -1.15 * ddg_semi + rng.normal(-0.3, 0.85, 50)

    ddg_core = rng.normal(3.9, 1.25, 55)
    ll_core = -1.15 * ddg_core + rng.normal(-0.9, 1.05, 55)

    fig, ax = plt.subplots(figsize=(8.2, 4.7), dpi=220)

    ax.axhspan(-1.8, 3.2, color="#DCFCE7", alpha=0.35, zorder=0)
    ax.axhspan(-8.5, -1.8, color="#FEE2E2", alpha=0.35, zorder=0)
    ax.axhline(-1.8, color="#94A3B8", ls="--", lw=1.1, zorder=1)
    ax.axvline(0.0, color="#94A3B8", ls=":", lw=1.0, zorder=1)

    ax.scatter(ddg_surf, ll_surf, s=36, color="#16A34A", alpha=0.80, edgecolor="white", lw=0.5,
               label="Solvent-Exposed Loops (Tolerant)", zorder=3)
    ax.scatter(ddg_semi, ll_semi, s=36, color="#2563EB", alpha=0.80, edgecolor="white", lw=0.5,
               label="Secondary Structure / Boundary", zorder=3)
    ax.scatter(ddg_core, ll_core, s=38, color="#DC2626", alpha=0.82, edgecolor="white", lw=0.5,
               label="Buried Core & Active Site (Rigid)", zorder=3)

    x_line = np.linspace(-1.8, 6.8, 100)
    ax.plot(x_line, -1.25 * x_line - 0.15, color="#0F172A", lw=2.2, ls="-", zorder=4,
            label=r"Boltzmann scaling: $\log[P(\mathrm{mut})/P(\mathrm{wt})] \propto -\Delta\Delta G$")

    ax.text(6.65, 2.35, "Tolerated in Natural Homologs\n(Neutral / Near-Neutral Drift)",
            ha="right", va="top", fontsize=9.8, fontweight="bold", color="#166534")
    ax.text(-1.65, -7.8, "Purged by 3.8 Gyr Purifying Selection\n(Unfolded / Catalytically Dead)",
            ha="left", va="bottom", fontsize=9.8, fontweight="bold", color="#991B1B")

    ax.set_xlim(-2.0, 7.0)
    ax.set_ylim(-8.5, 3.0)
    ax.set_xlabel(r"Thermodynamic Destabilization $\Delta\Delta G_{\mathrm{fold}}$ (kcal/mol)  [positive = destabilizing]")
    ax.set_ylabel(r"Evolutionary Log-Odds $\log\,[P(\mathbf{x}^{\mathrm{mut}})\,/\,P(\mathbf{x}^{\mathrm{wt}})]$")
    ax.set_title("Mutation–Selection Balance Links Sequence Likelihood to Stability", fontsize=12.2)
    ax.legend(loc="lower left", bbox_to_anchor=(0.01, 0.18), frameon=True, framealpha=0.95, fontsize=9.2)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(color="#E2E8F0", lw=0.6)

    plt.tight_layout()
    plt.savefig(os.path.join(OUT_DIR, "part1_boltzmann_selection_landscape.png"), dpi=220)
    plt.close(fig)


def plot_epcr_poisson_load():
    """Poisson mutation load curves for error-prone PCR (Mn2+-relaxed Taq polymerase)."""
    lam = np.linspace(0.0, 5.2, 400)
    p0 = np.exp(-lam)
    p1 = lam * np.exp(-lam)
    p2plus = 1.0 - p0 - p1

    fig, ax = plt.subplots(figsize=(8.2, 4.6), dpi=220)

    ax.plot(lam, p0 * 100, color="#64748B", lw=2.5, ls="--", label="k = 0 (Unmutated Wild-Type)")
    ax.plot(lam, p1 * 100, color="#2563EB", lw=3.0, label="k = 1 (Single Mutants — max 36.8%)")
    ax.plot(lam, p2plus * 100, color="#7C3AED", lw=3.0, label="k ≥ 2 (Multi-Mutants — Epistasis)")

    ax.axvline(1.0, color="#2563EB", ls=":", lw=1.5)
    ax.scatter([1.0], [np.exp(-1.0) * 100], s=95, color="#2563EB", edgecolor="white", lw=1.6, zorder=5)
    ax.annotate("Singles Ceiling (λ = 1.0)\n36.8% singles, 36.8% WT,\n26.4% multi-mutants",
                xy=(1.0, 38.0), xytext=(1.15, 76.0),
                fontsize=9.3, fontweight="bold", color="#1D4ED8",
                bbox=dict(boxstyle="round,pad=0.3", fc="#EFF6FF", ec="#93C5FD"),
                arrowprops=dict(arrowstyle="->", color="#2563EB", lw=1.4))

    p2_37 = (1.0 - np.exp(-3.7) * (1.0 + 3.7)) * 100
    ax.axvline(3.7, color="#7C3AED", ls=":", lw=1.5)
    ax.scatter([3.7], [p2_37], s=95, color="#7C3AED", edgecolor="white", lw=1.6, zorder=5)
    ax.annotate(f"avGFP Epistasis Load (λ = 3.7)\n{p2_37:.1f}% multi-mutants (k ≥ 2)\nonly 2.5% WT, 9.1% singles",
                xy=(3.7, p2_37 - 1.5), xytext=(3.10, 56.0),
                fontsize=9.3, fontweight="bold", color="#5B21B6",
                bbox=dict(boxstyle="round,pad=0.3", fc="#F5F3FF", ec="#C4B5FD"),
                arrowprops=dict(arrowstyle="->", color="#7C3AED", lw=1.4))

    ax.set_xlim(0.0, 5.2)
    ax.set_ylim(0, 104)
    ax.set_xlabel(r"Mean Mutations per Gene Copy $\lambda$  (controlled by $[\mathrm{Mn}^{2+}]$ & PCR cycles)")
    ax.set_ylabel("Fraction of Library Variants (%)")
    ax.set_title(r"Error-Prone PCR Poisson Load: $P(k;\lambda) = e^{-\lambda}\lambda^k / k!$")
    ax.legend(loc="center right", bbox_to_anchor=(0.99, 0.25), frameon=True, framealpha=0.95, fontsize=9.4)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(color="#E2E8F0", lw=0.6)

    plt.tight_layout()
    plt.savefig(os.path.join(OUT_DIR, "part1_epcr_poisson_load.png"), dpi=220)
    plt.close(fig)


def plot_metagenomic_dark_matter():
    """Log-scale comparison of PDB experimental structures vs environmental metagenomic sequences."""
    labels = [
        "PDB Experimental\n3D Structures",
        "UniProtKB / Swiss-Prot\n(Curated Proteins)",
        "UniRef50 Clusters\n(50% Identity · ESM-2)",
        "UniRef90 / TrEMBL\n(Known Genomes)",
        "MGnify & BFD\n(Metagenomic Dark Matter)",
    ]
    values = [2.25e5, 5.7e5, 6.5e7, 2.5e8, 2.4e9]
    colors = ["#DC2626", "#D97706", "#2563EB", "#0891B2", "#16A34A"]
    val_txt = ["~225k", "~570k", "~65M", "~250M", ">2.4B"]

    fig, ax = plt.subplots(figsize=(8.4, 4.6), dpi=220)
    y = np.arange(len(labels))
    bars = ax.barh(y, values, height=0.56, color=colors, edgecolor="white", linewidth=1.2, zorder=3)

    ax.set_xscale("log")
    ax.set_xlim(5e4, 1.8e10)
    ax.set_ylim(-0.6, 4.6)
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=10.0, fontweight="bold", color="#1E293B")

    for bar, txt, col in zip(bars, val_txt, colors):
        ax.text(bar.get_width() * 1.25, bar.get_y() + bar.get_height() / 2.0,
                txt, va="center", ha="left", fontsize=10.3, fontweight="bold", color=col)

    # Clean non-overlapping gap arrow in open space below ~225k label & above x-axis, or on y=0.0 starting right of ~225k
    ax.annotate("", xy=(2.4e9, -0.36), xytext=(2.25e5, -0.36),
                arrowprops=dict(arrowstyle="<->", color="#7C3AED", lw=2.2))
    ax.plot([2.25e5, 2.25e5], [-0.42, -0.28], color="#7C3AED", lw=1.8)
    ax.plot([2.4e9, 2.4e9], [-0.42, 3.72], color="#7C3AED", lw=1.1, ls=":")

    ax.text(7.5e7, 0.45, "> 10,000× Sequence-to-Structure Gap\n(>99% of Earth's microbes unculturable)",
            ha="center", va="center", fontsize=9.6, fontweight="bold", color="#5B21B6",
            bbox=dict(boxstyle="round,pad=0.32", fc="#F5F3FF", ec="#C4B5FD"))

    ax.set_xlabel("Database Entries (Log₁₀ Scale)")
    fig.suptitle("Microbial Dark Matter: Metagenomes Dwarf Experimental Structures",
                 fontsize=12.4, fontweight="bold", color="#0F172A", y=0.96)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="x", which="major", color="#E2E8F0", lw=0.8, zorder=0)

    plt.tight_layout(rect=[0, 0, 1, 0.93])
    plt.savefig(os.path.join(OUT_DIR, "part1_metagenomic_dark_matter.png"), dpi=220)
    plt.close(fig)


if __name__ == "__main__":
    plot_global_epistasis_cliff()
    plot_direct_vs_indirect_coevolution()
    plot_boltzmann_selection_landscape()
    plot_epcr_poisson_load()
    plot_metagenomic_dark_matter()
    print("Regenerated all 5 Lecture 8 Part 1 standalone figures cleanly!")
