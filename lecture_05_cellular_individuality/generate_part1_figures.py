#!/usr/bin/env python3
"""
Generate standalone single-panel Part 1 biological mechanism figures for
Lecture 5: Cellular Individuality — Single-Cell Droplet Microfluidics.
All numerical anchors match Practice 5 (10x Genomics Human PBMC3k:
737,280 droplets -> 2,700 cells x 32,738 genes, 97.4% sparsity,
2.03% median MT-, 4.43% 3-MAD cutoff, 6.62% vs 2.15% ambient MT-).
"""
import os
import numpy as np
import matplotlib.pyplot as plt

OUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "images")
os.makedirs(OUT_DIR, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10.5,
    "axes.titlesize": 12,
    "axes.titleweight": "bold",
    "axes.labelsize": 10.5,
    "axes.edgecolor": "#cbd5e1",
    "axes.linewidth": 1.0,
    "xtick.color": "#334155",
    "ytick.color": "#334155",
    "text.color": "#0f172a",
    "figure.facecolor": "white",
    "axes.facecolor": "#ffffff",
})


def save_fig(fig, name):
    path = os.path.join(OUT_DIR, name)
    fig.savefig(path, dpi=220, bbox_inches="tight", pad_inches=0.14, facecolor="white")
    plt.close(fig)
    print(f"Saved {path}")


# -----------------------------------------------------------------------------
# 1. Cell Size & mRNA Budget Scaling across Human Lineages vs. 1 nL Droplet
# -----------------------------------------------------------------------------
def make_cell_size_rna_budget():
    fig, ax = plt.subplots(figsize=(6.8, 4.1))

    types = [
        "Platelet\n(2–3 μm · anucleate)",
        "Resting T / B Cell\n(6–8 μm · ~0.2 pL)",
        "NK Cell\n(8–10 μm · ~0.4 pL)",
        "Monocyte / DC\n(14–18 μm · ~2 pL)",
        "Plasma Cell / Macrophage\n(18–22 μm · ~4 pL)",
    ]
    mrna = [5e3, 60e3, 95e3, 210e3, 450e3]
    cols = ["#94a3b8", "#2563eb", "#0284c7", "#ea580c", "#7c3aed"]
    notes = [
        "~5k mRNAs  →  ~300–500 UMIs (EmptyDrops rescues!)",
        "~60k mRNAs  →  ~1.8–2.5k UMIs (PBMC3k bulk)",
        "~95k mRNAs  →  ~2.5–3.2k UMIs",
        "~210k mRNAs  →  ~4–7k UMIs (3–5× lymphocyte!)",
        "~450k+ mRNAs  →  >10k UMIs (Ig heavy-chain surge)",
    ]

    y = np.arange(len(types))
    bars = ax.barh(y, mrna, height=0.58, color=cols, alpha=0.88, edgecolor="#1e293b", linewidth=0.8)

    for bar, val, note, col in zip(bars, mrna, notes, cols):
        ax.text(val * 1.18, bar.get_y() + bar.get_height() / 2, note,
                va="center", ha="left", fontsize=8.4, fontweight="bold", color=col)

    ax.set_xscale("log")
    ax.set_xlim(2e3, 2.2e8)
    ax.set_ylim(-1.25, 4.6)
    ax.set_xticks([1e4, 1e5, 1e6])
    ax.set_xticklabels(["10⁴", "10⁵", "10⁶"])
    ax.set_yticks(y)
    ax.set_yticklabels(types, fontsize=8.8, fontweight="bold")
    ax.set_xlabel("Typical Cellular Poly(A)+ mRNA Molecules per Cell (log₁₀ scale)")
    ax.set_title("30× Cellular RNA Budget Scaling: Why CP10k & EmptyDrops Matter", pad=10)
    ax.grid(axis="x", linestyle="--", alpha=0.35, color="#94a3b8")
    ax.set_axisbelow(True)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    ax.text(
        0.99, 0.04,
        "1 nL oil droplet ≈ 500–5,000× cell volume\n→ Lysed mRNA dilutes 1,000× inside each GEM",
        transform=ax.transAxes, ha="right", va="bottom",
        fontsize=8.2, color="#334155",
        bbox=dict(boxstyle="round,pad=0.32", facecolor="#f8fafc", edgecolor="#cbd5e1"),
    )
    save_fig(fig, "part1_cell_size_rna_budget.png")


# -----------------------------------------------------------------------------
# 2. Zero-Fraction Physics in PBMC3k: Poisson Dropout vs. Biological Overdispersion
# -----------------------------------------------------------------------------
def make_zero_origin_decomposition():
    fig, ax = plt.subplots(figsize=(6.8, 4.1))

    mu = np.logspace(-3, 1.6, 400)
    p0_pois = np.exp(-mu)
    # Typical lineage-heterogeneous / bursty NB curve (alpha = 2.8)
    alpha_bio = 2.8
    p0_nb = (1.0 + alpha_bio * mu) ** (-1.0 / alpha_bio)

    ax.axvspan(1e-3, 0.1, color="#eff6ff", alpha=0.70, zorder=0)
    ax.axvspan(0.8, 40, color="#fff7ed", alpha=0.65, zorder=0)

    ax.plot(mu, p0_pois * 100, "--", color="#2563eb", linewidth=2.3,
            label=r"Pure Poisson dropout: $P(0) = e^{-\mu}$")
    ax.plot(mu, p0_nb * 100, "-", color="#ea580c", linewidth=2.6,
            label=r"Bursting / lineage mixture (NB): $(1+\alpha\mu)^{-1/\alpha}$")

    # Landmark PBMC3k gene regimes
    markers = [
        ("CD4 (low copy)", 0.06, 94.5, "#1d4ed8", (-6, -20)),
        ("MS4A1 (B cell)", 0.85, 87.5, "#dc2626", (-72, 10)),
        ("NKG7 (NK/CD8)",  2.2,  73.0, "#dc2626", (10, 4)),
        ("LYZ (Monocyte)", 4.8,  58.0, "#dc2626", (10, 4)),
        ("RPL13 (ubiq.)",  8.5,   3.0, "#15803d", (-24, 18)),
    ]
    for lbl, gx, gy, col, (dx, dy) in markers:
        ax.scatter([gx], [gy], color=col, s=58, edgecolor="white", linewidth=1.0, zorder=5)
        ax.annotate(lbl, xy=(gx, gy), xytext=(dx, dy), textcoords="offset points",
                    fontsize=8.3, fontweight="bold", color=col,
                    arrowprops=dict(arrowstyle="-", color=col, lw=0.9))

    ax.text(0.011, 44, "μ < 0.1:\nTechnical Poisson\nRT dropout dominates",
            ha="center", va="center", fontsize=8.3, fontweight="bold", color="#1d4ed8")
    ax.text(35.0, 93, "μ ≥ 1 (Var/μ = 3.78):\nLineage silence & bursting\ncreate excess zeros!",
            ha="right", va="center", fontsize=8.0, fontweight="bold", color="#c2410c",
            bbox=dict(boxstyle="round,pad=0.28", facecolor="#fff7ed", edgecolor="#fdba74"))

    ax.set_xscale("log")
    ax.set_xlim(1e-3, 40)
    ax.set_ylim(-4, 106)
    ax.set_xlabel("Mean Gene UMI Count across PBMC3k Cells  μ  (log₁₀ scale)")
    ax.set_ylabel("Fraction of Exact Zeros across Cells (%)")
    ax.set_title("Origin of PBMC3k 97.4% Sparsity: Shot Noise vs. Cell-Type Silence", pad=10)
    ax.grid(True, which="major", linestyle="--", alpha=0.3, color="#94a3b8")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(loc="lower left", frameon=True, facecolor="white", edgecolor="#cbd5e1", fontsize=8.4)
    save_fig(fig, "part1_zero_origin_decomposition.png")


# -----------------------------------------------------------------------------
# 3. Quantitative Apoptotic MT- Leakage Mass Balance & Tissue Baselines
# -----------------------------------------------------------------------------
def make_mt_leakage_and_tissues():
    fig, ax = plt.subplots(figsize=(6.8, 4.1))

    L = np.linspace(0, 0.992, 400)
    f0 = 0.0203  # Exact PBMC3k median MT-% (2.03%)
    f_mt = (f0 / (f0 + (1.0 - f0) * (1.0 - L))) * 100.0

    # Tissue baseline comparison curves (dashed subtle)
    for f_tis, col, lbl, lx in [(0.06, "#16a34a", "Liver intact (6%)", 35), (0.15, "#7c3aed", "Heart intact (15%)", 22)]:
        y_t = (f_tis / (f_tis + (1.0 - f_tis) * (1.0 - L))) * 100.0
        ax.plot(L * 100, y_t, ":", color=col, linewidth=1.7, alpha=0.85)
        ax.scatter([0], [f_tis * 100], color=col, s=42, zorder=5)
        ax.text(2.2, f_tis * 100 + 2.2, lbl, fontsize=8.2, fontweight="bold", color=col)

    # Main PBMC3k curve
    ax.plot(L * 100, f_mt, "-", color="#dc2626", linewidth=2.8, label="PBMC3k leakage law (f₀ = 2.03%)")

    # Key PBMC3k points
    # 1. Intact (L=0, 2.03%)
    ax.scatter([0], [2.03], color="#2563eb", s=55, zorder=6)
    ax.text(2.5, -2.3, "Intact PBMC (2.03%)", fontsize=8.3, fontweight="bold", color="#1d4ed8", va="center")

    # 2. 3-MAD threshold (4.43% -> solve L)
    f_mad = 0.0443
    L_mad = 1.0 - (f0 * (1 - f_mad)) / (f_mad * (1 - f0))
    ax.axhline(4.43, color="#d97706", linestyle="--", linewidth=1.4)
    ax.scatter([L_mad * 100], [4.43], color="#d97706", s=60, edgecolor="white", zorder=6)
    ax.annotate("PBMC3k 3-MAD = 4.43%\n(55% cyto lost · flags 95 cells)",
                xy=(L_mad * 100, 4.43), xytext=(12, 39),
                arrowprops=dict(arrowstyle="->", color="#b45309", lw=1.2),
                fontsize=8.2, fontweight="bold", color="#92400e")

    # 3. 50% apoptotic husk
    L_50 = 1.0 - (f0 / (1.0 - f0))
    ax.scatter([L_50 * 100], [50.0], color="#dc2626", s=68, edgecolor="white", zorder=6)
    ax.annotate("50% MT- Husk\n98% cytoplasmic mRNA leaked!",
                xy=(L_50 * 100, 50.0), xytext=(38, 63),
                arrowprops=dict(arrowstyle="->", color="#991b1b", lw=1.3),
                fontsize=8.4, fontweight="bold", color="#991b1b")

    ax.set_xlim(-2, 102)
    ax.set_ylim(-5.5, 84)
    ax.set_xlabel("Fraction of Cytoplasmic mRNA Lost via Membrane Perforation  L (%)")
    ax.set_ylabel("Observed Mitochondrial Fraction  MT-%")
    ax.set_title("Size-Asymmetric Leakage Mass Balance & Organ Baselines", pad=10)
    ax.grid(True, linestyle="--", alpha=0.3, color="#94a3b8")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.text(
        0.02, 0.96,
        "Fixed 5% cutoff amputates healthy\nliver/kidney/heart cells → use MAD!",
        transform=ax.transAxes, ha="left", va="top",
        fontsize=8.2, color="#4c1d95", fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.3", facecolor="#f5f3ff", edgecolor="#c4b5fd"),
    )
    save_fig(fig, "part1_mt_leakage_and_tissues.png")


# -----------------------------------------------------------------------------
# 4. Ficoll-Paque (1.077 g/mL) Density Cutoff & PBMC3k Lineage Composition
# -----------------------------------------------------------------------------
def make_ficoll_pbmc_composition():
    fig, ax = plt.subplots(figsize=(6.8, 4.1))

    items = [
        ("Erythrocytes (RBCs)\n1.095 g/mL",       45.0, "#cbd5e1", "#64748b", "Pelleted below Ficoll (removed)"),
        ("Granulocytes / Neutrophils\n1.080 g/mL",55.0, "#e2e8f0", "#64748b", "Pelleted below Ficoll (absent in PBMC3k!)"),
        ("DCs & Platelets\n~1.065 g/mL",           3.0, "#a855f7", "#6b21a8", "1–3%  (FCER1A, PPBP · small UMI tail)"),
        ("NK Cells\n~1.070 g/mL",                 10.0, "#0284c7", "#0369a1", "5–15%  (NKG7, GNLY, GZMB)"),
        ("B Cells\n~1.070 g/mL",                  12.0, "#16a34a", "#15803d", "5–15%  (MS4A1, CD79A, CD19)"),
        ("Monocytes (CD14+/16+)\n~1.068 g/mL",    18.0, "#ea580c", "#c2410c", "10–25%  (CD14, LYZ, FTL · 3–5× RNA)"),
        ("T Cells (CD4+/CD8+)\n~1.071 g/mL",      57.0, "#2563eb", "#1d4ed8", "50–70%  (CD3D, IL7R, CD8A)"),
    ]

    y = np.arange(len(items))
    vals = [x[1] for x in items]
    cols = [x[2] for x in items]
    edges = [x[3] for x in items]

    # Shade PBMC vs Pelleted zones
    ax.axhspan(-0.5, 1.5, color="#f1f5f9", alpha=0.85, zorder=0)
    ax.axhspan(1.5, 6.5, color="#eff6ff", alpha=0.45, zorder=0)
    ax.axhline(1.5, color="#dc2626", linestyle="--", linewidth=1.8, zorder=3)
    ax.text(124, 1.56, "Ficoll-Paque cutoff = 1.077 g/mL  ▲ PBMC Buffy Coat",
            ha="right", va="bottom", fontsize=8.4, fontweight="bold", color="#b91c1c")

    bars = ax.barh(y, vals, height=0.58, color=cols, edgecolor=edges, linewidth=1.1, alpha=0.90, zorder=2)
    for bar, (_, val, _, ecol, note) in zip(bars, items):
        ax.text(val + 1.8, bar.get_y() + bar.get_height() / 2, note,
                va="center", ha="left", fontsize=8.2, fontweight="bold", color=ecol)

    ax.set_yticks(y)
    ax.set_yticklabels([x[0] for x in items], fontsize=8.4, fontweight="bold")
    ax.set_xlim(0, 126)
    ax.set_xticks([0, 20, 40, 60])
    ax.set_xlabel("Approximate Relative Abundance within Fraction (%)")
    ax.set_title("Ficoll-Paque (1.077 g/mL) Density Separation of Human PBMC3k", pad=10)
    ax.grid(axis="x", linestyle="--", alpha=0.3, color="#94a3b8")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    save_fig(fig, "part1_ficoll_pbmc_composition.png")


# -----------------------------------------------------------------------------
# 5. Functional Transcriptome Classes & Ambient Soup Enrichment (Spoiler-Free)
# -----------------------------------------------------------------------------
def make_pbmc3k_top_drivers():
    fig, ax = plt.subplots(figsize=(6.8, 4.1))

    # Functional classes dominating PBMC cellular UMIs vs. ambient soup (no single-gene #1 spoiler!)
    classes = [
        ("Mitochondrial OXPHOS\n(13 MT- genes)",       2.15, "#dc2626", "2.15% in cells  ·  6.62% in empty droplets (3× soup!)"),
        ("Nuclear Structural\nlncRNAs (A-rich tracts)", 4.20, "#7c3aed", "~4%  ·  Internal A-tracts aggressively prime oligo-dT"),
        ("Myeloid Iron & Lysis\n(FTL, FTH1, LYZ)",      4.80, "#ea580c", "~5%  ·  Phagocytic monocyte cytoplasmic load"),
        ("Cytoskeletal Buffers\n(TMSB4X, ACTB)",        5.40, "#16a34a", "~5%  ·  Actin polymerization & motility pool"),
        ("MHC-I & Immune\n(B2M, HLA-A/B/C)",            6.60, "#2563eb", "~7%  ·  Ubiquitous surface presentation (Hashing!)"),
        ("Ribosomal Machinery\n(~80 RPL/RPS genes)",   28.50, "#0284c7", "~28%  ·  Dominant translation-core UMI budget"),
    ]
    y = np.arange(len(classes))
    pcts = [c[1] for c in classes]
    cols = [c[2] for c in classes]

    bars = ax.barh(y, pcts, height=0.58, color=cols, alpha=0.88, edgecolor="#1e293b", linewidth=0.8)
    for bar, (_, pct, col, role) in zip(bars, classes):
        ax.text(pct + 0.7, bar.get_y() + bar.get_height() / 2,
                role, va="center", ha="left",
                fontsize=7.9, fontweight="bold", color=col)

    ax.set_yticks(y)
    ax.set_yticklabels([c[0] for c in classes], fontsize=8.4, fontweight="bold")
    ax.set_xlim(0, 74)
    ax.set_ylim(-1.45, 5.65)
    ax.set_xticks([0, 10, 20, 30])
    ax.set_xlabel("Approximate Share of Total Cellular PBMC UMIs (%)")
    ax.set_title("Dominant PBMC Transcriptome Classes & Ambient Soup Skew", pad=10)
    ax.grid(axis="x", linestyle="--", alpha=0.3, color="#94a3b8")
    ax.set_axisbelow(True)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    ax.text(
        0.99, 0.04,
        "Empty droplets (ambient soup): 6.62% MT- vs. 2.15% in cells (3×)\nUltra-abundant single transcripts drive short-UMI birthday collisions",
        transform=ax.transAxes, ha="right", va="bottom",
        fontsize=7.8, color="#334155",
        bbox=dict(boxstyle="round,pad=0.30", facecolor="#f8fafc", edgecolor="#cbd5e1"),
    )
    save_fig(fig, "part1_pbmc3k_top_drivers.png")


if __name__ == "__main__":
    make_cell_size_rna_budget()
    make_zero_origin_decomposition()
    make_mt_leakage_and_tissues()
    make_ficoll_pbmc_composition()
    make_pbmc3k_top_drivers()
    print("All 5 Lecture 5 Part 1 standalone plots generated.")
