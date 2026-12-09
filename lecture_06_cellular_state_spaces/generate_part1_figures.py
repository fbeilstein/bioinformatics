#!/usr/bin/env python3
"""
Generate standalone single-panel Part 1 biological mechanism figures for
Lecture 6: Cellular State Spaces (Manifolds, Clustering, Trajectories & Spatial).
All numerical anchors match Practice 6 (PBMC3k 8 lineages, ~1,800 HVGs, 40D PCA,
CD14 -> FCGR3A monocyte DPT, Platelets Mystery Cluster) and Part 2 organ/spatial specs.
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
# 1. Why 20,000 Genes Collapse onto 40D PCA: Coherent TF Regulons vs. Noise Bulk
# -----------------------------------------------------------------------------
def make_regulon_manifold_geometry():
    fig, ax = plt.subplots(figsize=(6.8, 4.1))

    k = np.arange(1, 51)
    # Realistic PBMC3k-like spike eigenvalues + Marchenko-Pastur noise floor
    noise_edge = 1.65
    var = noise_edge * (1.0 - 0.008 * k) + np.array([
        28.0, 19.5, 13.8, 9.2, 6.4, 4.5, 3.3, 2.5, 1.9, 1.45,
        1.10, 0.85, 0.65, 0.50, 0.38, 0.28, 0.21, 0.16, 0.12, 0.09,
    ] + [0.06 * np.exp(-0.12 * i) for i in range(30)])

    ax.axvspan(0.5, 15.5, color="#eff6ff", alpha=0.65, zorder=0)
    ax.axvspan(15.5, 40.5, color="#f0fdf4", alpha=0.55, zorder=0)
    ax.axvspan(40.5, 51, color="#f8fafc", alpha=0.90, zorder=0)

    ax.axhline(noise_edge, color="#dc2626", linestyle="--", linewidth=1.7,
               label="Marchenko–Pastur isotropic noise ceiling")
    ax.plot(k, var, "-o", color="#2563eb", markersize=4.2, linewidth=2.2,
            label="Co-regulated TF regulon eigenvalues (PCA)")

    # Annotate top biological regulon PCs
    ax.annotate("PC1–PC5: Major lineage regulons\n(Myeloid PU.1, B PAX5, T/NK TBX21)",
                xy=(2, var[1]), xytext=(9.0, 15.8),
                arrowprops=dict(arrowstyle="->", color="#1d4ed8", lw=1.2),
                fontsize=8.4, fontweight="bold", color="#1d4ed8")
    ax.annotate("PC6–PC40: Subtypes,\ncell cycle & rare DCs/Platelets",
                xy=(22, var[21]), xytext=(19.5, 6.6),
                arrowprops=dict(arrowstyle="->", color="#15803d", lw=1.2),
                fontsize=8.3, fontweight="bold", color="#15803d")

    ax.axvline(40, color="#0f172a", linestyle="-.", linewidth=1.4)
    ax.text(39.0, 11.2, "Practice 6 cutoff\nn_pcs = 40", ha="right", va="center",
            fontsize=8.3, fontweight="bold", color="#0f172a",
            bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor="#94a3b8"))

    ax.set_yscale("log")
    ax.set_xlim(0.5, 51)
    ax.set_ylim(0.8, 58)
    ax.set_xlabel("Principal Component Index (from ~1,800 Scaled HVGs)")
    ax.set_ylabel("Eigenvalue / Variance per PC (log scale)")
    ax.set_title("TF Regulon Covariance Collapses ℝ²⁰⁰⁰⁰ onto a Low-D Manifold", pad=10)
    ax.grid(True, linestyle="--", alpha=0.3, color="#94a3b8")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(loc="upper right", frameon=True, facecolor="white", edgecolor="#cbd5e1", fontsize=8.3)
    save_fig(fig, "part1_regulon_manifold_geometry.png")


# -----------------------------------------------------------------------------
# 2. The 8 PBMC3k Immune Lineages & Homework Task 5 Mystery Cluster
# -----------------------------------------------------------------------------
def make_pbmc3k_lineage_markers():
    fig, ax = plt.subplots(figsize=(6.8, 4.2))

    lineages = [
        ("Platelets (Megakaryo.)", 0.5, "#dc2626", "0.5% · PPBP, PF4  ★ Mystery Cluster (HW5!)"),
        ("Dendritic Cells (cDC)",  1.2, "#9333ea", "1.2% · FCER1A, CST3, CLEC10A"),
        ("NK Cells",               6.0, "#0284c7", "6.0% · GNLY, NKG7, KLRD1 (PAGA↔CD8)"),
        ("FCGR3A+ Mono (CD16+)",   6.2, "#f97316", "6.2% · FCGR3A, MS4A7, LST1 (Non-classical)"),
        ("CD8+ Cytotoxic T",      11.0, "#0ea5e9", "11% · CD8A, CD8B, GZMK (PAGA↔CD4/NK)"),
        ("B Cells",               13.0, "#16a34a", "13% · MS4A1 (CD20), CD79A (Isolated island)"),
        ("CD14+ Mono (Classical)",18.1, "#ea580c", "18% · CD14, LYZ, S100A8/A9 (DPT root)"),
        ("CD4+ Helper T",         44.0, "#2563eb", "44% · IL7R, CCR7, LDHB (Naive + Memory)"),
    ]
    y = np.arange(len(lineages))
    pcts = [x[1] for x in lineages]
    cols = [x[2] for x in lineages]

    bars = ax.barh(y, pcts, height=0.60, color=cols, alpha=0.88, edgecolor="#1e293b", linewidth=0.8)
    for bar, (_, pct, col, note) in zip(bars, lineages):
        ax.text(pct + 1.1, bar.get_y() + bar.get_height() / 2, note,
                va="center", ha="left", fontsize=8.1, fontweight="bold", color=col)

    ax.set_yticks(y)
    ax.set_yticklabels([x[0] for x in lineages], fontsize=8.6, fontweight="bold")
    ax.set_xlim(0, 108)
    ax.set_xticks([0, 10, 20, 30, 40, 50])
    ax.set_xlabel("Approximate Share of QC-Filtered PBMC3k Cells (%)")
    ax.set_title("PBMC3k 8-Lineage Immune Atlas & Canonical Wilcoxon Markers", pad=10)
    ax.grid(axis="x", linestyle="--", alpha=0.3, color="#94a3b8")
    ax.set_axisbelow(True)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    save_fig(fig, "part1_pbmc3k_lineage_markers.png")


# -----------------------------------------------------------------------------
# 3. Continuous In-Blood Monocyte Maturation (CD14+ -> FCGR3A+ DPT)
# -----------------------------------------------------------------------------
def make_monocyte_maturation_switch():
    fig, ax = plt.subplots(figsize=(6.8, 4.0))

    dpt = np.linspace(0, 1, 250)
    # Smooth sigmoidal expression kinetics matching Practice 6 Part 10 monocyte DPT
    cd14   = 2.6 / (1 + np.exp(8.5 * (dpt - 0.52))) + 0.30
    lyz    = 3.4 / (1 + np.exp(6.5 * (dpt - 0.60))) + 1.25
    fcgr3a = 2.9 / (1 + np.exp(-9.0 * (dpt - 0.55))) + 0.15
    ms4a7  = 2.3 / (1 + np.exp(-7.5 * (dpt - 0.48))) + 0.35

    ax.axvspan(0.0, 0.35, color="#eff6ff", alpha=0.55, zorder=0)
    ax.axvspan(0.35, 0.68, color="#fefce8", alpha=0.65, zorder=0)
    ax.axvspan(0.68, 1.0, color="#fff7ed", alpha=0.60, zorder=0)

    ax.plot(dpt, lyz,    "-",  color="#0284c7", linewidth=2.4, label="LYZ (Classical phagocytic)")
    ax.plot(dpt, cd14,   "--", color="#2563eb", linewidth=2.4, label="CD14 (LPS co-receptor)")
    ax.plot(dpt, fcgr3a, "-",  color="#dc2626", linewidth=2.6, label="FCGR3A / CD16 (Non-classical)")
    ax.plot(dpt, ms4a7,  "--", color="#ea580c", linewidth=2.4, label="MS4A7 (Patrolling maturation)")

    ax.text(0.175, 5.28, "Classical\n(CD14++ CD16−)", ha="center", va="top",
            fontsize=8.4, fontweight="bold", color="#1d4ed8")
    ax.text(0.515, 5.28, "Intermediate\n(Transition)", ha="center", va="top",
            fontsize=8.4, fontweight="bold", color="#a16207")
    ax.text(0.840, 5.28, "Non-Classical\n(CD14+ CD16++)", ha="center", va="top",
            fontsize=8.4, fontweight="bold", color="#c2410c")

    ax.set_xlim(0, 1)
    ax.set_ylim(-0.78, 5.48)
    ax.set_yticks([0, 1, 2, 3, 4, 5])
    ax.set_xlabel("Diffusion Pseudotime (DPT) along PBMC3k Monocyte Manifold")
    ax.set_ylabel("Smoothed log1p Expression (CP10k)")
    ax.set_title("Live In-Blood Maturation: Classical → Non-Classical Monocytes", pad=10)
    ax.grid(True, linestyle="--", alpha=0.3, color="#94a3b8")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(loc="lower center", bbox_to_anchor=(0.50, 0.02), ncol=2, frameon=True,
              facecolor="white", edgecolor="#cbd5e1", fontsize=8.0)
    save_fig(fig, "part1_monocyte_maturation_switch.png")


# -----------------------------------------------------------------------------
# 4. Co-Transcriptional Splicing ODE Phase Portrait (RNA Velocity)
# -----------------------------------------------------------------------------
def make_splicing_velocity_4su():
    fig, ax = plt.subplots(figsize=(6.8, 4.1))

    # Exact analytical splicing ODE: du/dt = alpha - beta*u, ds/dt = beta*u - gamma*s
    beta, gamma = 1.0, 0.55
    alpha_on = 1.0
    u_ss = alpha_on / beta
    s_ss = alpha_on / gamma

    t = np.linspace(0, 8.5, 300)
    # Induction from (0, 0)
    u_up = u_ss * (1 - np.exp(-beta * t))
    s_up = s_ss * (1 - (beta * np.exp(-gamma * t) - gamma * np.exp(-beta * t)) / (beta - gamma))
    # Repression from (u_ss, s_ss) with alpha = 0
    u_dn = u_ss * np.exp(-beta * t)
    s_dn = s_ss * (beta * np.exp(-gamma * t) - gamma * np.exp(-beta * t)) / (beta - gamma)

    # Steady-state diagonal u = (gamma/beta)*s
    s_line = np.linspace(0, s_ss * 1.08, 100)
    ax.plot(s_line, (gamma / beta) * s_line, "--", color="#475569", linewidth=1.7,
            label=r"Steady-state line: $u = (\gamma/\beta)\,s$  ($\dot{s}=0$)")

    ax.fill_between(s_up, (gamma / beta) * s_up, u_up, color="#fef2f2", alpha=0.75, zorder=0)
    ax.fill_between(s_dn, u_dn, (gamma / beta) * s_dn, color="#eff6ff", alpha=0.75, zorder=0)

    ax.plot(s_up, u_up, "-", color="#dc2626", linewidth=2.8, label=r"Induction ($\alpha > 0$, velocity $\dot{s} > 0$)")
    ax.plot(s_dn, u_dn, "-", color="#2563eb", linewidth=2.8, label=r"Repression ($\alpha = 0$, velocity $\dot{s} < 0$)")

    # Clockwise directional arrows along both arcs
    for idx, col, arr_u, arr_s in [(24, "#dc2626", u_up, s_up), (55, "#dc2626", u_up, s_up),
                                    (20, "#2563eb", u_dn, s_dn), (52, "#2563eb", u_dn, s_dn)]:
        ax.annotate("", xy=(arr_s[idx+4], arr_u[idx+4]), xytext=(arr_s[idx], arr_u[idx]),
                    arrowprops=dict(arrowstyle="->", color=col, lw=2.3, mutation_scale=16))

    ax.scatter([0, s_ss], [0, u_ss], color="#0f172a", s=65, zorder=6)
    ax.text(0.05, 0.14, "OFF state\n(0, 0)", fontsize=8.3, fontweight="bold", color="#0f172a")
    ax.text(s_ss - 0.06, u_ss + 0.05, "ON steady state\n(α/γ, α/β)", ha="right",
            fontsize=8.4, fontweight="bold", color="#0f172a")

    ax.text(0.68, 0.62, "Induction (+v):\nUnspliced u leads s!", ha="center", fontsize=8.6, fontweight="bold", color="#b91c1c")
    ax.text(1.26, 0.44, "Repression (−v):\nu drops before s!", ha="center", fontsize=8.6, fontweight="bold", color="#1d4ed8")

    ax.set_xlim(-0.08, s_ss * 1.12)
    ax.set_ylim(-0.08, u_ss * 1.18)
    ax.set_xlabel("Mature Spliced mRNA  s(t)  (exonic reads)")
    ax.set_ylabel("Nascent Unspliced Pre-mRNA  u(t)  (intronic)")
    ax.set_title("Splicing-Lag Phase Portrait Breaks Static DPT Time Ambiguity", pad=10)
    ax.grid(True, linestyle="--", alpha=0.3, color="#94a3b8")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(loc="lower right", frameon=True, facecolor="white", edgecolor="#cbd5e1", fontsize=8.0)
    save_fig(fig, "part1_splicing_velocity_4su.png")


# -----------------------------------------------------------------------------
# 5. Solid-Organ Warm Dissociation Composition Skew vs. snRNA-seq / Fixed Cells
# -----------------------------------------------------------------------------
def make_organ_dissociation_bias():
    fig, ax = plt.subplots(figsize=(6.8, 4.1))

    cats = [
        "Fragile Parenchyma\n(Neurons / Cardiomyocytes)",
        "Epithelial / Endothelial\n(ECM-anchored)",
        "Resilient Stromal &\nImmune Cells (Fibroblasts)",
        "Dissociation-Stress IEG\nArtifact (FOS/JUN/HSP)",
    ]
    true_sn = [45, 28, 25, 2]
    warm_37 = [11, 20, 54, 15]

    y = np.arange(len(cats))[::-1]
    h = 0.34
    b1 = ax.barh(y + h/2, true_sn, height=h, color="#16a34a", alpha=0.88, edgecolor="#14532d",
                 label="snRNA-seq / PFA-Fixed (True tissue ratio)")
    b2 = ax.barh(y - h/2, warm_37, height=h, color="#dc2626", alpha=0.85, edgecolor="#7f1d1d",
                 label="37 °C Warm Protease Dissociation (Biased)")

    notes = [
        ("4× sheared / lost!", 11, "#b91c1c"),
        ("ECM-trapped", 20, "#991b1b"),
        ("2.2× over-represented!", 54, "#b91c1c"),
        ("Fake Leiden cluster!", 15, "#b91c1c"),
    ]
    for bar1, bar2, (txt, v2, col) in zip(b1, b2, notes):
        ax.text(bar1.get_width() + 1.0, bar1.get_y() + h/2, f"{int(bar1.get_width())}%",
                va="center", fontsize=8.3, fontweight="bold", color="#15803d")
        ax.text(v2 + 1.0, bar2.get_y() + h/2, f"{v2}%  ({txt})",
                va="center", fontsize=8.2, fontweight="bold", color=col)

    ax.set_yticks(y)
    ax.set_yticklabels(cats, fontsize=8.6, fontweight="bold")
    ax.set_xlim(0, 102)
    ax.set_ylim(-0.6, 3.65)
    ax.set_xticks([0, 20, 40, 60])
    ax.set_xlabel("Recovered Share of Captured Transcriptomes (%)")
    ax.set_title("Solid-Organ Dissociation Bias vs. Unbiased Nuclei & Fixed Cells", pad=30)
    ax.grid(axis="x", linestyle="--", alpha=0.3, color="#94a3b8")
    ax.set_axisbelow(True)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(loc="lower center", bbox_to_anchor=(0.48, 1.01), ncol=2, frameon=True,
              facecolor="white", edgecolor="#cbd5e1", fontsize=7.8)
    save_fig(fig, "part1_organ_dissociation_bias.png")


if __name__ == "__main__":
    make_regulon_manifold_geometry()
    make_pbmc3k_lineage_markers()
    make_monocyte_maturation_switch()
    make_splicing_velocity_4su()
    make_organ_dissociation_bias()
    print("All 5 Lecture 6 Part 1 standalone plots generated.")
