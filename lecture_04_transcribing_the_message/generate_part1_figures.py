#!/usr/bin/env python3
"""
Generate standalone single-panel Part 1 biological mechanism figures for
Lecture 4: Transcribing the Message — Bulk RNA-Seq Quantification.
All numerical anchors match Practice 4 (GSE135568 S. cerevisiae Heat Shock:
30 C WT vs 39 C 20 min HS, kallisto + PyDESeq2).
"""
import os
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches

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
# 1. Cellular RNA Mass Budget (Pol I / II / III & Poly(A) Capture Blindspots)
# -----------------------------------------------------------------------------
def make_rna_mass_budget():
    fig, ax = plt.subplots(figsize=(6.8, 4.1))

    classes = [
        "rRNA (28S, 18S, 5.8S)\nPol I  |  No poly(A)",
        "tRNA & 5S rRNA\nPol III  |  No poly(A)",
        "Protein-coding mRNA\nPol II  |  Poly(A)+ tail",
        "lncRNA, snRNA, snoRNA,\ncircRNA & Histone mRNA",
    ]
    pcts = [82.0, 14.0, 3.0, 1.0]
    colors = ["#94a3b8", "#cbd5e1", "#16a34a", "#f59e0b"]
    edges = ["#475569", "#64748b", "#15803d", "#b45309"]

    y = np.arange(len(classes))[::-1]
    bars = ax.barh(y, pcts, height=0.58, color=colors, edgecolor=edges, linewidth=1.3)

    annotations = [
        "~80–85% mass  →  MUST deplete or select out",
        "~10–15% mass  →  structural / heavily modified",
        "~1–5% mass  →  target of oligo-dT capture!",
        "~1% mass  →  histones & circRNAs lack poly(A)!",
    ]
    for bar, pct, note, col in zip(bars, pcts, annotations, edges):
        x_text = pct + 1.8
        ax.text(
            x_text, bar.get_y() + bar.get_height() / 2,
            note, va="center", ha="left", fontsize=9.3,
            fontweight="bold" if pct == 3.0 else "normal",
            color="#15803d" if pct == 3.0 else ("#92400e" if pct == 1.0 else "#334155"),
        )

    ax.set_yticks(y)
    ax.set_yticklabels(classes, fontsize=9.5, fontweight="bold")
    ax.set_xlim(0, 168)
    ax.set_ylim(-0.85, 3.6)
    ax.set_xticks([0, 20, 40, 60, 80, 100])
    ax.set_xlabel("Fraction of Total Cellular RNA Mass (%)")
    ax.set_title("Cellular RNA Mass Budget: The 1–5% mRNA Needle in the Haystack", pad=10)
    ax.grid(axis="x", linestyle="--", alpha=0.35, color="#94a3b8")
    ax.set_axisbelow(True)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    ax.text(
        0.99, 0.03,
        "Unenriched total RNA-seq wastes >95% of reads on rRNA/tRNA",
        transform=ax.transAxes, ha="right", va="bottom",
        fontsize=8.7, style="italic", color="#475569",
        bbox=dict(boxstyle="round,pad=0.32", facecolor="#f8fafc", edgecolor="#cbd5e1"),
    )
    save_fig(fig, "part1_rna_mass_budget.png")


# -----------------------------------------------------------------------------
# 2. Five-Order-of-Magnitude Dynamic Range in GSE135568 Yeast RNA-Seq
# -----------------------------------------------------------------------------
def make_dynamic_range():
    fig, ax = plt.subplots(figsize=(6.8, 4.2))

    # Actual Practice 4 GSE135568 mean counts (WT 30 C vs HS 39 C 20 min)
    genes = [
        ("YIL100W\n(noise pitfall)", 3.5, 6.5),
        ("HSP12\n(+9.12 LFC)", 58, 41322),
        ("HSP26\n(+7.45 LFC)", 378, 84128),
        ("SSA4\n(+6.47 LFC)", 700, 79870),
        ("LEU1\n(-2.80 LFC)", 24900, 3574),
        ("HSP104\n(Control #1)", 7071, 101697),
        ("HSP82\n(Hsp90)", 12822, 180215),
        ("SSA1\n(Control #2)", 40465, 310697),
    ]
    y = np.arange(len(genes))
    wt = [g[1] for g in genes]
    hs = [g[2] for g in genes]

    # Shaded regimes
    ax.axvspan(1, 30, color="#fef2f2", alpha=0.75, zorder=0)
    ax.axvspan(5e4, 7e5, color="#fff7ed", alpha=0.80, zorder=0)

    for i, (name, w, h) in enumerate(genes):
        col = "#2563eb" if h < w else "#dc2626"
        ax.plot([w, h], [i, i], color=col, linewidth=2.2, alpha=0.75, zorder=2)

    ax.scatter(wt, y, s=64, color="#2563eb", edgecolor="white", linewidth=0.9, label="WT 30 °C (mean counts)", zorder=3)
    ax.scatter(hs, y, s=64, color="#dc2626", edgecolor="white", linewidth=0.9, marker="D", label="Heat Shock 39 °C, 20 min", zorder=4)

    ax.set_xscale("log")
    ax.set_xlim(1.5, 9.5e5)
    ax.set_yticks(y)
    ax.set_yticklabels([g[0] for g in genes], fontsize=8.8, fontweight="bold")
    ax.set_xlabel("Mean Read Counts per Gene (log₁₀ scale — 10⁵× Dynamic Range)")
    ax.set_title("GSE135568 Transcript Dynamic Range: Shot Noise vs. Collision Zone", pad=10)
    ax.grid(axis="x", which="major", linestyle="--", alpha=0.35, color="#94a3b8")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    ax.text(6.5, 6.7, "Shot-noise\nzone\n(LFC shrunk)", ha="center", va="top",
            fontsize=8.3, color="#b91c1c", fontweight="bold")
    ax.text(2.7e5, 0.02, "Natural coordinate\ncollision zone:\nNEVER markdup!", ha="center", va="bottom",
            fontsize=8.2, color="#c2410c", fontweight="bold")

    ax.legend(loc="upper center", bbox_to_anchor=(0.45, 0.99), frameon=True,
              facecolor="white", edgecolor="#cbd5e1", fontsize=8.7, ncol=1)
    save_fig(fig, "part1_promoter_hill_dynamic_range.png")


# -----------------------------------------------------------------------------
# 3. Birth–Death mRNA Turnover Kinetics: Response Time = ln(2) / gamma
# -----------------------------------------------------------------------------
def make_turnover_kinetics():
    fig, ax = plt.subplots(figsize=(6.8, 4.1))

    t = np.linspace(0, 60, 300)
    # Step repression at t=0: synthesis drops to 10% (m_ss = 0.10), m(0) = 1.0
    m_ss = 0.10
    curves = [
        (8.0,  "#dc2626", "-",  "Fast yeast RP / LEU1 (t₁/₂ = 8 min)"),
        (20.0, "#d97706", "--", "Median yeast mRNA (t₁/₂ = 20 min)"),
        (240.0,"#2563eb", ":",  "Stable mammalian mRNA (t₁/₂ = 4 h)"),
    ]

    ax.axvspan(0, 20, color="#fef3c7", alpha=0.45, zorder=0)
    ax.axvline(20, color="#b45309", linestyle="-.", linewidth=1.4, zorder=1)
    ax.text(10.0, 0.04, "GSE135568\n20 min HS window", fontsize=8.5, fontweight="bold",
            color="#92400e", ha="center", va="bottom")

    for t12, col, ls, lbl in curves:
        gamma = np.log(2) / t12
        m = m_ss + (1.0 - m_ss) * np.exp(-gamma * t)
        ax.plot(t, m, color=col, linestyle=ls, linewidth=2.5, label=lbl)
        m20 = m_ss + (1.0 - m_ss) * np.exp(-gamma * 20.0)
        ax.scatter([20], [m20], color=col, s=55, edgecolor="white", linewidth=1.0, zorder=5)
        lfc = np.log2(m20)
        if t12 == 8.0:
            ax.text(21.4, m20 + 0.055, f"{m20*100:.0f}% ({lfc:.2f} log₂FC)",
                    fontsize=8.5, fontweight="bold", color=col, va="center")
        elif t12 == 20.0:
            ax.text(21.4, m20 + 0.055, f"{m20*100:.0f}% ({lfc:.2f} log₂FC)",
                    fontsize=8.5, fontweight="bold", color=col, va="center")
        else:
            ax.text(21.4, m20 + 0.060, f"{m20*100:.0f}% ({lfc:.2f} log₂FC)",
                    fontsize=8.5, fontweight="bold", color=col, va="center")

    ax.axhline(m_ss, color="#64748b", linestyle="--", linewidth=1.0, alpha=0.7)
    ax.text(64.5, m_ss + 0.025, "New steady state (10%)", ha="right", fontsize=8.4, color="#475569")

    ax.set_xlim(0, 66)
    ax.set_ylim(0, 1.12)
    ax.set_xlabel("Time after Transcriptional Repression (min)")
    ax.set_ylabel("Relative mRNA Abundance  m(t) / m₀")
    ax.set_title("Birth–Death ODE: Decay Rate γ Alone Sets Response Speed (t₁/₂ = ln 2 / γ)", pad=10)
    ax.grid(True, linestyle="--", alpha=0.3, color="#94a3b8")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(loc="center right", bbox_to_anchor=(0.99, 0.67), frameon=True,
              facecolor="white", edgecolor="#cbd5e1", fontsize=8.4)
    save_fig(fig, "part1_mrna_turnover_kinetics.png")


# -----------------------------------------------------------------------------
# 4. Negative Binomial Variance Decomposition (CV^2 = 1/mu + alpha)
# -----------------------------------------------------------------------------
def make_nb_variance_decomposition():
    fig, ax = plt.subplots(figsize=(6.8, 4.1))

    mu = np.logspace(0, 5.2, 400)
    alpha = 0.014  # GSE135568 yeast WT median dispersion (~11.8% biological CV)
    cv2_pois = 1.0 / mu
    cv2_nb = 1.0 / mu + alpha
    mu_cross = 1.0 / alpha  # ~71.4 reads

    ax.axvspan(1, mu_cross, color="#eff6ff", alpha=0.65, zorder=0)
    ax.axvspan(mu_cross, 1.6e5, color="#fef2f2", alpha=0.55, zorder=0)

    ax.plot(mu, cv2_pois, "--", color="#2563eb", linewidth=2.1, label=r"Poisson shot noise: $\mathrm{CV}^2 = 1/\mu$")
    ax.axhline(alpha, color="#f59e0b", linestyle=":", linewidth=2.0,
               label=r"Biological floor: $\alpha = 0.014$ (CV $\approx 11.8\%$)")
    ax.plot(mu, cv2_nb, "-", color="#dc2626", linewidth=2.8,
            label=r"Negative Binomial: $\mathrm{CV}^2 = 1/\mu + \alpha$")

    ax.axvline(mu_cross, color="#475569", linestyle="-.", linewidth=1.2)
    ax.scatter([mu_cross], [2 * alpha], color="#0f172a", s=55, zorder=5)
    ax.annotate(
        r"Crossover $\mu^* = 1/\alpha \approx 71$ reads",
        xy=(mu_cross, 2 * alpha), xytext=(mu_cross * 3.2, 0.14),
        arrowprops=dict(arrowstyle="->", color="#334155", lw=1.2),
        fontsize=8.8, fontweight="bold", color="#0f172a",
    )

    # Landmark GSE135568 genes along the curve
    for gname, gmu, yoff in [("YIL100W\n(μ=5)", 5.0, 2.3), ("HSP104\n(μ=7k)", 7071, 2.5), ("SSA1\n(μ=40k)", 40465, 0.33)]:
        gcv2 = 1.0 / gmu + alpha
        ax.scatter([gmu], [gcv2], color="#dc2626", edgecolor="white", s=60, zorder=6)
        ax.text(gmu, gcv2 * yoff, gname, ha="center", va="center", fontsize=8.4, fontweight="bold", color="#7f1d1d")

    ax.text(6.0, 0.0016, "Shot-noise limited\n(deeper seq helps)", ha="center",
            fontsize=8.5, fontweight="bold", color="#1d4ed8")
    ax.text(3500, 0.0016, "Biological-noise limited\n(MORE REPLICATES beat depth!)", ha="center",
            fontsize=8.5, fontweight="bold", color="#b91c1c")

    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(1, 1.5e5)
    ax.set_ylim(5e-4, 2.0)
    ax.set_xlabel("Mean Gene Expression Count  μ  (log₁₀ scale)")
    ax.set_ylabel("Squared Coefficient of Variation  CV² = Var / μ²")
    ax.set_title("GSE135568 Overdispersion: Why Biological Replicates Beat Depth", pad=10)
    ax.grid(True, which="major", linestyle="--", alpha=0.3, color="#94a3b8")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(loc="upper right", frameon=True, facecolor="white", edgecolor="#cbd5e1", fontsize=8.4)
    save_fig(fig, "part1_nb_variance_decomposition.png")


# -----------------------------------------------------------------------------
# 5. S. cerevisiae GSE135568 Acute Heat-Shock Dual ESR Profile (39 C, 20 min)
# -----------------------------------------------------------------------------
def make_yeast_hs_esr():
    fig, ax = plt.subplots(figsize=(6.8, 4.2))

    # Exact PyDESeq2 results from Practice 4 GSE135568
    rows = [
        ("HSP12 (YFL014W)",  9.12, "560×", "#ea580c", "Msn2/4 + Hsf1"),
        ("HSP26 (YBR072W)",  7.45, "175×", "#ea580c", "Msn2/4 + Hsf1"),
        ("SSA4  (YER103W)",  6.47, "89×",  "#dc2626", "Hsf1 (Hsp70)"),
        ("HSP104 (YLL026W)", 3.47, "11×",  "#dc2626", "Hsf1 ★ Ctrl #1"),
        ("HSP82 (YPL240C)",  3.45, "11×",  "#dc2626", "Hsf1 (Hsp90)"),
        ("SSA1  (YAL005C)",  2.59, "6×",   "#dc2626", "Hsf1 ★ Ctrl #2"),
        ("LEU1  (YGL009C)", -2.80, "0.14×","#2563eb", "TORC1 / Growth ↓"),
    ]
    y = np.arange(len(rows))[::-1]
    lfc = [r[1] for r in rows]
    cols = [r[3] for r in rows]

    ax.axvline(0, color="#334155", linewidth=1.2)
    ax.axvline(1, color="#94a3b8", linestyle=":", linewidth=1.0)
    ax.axvline(-1, color="#94a3b8", linestyle=":", linewidth=1.0)

    bars = ax.barh(y, lfc, height=0.60, color=cols, alpha=0.88, edgecolor="#1e293b", linewidth=0.7)
    for bar, (gene, val, fc, col, tag) in zip(bars, rows):
        if val >= 0:
            ax.text(val + 0.18, bar.get_y() + bar.get_height() / 2,
                    f"+{val:.2f}  ({fc})  {tag}", va="center", ha="left",
                    fontsize=8.6, fontweight="bold", color=col)
        else:
            ax.text(val - 0.18, bar.get_y() + bar.get_height() / 2,
                    f"{val:.2f} ({fc})", va="center", ha="right",
                    fontsize=8.6, fontweight="bold", color=col)
            ax.text(0.22, bar.get_y() + bar.get_height() / 2,
                    tag, va="center", ha="left", fontsize=8.6, fontweight="bold", color=col)

    ax.set_yticks(y)
    ax.set_yticklabels([r[0] for r in rows], fontsize=9.0, fontweight="bold")
    ax.set_xlim(-7.6, 17.2)
    ax.set_xlabel("PyDESeq2 log₂ Fold Change  (39 °C Heat Shock / 30 °C WT, 20 min)")
    ax.set_title("Practice 4 Benchmark (GSE135568): Dual Yeast Heat-Shock ESR", pad=10)
    ax.grid(axis="x", linestyle="--", alpha=0.3, color="#94a3b8")
    ax.set_axisbelow(True)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    ax.text(
        0.99, 0.04,
        "2,425 DE genes (34% of yeast ORFs,\npadj < 0.05) · 355 up & 283 down",
        transform=ax.transAxes, ha="right", va="bottom",
        fontsize=8.1, color="#334155",
        bbox=dict(boxstyle="round,pad=0.32", facecolor="#f8fafc", edgecolor="#cbd5e1"),
    )
    save_fig(fig, "part1_yeast_hs_esr_profile.png")


if __name__ == "__main__":
    make_rna_mass_budget()
    make_dynamic_range()
    make_turnover_kinetics()
    make_nb_variance_decomposition()
    make_yeast_hs_esr()
    print("All 5 Part 1 standalone plots generated.")
