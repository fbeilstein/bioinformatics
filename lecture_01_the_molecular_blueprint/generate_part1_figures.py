#!/usr/bin/env python3
"""Generate publication-grade quantitative figures for Lecture 1 Part 1 (Biological Mechanisms)."""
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
    "axes.edgecolor": "#334155",
    "axes.linewidth": 0.9,
    "xtick.color": "#334155",
    "ytick.color": "#334155",
    "figure.facecolor": "white",
    "axes.facecolor": "#fafbfc",
    "grid.color": "#cbd5e1",
    "grid.linestyle": "--",
    "grid.alpha": 0.55,
})


def tm_marmur_doty(gc_pct, na_molar=0.05):
    """Standard Marmur-Doty / Schildkraut-Lifson Tm (°C) for long dsDNA."""
    return 81.5 + 16.6 * np.log10(na_molar) + 0.41 * gc_pct


def fig1_tm_gc_melting():
    # Standalone Figure 1A: Cooperative UV 260 nm melting curves for Practice 1 bacteria at 50 mM Na+
    fig1, ax1 = plt.subplots(figsize=(6.2, 4.4), dpi=220)
    fig1.subplots_adjust(top=0.89, bottom=0.14, left=0.13, right=0.96)

    T = np.linspace(55, 100, 500)
    organisms = [
        ("S. aureus (32.8% GC)", 32.8, "#f97316"),
        ("B. subtilis (43.5% GC)", 43.5, "#16a34a"),
        ("E. coli (50.8% GC)", 50.8, "#2563eb"),
        ("P. aeruginosa (66.6% GC)", 66.6, "#9333ea"),
    ]
    na = 0.05
    for label, gc, col in organisms:
        tm = tm_marmur_doty(gc, na)
        melted = 1.0 / (1.0 + np.exp(-(T - tm) / 1.5))
        a260 = 1.0 + 0.40 * melted
        ax1.plot(T, a260, lw=2.4, color=col, label=rf"{label}  ($T_m={tm:.1f}^\circ$C)")
        ax1.plot([tm, tm], [1.0, 1.20], ls=":", lw=1.2, color=col, alpha=0.85)
        ax1.scatter([tm], [1.20], s=34, color=col, zorder=5)

    ax1.axhline(1.20, color="#64748b", ls="--", lw=1.0, alpha=0.7)
    ax1.text(56.0, 1.212, "50% melted ($T_m$ midpoint)", fontsize=8.8, color="#475569")
    ax1.annotate("+40% UV\nhyperchromicity\n(unstacked bases)",
                 xy=(96.5, 1.40), xytext=(83.0, 1.065),
                 fontsize=8.5, color="#1e293b",
                 bbox=dict(boxstyle="round,pad=0.3", fc="#fff7ed", ec="#fb923c", lw=0.9),
                 arrowprops=dict(arrowstyle="->", color="#ea580c", lw=1.2))
    ax1.set_title("Cooperative DNA Melting Curves (50 mM $\\mathrm{Na^+}$)")
    ax1.set_xlabel("Temperature (°C)")
    ax1.set_ylabel("Relative Absorbance ($A_{260} / A_{260,\\mathrm{ds}}$)")
    ax1.set_xlim(55, 100)
    ax1.set_ylim(0.97, 1.44)
    ax1.grid(True)
    ax1.legend(loc="upper left", fontsize=8.2, frameon=True, facecolor="white", framealpha=0.92)

    out_a = os.path.join(OUT_DIR, "part1_tm_melting_curves.png")
    fig1.savefig(out_a, dpi=220)
    plt.close(fig1)
    print("Saved:", out_a)

    # Standalone Figure 1B: Tm vs GC% across salt concentrations + PCR bias danger zones
    fig2, ax2 = plt.subplots(figsize=(6.2, 4.4), dpi=220)
    fig2.subplots_adjust(top=0.89, bottom=0.14, left=0.13, right=0.96)

    gc_grid = np.linspace(20, 80, 200)
    salts = [
        ("150 mM Na⁺ (physiological)", 0.15, "#0f766e", "-"),
        ("50 mM Na⁺ (standard PCR)", 0.05, "#2563eb", "-"),
        ("10 mM Na⁺ (low salt)", 0.01, "#dc2626", "--"),
    ]
    ax2.axvspan(20, 35, color="#fef3c7", alpha=0.55, zorder=0)
    ax2.axvspan(65, 80, color="#f3e8ff", alpha=0.55, zorder=0)
    ax2.text(27.5, 92.5, "AT-rich\nPCR dropout", ha="center", fontsize=8.3, color="#b45309", fontweight="bold")
    ax2.text(72.5, 62.5, "GC-rich\nsecondary\nstructures", ha="center", fontsize=8.3, color="#7e22ce", fontweight="bold")

    for slabel, na_val, col, ls in salts:
        ax2.plot(gc_grid, tm_marmur_doty(gc_grid, na_val), lw=2.2, color=col, ls=ls, label=slabel)

    p1_pts = [
        ("S. aureus", 32.8, "#f97316", (-3.5, 4.2)),
        ("L. mono.", 38.0, "#ca8a04", (0.5, -7.0)),
        ("B. subtilis", 43.5, "#16a34a", (-3.5, 4.2)),
        ("E. coli", 50.8, "#2563eb", (1.2, -6.8)),
        ("P. aerug.", 66.6, "#9333ea", (-3.0, -7.2)),
    ]
    for name, gc, col, (dx, dy) in p1_pts:
        tm = tm_marmur_doty(gc, 0.05)
        ax2.scatter([gc], [tm], s=48, color=col, edgecolor="white", linewidth=0.9, zorder=6)
        ax2.annotate(name, xy=(gc, tm), xytext=(gc + dx, tm + dy),
                     fontsize=8.2, fontweight="bold", color=col,
                     arrowprops=dict(arrowstyle="-", color=col, lw=0.8, alpha=0.8))

    ax2.set_title("Melting Temperature vs. GC% & Ionic Shielding")
    ax2.set_xlabel("Genomic G+C Content (%)")
    ax2.set_ylabel("Melting Temperature $T_m$ (°C)")
    ax2.set_xlim(20, 80)
    ax2.set_ylim(54, 98)
    ax2.grid(True)
    ax2.legend(loc="lower right", fontsize=8.2, frameon=True, facecolor="white", framealpha=0.92)

    out_b = os.path.join(OUT_DIR, "part1_tm_vs_gc_salt.png")
    fig2.savefig(out_b, dpi=220)
    plt.close(fig2)
    print("Saved:", out_b)


def fig2_fidelity_eigen():
    # Standalone Figure 2A: Multi-layer fidelity cascade vs sequencers & viral RdRp
    fig1, ax1 = plt.subplots(figsize=(6.4, 4.5), dpi=220)
    fig1.subplots_adjust(top=0.89, bottom=0.17, left=0.12, right=0.97)

    labels = [
        "Raw ONT\n(1-pass)",
        "H-Bonds\n(ΔΔG)",
        "Illumina\n(Q30)",
        "Ebola\nRdRp",
        "Pol Fit\nSelect.",
        "CoV-2\n(+ExoN)",
        "Pol +\n3'→5'",
        "In Vivo\n(+MMR)",
    ]
    err_rates = [1e-2, 1e-2, 1e-3, 1e-4, 3e-5, 1e-6, 1e-7, 1e-10]
    neg_log = [-np.log10(e) for e in err_rates]
    colors = ["#ef4444", "#94a3b8", "#f97316", "#a855f7", "#3b82f6", "#7c3aed", "#0284c7", "#16a34a"]

    bars = ax1.bar(range(len(labels)), neg_log, color=colors, width=0.62, edgecolor="#1e293b", linewidth=0.7)
    for bar, e, y in zip(bars, err_rates, neg_log):
        exp = int(round(np.log10(e)))
        txt = f"$10^{{{exp}}}$" if abs(e / 10**exp - 1.0) < 0.2 else f"$3\\times 10^{{{exp}}}$"
        ax1.text(bar.get_x() + bar.get_width()/2, y + 0.22, txt,
                 ha="center", va="bottom", fontsize=8.1, fontweight="bold", color="#1e293b")

    ax1.axhline(3.0, color="#ea580c", ls="--", lw=1.2, alpha=0.8)
    ax1.text(0.05, 4.15, "Sequencer floor (Q30)", ha="left", fontsize=8.1, color="#c2410c",
             bbox=dict(boxstyle="round,pad=0.2", fc="#fff7ed", ec="#fdba74", lw=0.7))
    ax1.set_xticks(range(len(labels)))
    ax1.set_xticklabels(labels, fontsize=7.9)
    ax1.set_ylabel("Accuracy  $-\\log_{10}(\\mathrm{error\\ rate\\ per\\ bp})$")
    ax1.set_ylim(0, 11.4)
    ax1.set_title("Biological Fidelity Layers vs. Viral & Sequencer Error")
    ax1.grid(True, axis="y")

    out_a = os.path.join(OUT_DIR, "part1_fidelity_cascade.png")
    fig1.savefig(out_a, dpi=220)
    plt.close(fig1)
    print("Saved:", out_a)

    # Standalone Figure 2B: Eigen's Error Threshold (G_max ≈ 1 / mu)
    fig2, ax2 = plt.subplots(figsize=(6.4, 4.5), dpi=220)
    fig2.subplots_adjust(top=0.89, bottom=0.14, left=0.15, right=0.96)

    G_grid = np.logspace(3.3, 10.0, 200)
    mu_thresh = 1.0 / G_grid  # 1 error per genome replication

    ax2.fill_between(G_grid, mu_thresh, 1e-1, color="#fee2e2", alpha=0.65, label="Error catastrophe ($G\\mu > 1$)")
    ax2.plot(G_grid, mu_thresh, color="#dc2626", lw=2.2, ls="--", label="Eigen threshold ($G\\mu \\approx 1$)")
    ax2.plot(G_grid, 0.01 / G_grid, color="#64748b", lw=1.2, ls=":", alpha=0.8)
    ax2.text(3.2e7, 2.2e-10, "$G\\mu = 0.01$", fontsize=8.1, color="#475569", rotation=-26)

    pts = [
        ("Ebola (−ssRNA)\n~19 kb", 18959, 6e-5, "#a855f7", (5.5e4, 2.2e-4)),
        ("SARS-CoV-2\n30 kb (+ExoN)", 29903, 1.5e-6, "#7c3aed", (9.5e4, 2.2e-7)),
        ("E. coli (dsDNA)\n4.64 Mb", 4.64e6, 5e-10, "#2563eb", (1.2e5, 1.2e-8)),
        ("Human (dsDNA)\n3.1 Gb", 3.1e9, 1.2e-10, "#16a34a", (9.0e6, 1.8e-9)),
    ]
    for name, G, mu, col, (tx, ty) in pts:
        ax2.scatter([G], [mu], s=72, color=col, edgecolor="white", linewidth=1.1, zorder=6)
        ax2.annotate(name, xy=(G, mu), xytext=(tx, ty),
                     fontsize=8.1, fontweight="bold", color=col,
                     arrowprops=dict(arrowstyle="->", color=col, lw=1.0))

    ax2.annotate("", xy=(29903, 2.4e-6), xytext=(29903, 3.6e-5),
                 arrowprops=dict(arrowstyle="->", color="#7c3aed", lw=1.8))
    ax2.text(5.2e3, 6.5e-6, "ExoN\nrescue", fontsize=7.9, color="#6d28d9", fontweight="bold")

    ax2.set_xscale("log")
    ax2.set_yscale("log")
    ax2.set_xlim(3e3, 1e10)
    ax2.set_ylim(2e-11, 2e-3)
    ax2.set_xlabel("Genome Size $G$ (nucleotides / bp)")
    ax2.set_ylabel("Mutation Rate $\\mu$ (errors / nt / replication)")
    ax2.set_title("Eigen's Error Threshold Constrains Genome Size")
    ax2.grid(True, which="major")
    ax2.legend(loc="lower left", fontsize=8.1, frameon=True, facecolor="white", framealpha=0.92)

    out_b = os.path.join(OUT_DIR, "part1_eigen_threshold.png")
    fig2.savefig(out_b, dpi=220)
    plt.close(fig2)
    print("Saved:", out_b)


def fig3_practice1_ani():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.55), dpi=220)
    fig.subplots_adjust(wspace=0.28, top=0.86, bottom=0.14, left=0.07, right=0.98)

    # Panel A: All 8 Practice 1 organisms in Genome Size G vs GC% space
    orgs = [
        ("Ebola virus", 0.01896, 41.1, "−ssRNA", "#dc2626", (1.28, 3.2)),
        ("SARS-CoV-2", 0.02990, 38.0, "+ssRNA", "#9333ea", (1.35, -5.0)),
        ("S. aureus (MRSA)", 2.82, 32.8, "Gram+", "#f97316", (0.20, -4.5)),
        ("L. monocytogenes", 2.94, 38.0, "Gram+", "#d97706", (0.14, 2.2)),
        ("B. subtilis", 4.22, 43.5, "Gram+", "#16a34a", (0.16, 3.2)),
        ("E. coli (Ref)", 4.64, 50.8, "Gram−", "#2563eb", (0.16, 1.8)),
        ("S. enterica", 4.86, 52.2, "Gram−", "#0284c7", (0.30, 5.2)),
        ("P. aeruginosa", 6.26, 66.6, "Gram−", "#0f766e", (0.17, -4.2)),
    ]
    markers = {"−ssRNA": "^", "+ssRNA": "D", "Gram+": "s", "Gram−": "o"}
    for name, g_mb, gc, cls, col, (fx, dy) in orgs:
        ax1.scatter([g_mb], [gc], s=85, color=col, marker=markers[cls], edgecolor="white", lw=1.0, zorder=6)
        ax1.annotate(name, xy=(g_mb, gc), xytext=(g_mb * fx, gc + dy),
                     fontsize=8.1, fontweight="bold", color=col,
                     arrowprops=dict(arrowstyle="-", color=col, lw=0.8, alpha=0.8))

    # Vertical dashed zones for viral vs bacterial k-mer regimes
    ax1.axvline(0.15, color="#64748b", ls="--", lw=1.1, alpha=0.7)
    ax1.text(0.032, 68.5, "RNA Viruses\n(RT → cDNA,\nk = 11–15)", ha="center", fontsize=8.0,
             color="#7e22ce", bbox=dict(boxstyle="round,pad=0.25", fc="#faf5ff", ec="#c084fc", lw=0.8))
    ax1.text(1.4, 68.5, "Bacterial Chromosomes\n(circular dsDNA + plasmids,\nk = 21)", ha="center", fontsize=8.0,
             color="#1d4ed8", bbox=dict(boxstyle="round,pad=0.25", fc="#eff6ff", ec="#93c5fd", lw=0.8))

    ax1.set_xscale("log")
    ax1.set_xlim(0.01, 12.0)
    ax1.set_ylim(25, 76)
    ax1.set_xlabel("Genome Size $G$ (Mbp, log scale)")
    ax1.set_ylabel("Genomic G+C Content (%)")
    ax1.set_title("All 8 Practice 1 Organisms: Size $G$ vs. GC%")
    ax1.grid(True, which="major")

    # Panel B: Classic bacterial ANI >= 95% discontinuity (Jain et al. 2018 / Mash D ≈ 1 - ANI)
    ani = np.linspace(78, 100, 400)
    # Stylized empirical density reflecting prokaryotic pairwise genome comparisons
    inter_peak = 0.55 * np.exp(-0.5 * ((ani - 83.0) / 3.8) ** 2) + 0.10 * np.exp(-0.5 * ((ani - 91.0) / 1.4) ** 2)
    intra_peak = 0.95 * np.exp(-0.5 * ((ani - 97.8) / 1.15) ** 2) + 0.35 * np.exp(-0.5 * ((ani - 99.4) / 0.45) ** 2)
    density = inter_peak + intra_peak

    ax2.axvspan(95.0, 100.0, color="#dcfce7", alpha=0.55, zorder=0)
    ax2.axvspan(83.0, 95.0, color="#fef9c3", alpha=0.35, zorder=0)
    ax2.fill_between(ani, 0, density, color="#2563eb", alpha=0.25)
    ax2.plot(ani, density, color="#1d4ed8", lw=2.3)
    ax2.axvline(95.0, color="#dc2626", ls="--", lw=2.0)

    ax2.text(94.6, 1.04, "Species Boundary\nANI = 95% (Mash D ≈ 0.05)", ha="right", va="top",
             fontsize=8.3, fontweight="bold", color="#b91c1c")
    ax2.annotate("E. coli strains\n(ANI 96–99.8%\nMash D < 0.04)",
                 xy=(97.8, 0.92), xytext=(95.3, 0.58),
                 fontsize=8.0, fontweight="bold", color="#15803d",
                 bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="#86efac", lw=0.8),
                 arrowprops=dict(arrowstyle="->", color="#15803d", lw=1.1))
    ax2.annotate("E. coli vs. S. enterica\n(~91% ANI · Mash D ≈ 0.085)",
                 xy=(91.0, 0.13), xytext=(83.2, 0.72),
                 fontsize=8.0, fontweight="bold", color="#92400e",
                 bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="#fcd34d", lw=0.8),
                 arrowprops=dict(arrowstyle="->", color="#b45309", lw=1.1))
    ax2.text(82.5, 0.18, "Different\nGenera / Families", ha="center", fontsize=8.0, color="#475569")

    ax2.set_xlim(78, 100)
    ax2.set_ylim(0, 1.12)
    ax2.set_xlabel("Average Nucleotide Identity — ANI (%)   [Mash $D \\approx 1 - \\mathrm{ANI}/100$]")
    ax2.set_ylabel("Relative Pairwise Genome Density")
    ax2.set_title("The Bacterial 95% ANI Species Discontinuity")
    ax2.grid(True)

    out_path = os.path.join(OUT_DIR, "part1_practice1_organisms_ani.png")
    fig.savefig(out_path, dpi=220)
    plt.close(fig)
    print("Saved:", out_path)


if __name__ == "__main__":
    fig1_tm_gc_melting()
    fig2_fidelity_eigen()
    fig3_practice1_ani()
    print("ALL_PART1_FIGURES_GENERATED")
