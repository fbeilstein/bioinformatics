#!/usr/bin/env python3
"""Generate standalone single-panel Part 1 (Biological Mechanisms) figures for Lecture 2."""

import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "images")
os.makedirs(OUT_DIR, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10.5,
    "axes.titlesize": 12.0,
    "axes.titleweight": "bold",
    "axes.labelsize": 10.8,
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


def fig1_dna_vs_protein_saturation():
    """Standalone Plot 1: 4-letter DNA (synonymous, Ti/Tv=2) vs. 20-letter protein saturation."""
    fig, ax = plt.subplots(figsize=(6.4, 4.4), dpi=220)
    fig.subplots_adjust(top=0.89, bottom=0.14, left=0.13, right=0.96)

    t = np.linspace(0, 500, 400)  # MYA divergence

    # 4-letter DNA under K2P / JC69: identity -> 25% floor
    # Synonymous 3rd-codon sites (~4.5e-3 subs/site/MYA per lineage -> 2r = 0.009/MYA)
    id_syn = 25.0 + 75.0 * np.exp(-4.0 / 3.0 * (2.0 * 0.0045 * t))
    # Coding DNA overall (weighted 1st/2nd/3rd positions, slower than pure syn)
    id_cds = 25.0 + 75.0 * np.exp(-4.0 / 3.0 * (2.0 * 0.0014 * t))

    # 20-letter protein under Poisson (random floor ~6% given AA frequencies)
    # FGA ~ 0.0022/MYA, HBA1 ~ 0.00085/MYA, CYCS ~ 0.00025/MYA per lineage (2r)
    id_fga = 6.0 + 94.0 * np.exp(-(2.0 * 0.0019 * t))
    id_hba = 6.0 + 94.0 * np.exp(-(2.0 * 0.00062 * t))
    id_cyc = 6.0 + 94.0 * np.exp(-(2.0 * 0.00018 * t))

    ax.axhspan(0, 25.0, color="#fee2e2", alpha=0.45, zorder=0)
    ax.axhline(25.0, color="#dc2626", ls="--", lw=1.4, zorder=2)
    ax.axhline(6.0, color="#475569", ls=":", lw=1.3, zorder=2)

    ax.plot(t, id_syn, color="#ef4444", lw=2.3, ls="-.", label="Synonymous DNA (3rd codon, 4 letters)")
    ax.plot(t, id_cds, color="#f97316", lw=2.0, ls="--", label="Coding DNA mRNA (HBA1, 4 letters)")
    ax.plot(t, id_fga, color="#d97706", lw=2.3, label="Fibrinogen α protein (FGA, fast)")
    ax.plot(t, id_hba, color="#2563eb", lw=2.5, label="Haemoglobin α protein (HBA1, med)")
    ax.plot(t, id_cyc, color="#16a34a", lw=2.5, label="Cytochrome c protein (CYCS, slow)")

    ax.text(305, 23.2, "DNA random floor (25% = 1/4)", ha="center", va="top",
            fontsize=8.0, fontweight="bold", color="#b91c1c")
    ax.text(492, 7.6, "Protein random floor (~6%)", ha="right", va="bottom",
            fontsize=8.1, fontweight="bold", color="#475569")

    ax.annotate("Silent DNA hits\nmultiple-hit saturation\nby ~120 MYA!",
                xy=(110, 25.0 + 75.0 * np.exp(-4.0/3.0 * 2.0 * 0.0045 * 110)),
                xytext=(16, 10.5),
                fontsize=8.0, fontweight="bold", color="#b91c1c",
                bbox=dict(boxstyle="round,pad=0.24", fc="#fff1f2", ec="#fca5a5", lw=0.8),
                arrowprops=dict(arrowstyle="->", color="#dc2626", lw=1.1))

    ax.set_xlim(0, 500)
    ax.set_ylim(0, 104)
    ax.set_xlabel("Divergence Time from Human (MYA)")
    ax.set_ylabel("Pairwise Sequence Identity (%)")
    ax.set_title("Why 4-Letter DNA Saturates Faster Than 20-Letter Proteins")
    ax.grid(True)
    ax.legend(loc="upper right", fontsize=7.9, frameon=True, facecolor="white", framealpha=0.94)

    out_p = os.path.join(OUT_DIR, "part1_titv_saturation.png")
    fig.savefig(out_p, dpi=220)
    plt.close(fig)
    print("Saved:", out_p)


def fig2_frameshift_survival():
    """Standalone Plot 2: Intact reading-frame probability P = (1 - e_indel)^L vs CDS length."""
    fig, ax = plt.subplots(figsize=(6.4, 4.4), dpi=220)
    fig.subplots_adjust(top=0.89, bottom=0.14, left=0.13, right=0.96)

    L = np.linspace(100, 3200, 400)  # CDS length in bp

    curves = [
        ("Raw ONT (indel err 0.5%, ~Q23)",   5e-3, "#dc2626", "-"),
        ("Unpolished HiFi (err 0.05%, ~Q33)", 5e-4, "#ea580c", "--"),
        ("Standard QV40 (err 10⁻⁴)",          1e-4, "#2563eb", "-."),
        ("Hybrid-Polished QV50 (err 10⁻⁵)",   1e-5, "#16a34a", "-"),
    ]
    for label, err, col, ls in curves:
        p_intact = 100.0 * ((1.0 - err) ** L)
        ax.plot(L, p_intact, color=col, lw=2.4, ls=ls, label=label)

    # Mark Practice 2 CDS lengths!
    genes = [
        ("CYCS\n(318 bp)", 318, "#15803d", 22),
        ("HBA1\n(429 bp)", 429, "#1d4ed8", 52),
        ("FGA\n(2,601 bp)", 2601, "#b45309", 45),
    ]
    for gname, glen, col, ytxt in genes:
        ax.axvline(glen, color=col, ls=":", lw=1.1, alpha=0.75)
        ax.text(glen + 45, ytxt, gname, fontsize=8.0, fontweight="bold", color=col,
                bbox=dict(boxstyle="round,pad=0.18", fc="white", ec=col, lw=0.7, alpha=0.9))

    ax.set_xlim(100, 3200)
    ax.set_ylim(-2, 106)
    ax.set_xlabel("Protein-Coding CDS Length $L$ (bp)")
    ax.set_ylabel("Frameshift-Free Probability $P_{\\mathrm{intact}}$ (%)")
    ax.set_title("Triplet Code Fragility: $P_{\\mathrm{intact}} = (1 - e_{\\mathrm{indel}})^L$")
    ax.grid(True)
    ax.legend(loc="lower right", bbox_to_anchor=(0.985, 0.04), fontsize=7.9,
              frameon=True, facecolor="white", framealpha=0.95)

    out_p = os.path.join(OUT_DIR, "part1_indel_frameshift_survival.png")
    fig.savefig(out_p, dpi=220)
    plt.close(fig)
    print("Saved:", out_p)


def fig3_chromatin_contact_decay():
    """Standalone Plot 3: Hi-C polymer contact probability P(s) ~ s^-1 (fractal globule)."""
    fig, ax = plt.subplots(figsize=(6.4, 4.4), dpi=220)
    fig.subplots_adjust(top=0.89, bottom=0.14, left=0.15, right=0.96)

    s_kb = np.logspace(1, 5.0, 300)  # 10 kb to 100 Mb
    # Normalized at s = 10 kb
    p_fractal = (s_kb / 10.0) ** (-1.0)
    p_equil   = np.maximum((s_kb / 10.0) ** (-1.5), 1.8e-4)  # plateaus in equilibrium globule
    p_trans   = np.full_like(s_kb, 5.5e-5)  # inter-chromosomal background

    ax.loglog(s_kb, p_fractal, color="#2563eb", lw=2.8, label="Interphase Chromatin: Fractal Globule ($P \\propto s^{-1}$)")
    ax.loglog(s_kb, p_equil, color="#94a3b8", lw=2.0, ls="--", label="Equilibrium Globule ($s^{-3/2}$, knotted plateau)")
    ax.loglog(s_kb, p_trans, color="#dc2626", lw=1.8, ls=":", label="Inter-chromosomal (trans) noise floor")

    ax.fill_between(s_kb, p_trans, p_fractal, where=(p_fractal > p_trans),
                    color="#dbeafe", alpha=0.45, zorder=0)

    ax.annotate("Strong cis signal!\nHi-C links contigs\n100 kb – 50 Mb apart",
                xy=(1e3, (1e3 / 10.0) ** -1.0), xytext=(2.8e3, 7e-3),
                fontsize=8.1, fontweight="bold", color="#1d4ed8",
                bbox=dict(boxstyle="round,pad=0.25", fc="#eff6ff", ec="#93c5fd", lw=0.8),
                arrowprops=dict(arrowstyle="->", color="#2563eb", lw=1.2))

    ax.text(1.6e1, 8.0e-5, "Different chromosomes\n(separated territories)", fontsize=8.0,
            color="#b91c1c", fontweight="bold")

    ax.set_xlim(10, 1e5)
    ax.set_ylim(2e-5, 2.5)
    ax.set_xticks([10, 100, 1000, 1e4, 1e5])
    ax.set_xticklabels(["10 kb", "100 kb", "1 Mb", "10 Mb", "100 Mb"])
    ax.set_xlabel("Genomic Separation Along Chromosome $s$ (log scale)")
    ax.set_ylabel("3D Contact Probability $P_{\\mathrm{contact}}(s)$")
    ax.set_title("Chromatin Polymer Scaling Powers Hi-C Scaffolding")
    ax.grid(True, which="major")
    ax.legend(loc="upper right", fontsize=7.6, frameon=True, facecolor="white", framealpha=0.95)

    out_p = os.path.join(OUT_DIR, "part1_chromatin_contact_decay.png")
    fig.savefig(out_p, dpi=220)
    plt.close(fig)
    print("Saved:", out_p)


def fig4_generation_time_clock():
    """Standalone Plot 4: Generation-time rate variation across Practice 2 mammals & vertebrates."""
    fig, ax = plt.subplots(figsize=(6.6, 4.4), dpi=220)
    fig.subplots_adjust(top=0.89, bottom=0.14, left=0.25, right=0.97)

    # Illustrative neutral substitution distances (subs/site) from mammalian/vertebrate root
    # showing rodent acceleration vs hominoid slowdown!
    taxa = [
        ("Homo sapiens\n(Gen ~25 yr)",      0.068, "#2563eb", "Slow hominoid"),
        ("Pan troglodytes\n(Gen ~20 yr)",   0.070, "#3b82f6", "Slow hominoid"),
        ("Macaca mulatta\n(Gen ~10 yr)",    0.092, "#0284c7", "Medium primate"),
        ("Bos taurus\n(Gen ~5 yr)",         0.132, "#16a34a", "Medium mammal"),
        ("Canis lupus\n(Gen ~3 yr)",        0.138, "#10b981", "Medium mammal"),
        ("Mus musculus\n(Gen ~0.3 yr)",     0.225, "#dc2626", "Fast rodent (~2.5×!)"),
        ("Rattus norvegicus\n(Gen ~0.3 yr)", 0.232, "#b91c1c", "Fast rodent (~2.5×!)"),
    ]
    y = np.arange(len(taxa))
    vals = [t[1] for t in taxa]
    cols = [t[2] for t in taxa]
    labels = [t[0] for t in taxa]

    bars = ax.barh(y, vals, color=cols, height=0.62, edgecolor="#1e293b", linewidth=0.8)
    ax.axvline(0.132, color="#475569", ls="--", lw=1.4)
    ax.text(0.136, 0.2, "Strict clock\n(UPGMA assumes\nequal root-to-tip!)",
            fontsize=8.0, fontweight="bold", color="#334155", va="bottom")

    for bar, v in zip(bars, vals):
        ax.text(v + 0.005, bar.get_y() + bar.get_height() / 2, f"{v:.3f}",
                va="center", fontsize=8.4, fontweight="bold", color="#0f172a")

    ax.annotate("Rodent speedup:\nshort generation time\nbreaks UPGMA → use NJ!",
                xy=(0.225, 4.9), xytext=(0.172, 2.55),
                fontsize=7.9, fontweight="bold", color="#b91c1c",
                bbox=dict(boxstyle="round,pad=0.24", fc="#fff1f2", ec="#fca5a5", lw=0.8),
                arrowprops=dict(arrowstyle="->", color="#dc2626", lw=1.2))

    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=8.1)
    ax.invert_yaxis()
    ax.set_xlim(0, 0.295)
    ax.set_xlabel("Neutral Substitutions / Site Since Placental Root (~96 MYA)")
    ax.set_title("Generation-Time Effect Breaks Strict Clocks", fontsize=11.6)
    ax.grid(True, axis="x")

    out_p = os.path.join(OUT_DIR, "part1_generation_time_clock.png")
    fig.savefig(out_p, dpi=220)
    plt.close(fig)
    print("Saved:", out_p)


if __name__ == "__main__":
    fig1_dna_vs_protein_saturation()
    fig2_frameshift_survival()
    fig3_chromatin_contact_decay()
    fig4_generation_time_clock()
    print("ALL_L2_PART1_FIGURES_GENERATED")
