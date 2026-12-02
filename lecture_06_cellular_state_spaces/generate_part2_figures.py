"""
Generate 6 standalone single-panel 200-DPI Matplotlib figures for Lecture 6, Part 2
(Instrumental Methods: Whole-Tissue Single-Cell Profiling, Rare-Cell Atlas Sampling,
Dissociation Bias vs. snRNA/Flex, Combinatorial Split-Pool Scaling, Splicing Velocity
Phase Portraits, Spatial Resolution vs. Gene Plexity, and Perturb-seq MOI Physics).

All closed-form mathematical kernels are shared identically with the two Part 2
interactive browser labs (atlas_sampling_velocity_lab.html and
spatial_decoding_perturb_lab.html). Leaves all 11 existing Part 3/4 PNGs untouched.
"""

import os
import math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.special import gammaln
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
# Shared exact mathematical kernels (cross-checked against JS labs)
# =============================================================================
def rare_cell_capture_prob(n_cells: int, freq_p: float, min_m: int) -> float:
    """Exact Binomial survival P(X >= min_m) via cancellation-free log-PMF recurrence."""
    if min_m <= 0:
        return 1.0
    if n_cells < min_m or freq_p <= 0.0:
        return 0.0
    if freq_p >= 1.0:
        return 1.0
    lp = math.log(freq_p)
    lq = math.log1p(-freq_p)
    log_pmf = n_cells * lq
    cdf = math.exp(log_pmf)
    for k in range(min_m - 1):
        log_pmf += math.log(n_cells - k) - math.log(k + 1.0) + lp - lq
        cdf += math.exp(log_pmf)
    return float(max(0.0, min(1.0, 1.0 - cdf)))


def n_cells_for_power(freq_p: float, min_m: int, target: float = 0.95) -> int:
    """Exact minimum total cells N achieving P(X >= min_m) >= target."""
    lo, hi = min_m, max(min_m + 10, int(math.ceil((min_m * 4.0) / freq_p)))
    while rare_cell_capture_prob(hi, freq_p, min_m) < target:
        hi *= 2
    while lo < hi:
        mid = (lo + hi) // 2
        if rare_cell_capture_prob(mid, freq_p, min_m) >= target:
            hi = mid
        else:
            lo = mid + 1
    return int(lo)


def splitpool_collision_rate(n_cells: float, wells: int = 96, rounds: int = 3) -> float:
    """Probability a cell shares its exact combinatorial barcode path with >=1 other cell."""
    b_space = float(wells ** rounds)
    if n_cells <= 1:
        return 0.0
    return float(-math.expm1((n_cells - 1.0) * math.log1p(-1.0 / b_space)))


def splicing_ode_point(t: float, alpha_on: float, beta: float, gamma: float, t_off: float):
    """
    Exact analytical solution (u(t), s(t), vs(t)) of the two-state RNA velocity ODE:
      du/dt = alpha(t) - beta * u,   ds/dt = beta * u - gamma * s,   u(0) = s(0) = 0
    with alpha(t) = alpha_on for 0 <= t <= t_off and alpha(t) = 0 for t > t_off.
    """
    def eval_on(tau):
        u = (alpha_on / beta) * (-math.expm1(-beta * tau))
        if abs(gamma - beta) > 1e-7:
            s = (alpha_on / gamma) * (-math.expm1(-gamma * tau)) - (alpha_on / (gamma - beta)) * (math.exp(-beta * tau) - math.exp(-gamma * tau))
        else:
            s = (alpha_on / beta) * (1.0 - math.exp(-beta * tau) - beta * tau * math.exp(-beta * tau))
        return u, s

    if t <= t_off:
        u, s = eval_on(t)
    else:
        u0, s0 = eval_on(t_off)
        tau = t - t_off
        u = u0 * math.exp(-beta * tau)
        if abs(gamma - beta) > 1e-7:
            s = s0 * math.exp(-gamma * tau) + (beta * u0 / (gamma - beta)) * (math.exp(-beta * tau) - math.exp(-gamma * tau))
        else:
            s = (s0 + beta * u0 * tau) * math.exp(-beta * tau)
    vs = beta * u - gamma * s
    return float(u), float(s), float(vs)


def spatial_edge_profile(x_um: float, pitch_um: float, sigma_diff_um: float) -> float:
    """Convolved sharp tumor-immune step boundary using effective aperture + diffusion PSF."""
    sig_eff = math.sqrt(sigma_diff_um ** 2 + (pitch_um ** 2) / 12.0)
    return float(norm.cdf(x_um / sig_eff))


def merfish_decoding_prob(n_rounds: int, bit_err: float, mhd4: bool = True) -> float:
    """Exact optical decoding probability without error correction vs. MHD4 1-bit correction."""
    p0 = (1.0 - bit_err) ** n_rounds
    if not mhd4:
        return float(p0)
    p1 = n_rounds * bit_err * ((1.0 - bit_err) ** (n_rounds - 1))
    return float(p0 + p1)


def perturbseq_moi_metrics(moi: float):
    """Exact Poisson lentiviral sgRNA transduction occupancy and single-guide purity."""
    p0 = math.exp(-moi)
    p1 = moi * p0
    p2 = 1.0 - p0 - p1
    clean_selected = p1 / (1.0 - p0) if moi > 1e-12 else 1.0
    return {"p0": p0, "p1": p1, "p2": p2, "clean_selected": clean_selected}


# =============================================================================
# Figure 1: Rare-Cell Atlas Sampling Power (Why Organ Atlases Need 10^5-10^6 Cells)
# =============================================================================
def make_rare_cell_atlas_sampling():
    fig, ax = plt.subplots(figsize=(6.8, 4.4), dpi=200)

    p_grid = np.logspace(math.log10(0.0002), math.log10(0.05), 45)
    p_pct = p_grid * 100.0

    for m_req, col, ls, lbl in [
        (10, "#16A34A", "--", "≥ 10 cells captured (95% confidence)"),
        (25, "#2563EB", "-",  "≥ 25 cells captured (clusterable subtype)"),
        (50, "#7C3AED", "-.", "≥ 50 cells captured (robust DE & trajectory)"),
    ]:
        n_req = np.array([n_cells_for_power(p, m_req, 0.95) for p in p_grid])
        ax.loglog(p_pct, n_req, color=col, lw=2.3, ls=ls, label=lbl)

    # Platform capacity reference lines
    for n_line, col, txt, xt in [
        (2608,    "#DC2626", "PBMC3k (2,608 cells)",        0.025),
        (10000,   "#D97706", "1× 10x Lane (10k cells)",     0.025),
        (200000,  "#0891B2", "Split-Pool / Flex Atlas (200k)", 0.35),
    ]:
        ax.axhline(n_line, color=col, lw=1.1, ls=":", alpha=0.85)
        ax.text(xt, n_line * 1.15, txt, fontsize=7.8, fontweight="bold", color=col, va="bottom")

    # Mark Bone Marrow HSC (0.05%, m=25) & PBMC3k Mystery Megakaryocytes (~0.6%, m=10)
    n_hsc = n_cells_for_power(0.0005, 25, 0.95)
    n_dc  = n_cells_for_power(0.006, 10, 0.95)
    ax.scatter([0.05, 0.6], [n_hsc, n_dc], color=["#1D4ED8", "#16A34A"], s=48, zorder=6, edgecolor="white", lw=1.0)
    ax.annotate(f"Bone Marrow HSC (0.05%):\nNeeds {n_hsc:,.0f} cells for 25 HSCs!",
                xy=(0.05, n_hsc), xytext=(0.14, 7.2e4),
                fontsize=7.9, fontweight="bold", color="#1E3A8A",
                arrowprops=dict(arrowstyle="->", color="#2563EB", lw=1.2),
                bbox=dict(boxstyle="round,pad=0.25", fc="#EFF6FF", ec="#93C5FD", lw=0.9))

    ax.set_xlim(0.02, 5.2)
    ax.set_ylim(200, 6e5)
    ax.set_xlabel("Rare Subpopulation Frequency in Tissue p (%)")
    ax.set_ylabel("Total Profiled Cells N Required (log scale)")
    ax.set_title("Whole-Organ Sampling Power: Catching Rare Cell States at 95% Confidence", pad=10)
    ax.grid(True, which="major", linestyle="--", alpha=0.35)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(loc="lower left", frameon=True, facecolor="#F8FAFC", edgecolor="#CBD5E1", fontsize=7.9)

    plt.tight_layout()
    out = os.path.join(OUT_DIR, "rare_cell_atlas_sampling.png")
    plt.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(fig)
    print("Saved:", out)


# =============================================================================
# Figure 2: Solid-Tissue Dissociation Bias (37°C scRNA vs. Frozen snRNA / Flex)
# =============================================================================
def make_dissociation_bias_vs_snrna():
    fig, ax = plt.subplots(figsize=(6.8, 4.4), dpi=200)

    groups = ["Fragile Parenchyma\n(Neurons / Epithelia)", "Glia / Stroma", "Fibroblasts", "Immune Cells", "Stress Artifact\n(FOS/JUN/HSP+)"]
    x = np.arange(len(groups))
    w = 0.26

    # Representative cortical/solid-organ compositional recovery (%)
    true_org = [52.0, 26.0, 14.0,  8.0,  2.0]
    warm_sc  = [11.0, 23.0, 28.0, 38.0, 29.0]  # 37°C enzymatic digestion shatters fragile cells & induces IEG stress!
    sn_flex  = [49.0, 27.0, 15.0,  9.0,  3.0]  # Flash-frozen snRNA-seq / 10x Flex preserves native stoichiometry!

    b1 = ax.bar(x - w, true_org, width=w, color="#16A34A", label="True Native Organ Histology")
    b2 = ax.bar(x,     warm_sc,  width=w, color="#DC2626", label="37°C Warm Enzymatic scRNA-Seq")
    b3 = ax.bar(x + w, sn_flex,  width=w, color="#2563EB", label="Flash-Frozen snRNA-Seq / 10x Flex")

    for bars in [b1, b2, b3]:
        for rect in bars:
            h = rect.get_height()
            ax.text(rect.get_x() + rect.get_width() / 2.0, h + 1.0, f"{h:.0f}%",
                    ha="center", va="bottom", fontsize=7.5, fontweight="bold", color="#1E293B")

    ax.axvline(3.5, color="#64748B", lw=1.1, ls="--")
    ax.annotate("Warm lysis shatters\nfragile cells (~5x loss)!",
                xy=(0.0, 12.5), xytext=(0.45, 44.0),
                fontsize=7.9, fontweight="bold", color="#991B1B",
                arrowprops=dict(arrowstyle="->", color="#DC2626", lw=1.2),
                bbox=dict(boxstyle="round,pad=0.24", fc="#FEF2F2", ec="#FCA5A5", lw=0.9))

    ax.set_xticks(x)
    ax.set_xticklabels(groups, fontsize=8.4, fontweight="bold")
    ax.set_ylim(0, 66)
    ax.set_ylabel("Recovered Cell Share / Stress Rate (%)")
    ax.set_title("Solid-Tissue Dissociation Bias vs. Single-Nucleus & Fixed-Probe Rescue", pad=10)
    ax.grid(axis="y", linestyle="--", alpha=0.35)
    ax.set_axisbelow(True)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(loc="upper right", frameon=True, facecolor="#F8FAFC", edgecolor="#CBD5E1", fontsize=7.9)

    plt.tight_layout()
    out = os.path.join(OUT_DIR, "dissociation_bias_vs_snrna.png")
    plt.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(fig)
    print("Saved:", out)


# =============================================================================
# Figure 3: Combinatorial Split-Pool Indexing Scaling (W^R Barcode Collisions)
# =============================================================================
def make_combinatorial_splitpool_scaling():
    fig, ax = plt.subplots(figsize=(6.8, 4.4), dpi=200)

    n_grid = np.logspace(2.5, 6.1, 250)  # 316 to 1.25M cells
    configs = [
        (2, "#DC2626", "--", "2 Rounds × 96 wells (B = 9,216 barcodes)"),
        (3, "#D97706", "-",  "3 Rounds × 96 wells (B = 884,736 barcodes)"),
        (4, "#2563EB", "-",  "4 Rounds × 96 wells (B = 84.9M barcodes)"),
    ]
    for r, col, ls, lbl in configs:
        coll = np.array([splitpool_collision_rate(n, 96, r) * 100.0 for n in n_grid])
        ax.semilogx(n_grid, coll, color=col, lw=2.4, ls=ls, label=lbl)

    ax.axhline(5.0, color="#16A34A", lw=1.2, ls=":")
    ax.text(1450, 7.2, "5% practical barcode collision ceiling", fontsize=7.9,
            fontweight="bold", color="#166534")

    c1m_r4 = splitpool_collision_rate(1_000_000, 96, 4) * 100.0
    c50k_r3 = splitpool_collision_rate(50_000, 96, 3) * 100.0
    ax.scatter([50_000, 1_000_000], [c50k_r3, c1m_r4], color=["#D97706", "#2563EB"],
               s=48, zorder=6, edgecolor="white", lw=1.0)
    ax.annotate(f"1,000,000 cells (4 rounds):\nOnly {c1m_r4:.2f}% barcode collisions\n— ZERO microfluidic chips!",
                xy=(1_000_000, c1m_r4), xytext=(1.5e4, 34.0),
                fontsize=8.0, fontweight="bold", color="#1E3A8A",
                arrowprops=dict(arrowstyle="->", color="#2563EB", lw=1.3),
                bbox=dict(boxstyle="round,pad=0.26", fc="#EFF6FF", ec="#93C5FD", lw=0.9))

    ax.set_xlim(300, 1.5e6)
    ax.set_ylim(-2, 106)
    ax.set_xlabel("Total Profiled Cells N in One Experiment (log scale)")
    ax.set_ylabel("Combinatorial Barcode Collision Rate  1 − e⁻ᴺ/ᴮ  (%)")
    ax.set_title("Combinatorial Split-Pool Indexing (sci-RNA-seq3 / Parse): Wᴿ Barcode Scaling", pad=10)
    ax.grid(True, which="major", linestyle="--", alpha=0.35)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(loc="upper left", frameon=True, facecolor="#F8FAFC", edgecolor="#CBD5E1", fontsize=7.9)

    plt.tight_layout()
    out = os.path.join(OUT_DIR, "combinatorial_splitpool_scaling.png")
    plt.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(fig)
    print("Saved:", out)


# =============================================================================
# Figure 4: Spliced vs. Unspliced RNA Velocity Phase Portrait
# =============================================================================
def make_splicing_velocity_phase_portrait():
    fig, ax = plt.subplots(figsize=(6.8, 4.4), dpi=200)

    alpha_on, beta, gamma, t_off = 2.0, 0.9, 0.5, 4.0
    t_on = np.linspace(0.0, t_off, 160)
    t_dn = np.linspace(t_off, t_off + 6.5, 160)

    on_pts = np.array([splicing_ode_point(t, alpha_on, beta, gamma, t_off) for t in t_on])
    dn_pts = np.array([splicing_ode_point(t, alpha_on, beta, gamma, t_off) for t in t_dn])

    u_on, s_on = on_pts[:, 0], on_pts[:, 1]
    u_dn, s_dn = dn_pts[:, 0], dn_pts[:, 1]

    # Steady-state diagonal u = (gamma / beta) * s
    s_line = np.linspace(0, 4.1, 100)
    ax.plot(s_line, (gamma / beta) * s_line, color="#475569", lw=1.6, ls="--",
            label="Steady State  u = (γ / β) s  (v = 0)")

    ax.plot(s_on, u_on, color="#16A34A", lw=2.6, label="Induction Phase  (ds/dt > 0, excess unspliced u)")
    ax.plot(s_dn, u_dn, color="#DC2626", lw=2.6, label="Repression Phase  (ds/dt < 0, excess spliced s)")

    # Directional arrowheads along the phase loop
    for idx in [35, 90]:
        ax.annotate("", xy=(s_on[idx + 4], u_on[idx + 4]), xytext=(s_on[idx], u_on[idx]),
                    arrowprops=dict(arrowstyle="->", color="#15803D", lw=2.0, mutation_scale=14))
    for idx in [25, 70]:
        ax.annotate("", xy=(s_dn[idx + 4], u_dn[idx + 4]), xytext=(s_dn[idx], u_dn[idx]),
                    arrowprops=dict(arrowstyle="->", color="#B91C1C", lw=2.0, mutation_scale=14))

    ax.scatter([0.0, s_on[-1]], [0.0, u_on[-1]], color=["#334155", "#7C3AED"],
               s=55, zorder=6, edgecolor="white", lw=1.0)
    ax.annotate("Gene OFF\n(u = 0, s = 0)", xy=(0.0, 0.0), xytext=(0.72, 0.14),
                fontsize=7.9, fontweight="bold", color="#334155",
                arrowprops=dict(arrowstyle="->", color="#475569", lw=1.1))
    ax.annotate("Switch-Off Peak\n(α → 0)", xy=(s_on[-1], u_on[-1]), xytext=(2.55, 2.28),
                fontsize=7.9, fontweight="bold", color="#5B21B6",
                arrowprops=dict(arrowstyle="->", color="#7C3AED", lw=1.2),
                bbox=dict(boxstyle="round,pad=0.22", fc="#F5F3FF", ec="#C4B5FD", lw=0.8))

    ax.text(1.05, 1.90, "ds/dt > 0\n(Transcribing ↑)", fontsize=8.3, fontweight="bold",
            color="#166534", ha="center",
            bbox=dict(boxstyle="round,pad=0.22", fc="#F0FDF4", ec="#86EFAC", lw=0.8))
    ax.text(2.85, 0.55, "ds/dt < 0\n(Degrading ↓)", fontsize=8.3, fontweight="bold",
            color="#991B1B", ha="center",
            bbox=dict(boxstyle="round,pad=0.22", fc="#FEF2F2", ec="#FCA5A5", lw=0.8))

    ax.set_xlim(-0.15, 4.15)
    ax.set_ylim(-0.12, 2.75)
    ax.set_xlabel("Mature Spliced mRNA Abundance s(t)  (Exonic Reads)")
    ax.set_ylabel("Nascent Unspliced Pre-mRNA u(t)  (Intronic Reads)")
    ax.set_title("Physical Kinetics of RNA Velocity: Spliced–Unspliced Phase Portrait", pad=10)
    ax.grid(True, linestyle="--", alpha=0.35)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(loc="upper left", frameon=True, facecolor="#F8FAFC", edgecolor="#CBD5E1", fontsize=7.8)

    plt.tight_layout()
    out = os.path.join(OUT_DIR, "splicing_velocity_phase_portrait.png")
    plt.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(fig)
    print("Saved:", out)


# =============================================================================
# Figure 5: Spatial Transcriptomics Frontier (Resolution vs. Gene Plexity)
# =============================================================================
def make_spatial_resolution_vs_genes():
    fig, ax = plt.subplots(figsize=(6.8, 4.6), dpi=200)

    # (name, res_um, genes, color, marker, tx, ty, ha)
    # Note: x-axis is inverted (95 um on left -> 0.06 um on right)
    platforms = [
        ("10x Visium\n(55 μm spots)",   55.0,  20000, "#2563EB", "s", 34.0,  9200, "center"),
        ("Slide-seqV2\n(10 μm beads)",  10.0,  20000, "#2563EB", "s",  8.5,  8800, "center"),
        ("10x Visium HD\n(2 μm bins)",   2.0,  20000, "#0891B2", "D",  2.2, 43000, "center"),
        ("Stereo-seq\n(0.5 μm DNBs)",    0.5,  20000, "#0891B2", "D",  0.38, 43000, "center"),
        ("NanoString CosMx\n(FFPE)",     0.20,  6000, "#7C3AED", "o",  0.55, 7600, "right"),
        ("10x Xenium\n(RCA, FFPE)",      0.22,  5000, "#7C3AED", "o",  0.95, 2500, "right"),
        ("MERFISH / seqFISH+\n(MHD4)",   0.12,  1000, "#DC2626", "^",  0.85, 1000, "right"),
    ]

    ax.axvspan(0.06, 0.35, color="#F5F3FF", alpha=0.65)
    ax.axvspan(0.35, 95.0, color="#EFF6FF", alpha=0.45)

    ax.axvline(10.0, color="#475569", lw=1.2, ls="--")
    ax.text(8.8, 420, "Single Cell\n(~10 μm)", ha="left", fontsize=7.9, fontweight="bold", color="#334155")
    ax.axvline(0.25, color="#7C3AED", lw=1.2, ls=":")
    ax.text(0.22, 420, "Optical Diffraction\n(~0.25 μm)", ha="left", fontsize=7.9, fontweight="bold", color="#5B21B6")

    for name, res, genes, col, mk, tx, ty, ha in platforms:
        ax.scatter([res], [genes], color=col, marker=mk, s=78, zorder=6, edgecolor="white", lw=1.0)
        ax.annotate(name, xy=(res, genes), xytext=(tx, ty),
                    ha=ha, va="center", fontsize=7.7, fontweight="bold", color=col,
                    arrowprops=dict(arrowstyle="->", color=col, lw=1.0, alpha=0.8))

    ax.scatter([], [], color="#2563EB", marker="s", s=55, label="Sequencing Array (20k Genes)")
    ax.scatter([], [], color="#0891B2", marker="D", s=55, label="Subcellular Array (20k Genes)")
    ax.scatter([], [], color="#7C3AED", marker="o", s=55, label="In Situ Padlock / RCA (FFPE)")
    ax.scatter([], [], color="#DC2626", marker="^", s=55, label="Combinatorial smFISH (MHD4)")

    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(95, 0.06)
    ax.set_ylim(280, 78000)
    ax.set_xlabel("Spatial Resolution / Spot Pitch (μm, log scale — finer resolution →)")
    ax.set_ylabel("Simultaneously Measured Genes (log scale)")
    ax.set_title("The Spatial Transcriptomics Frontier: Resolution vs. Gene Plexity", pad=10)
    ax.grid(True, which="major", linestyle="--", alpha=0.35)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.15), ncol=2,
              frameon=True, facecolor="#F8FAFC", edgecolor="#CBD5E1", fontsize=7.8)

    plt.tight_layout()
    out = os.path.join(OUT_DIR, "spatial_resolution_vs_genes.png")
    plt.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(fig)
    print("Saved:", out)


# =============================================================================
# Figure 6: Pooled Perturb-seq Lentiviral MOI Economics (Poisson Single-Guide)
# =============================================================================
def make_perturbseq_moi_and_optical_codebook():
    fig, ax = plt.subplots(figsize=(6.8, 4.4), dpi=200)

    moi = np.linspace(0.02, 2.0, 250)
    p0 = np.array([perturbseq_moi_metrics(m)["p0"] * 100.0 for m in moi])
    p1 = np.array([perturbseq_moi_metrics(m)["p1"] * 100.0 for m in moi])
    p2 = np.array([perturbseq_moi_metrics(m)["p2"] * 100.0 for m in moi])
    clean = np.array([perturbseq_moi_metrics(m)["clean_selected"] * 100.0 for m in moi])

    ax.axvspan(0.10, 0.30, color="#16A34A", alpha=0.12)
    ax.plot(moi, clean, color="#16A34A", lw=2.6, label="Single-Guide Purity Among Selected  P(k=1 | k≥1)")
    ax.plot(moi, p1,    color="#2563EB", lw=2.3, label="All Cells with 1 Guide  P(k=1)")
    ax.plot(moi, p2,    color="#DC2626", lw=2.3, ls="--", label="Multi-Guide Confounded  P(k≥2)")
    ax.plot(moi, p0,    color="#94A3B8", lw=1.8, ls=":", label="Uninfected (Killed by Puromycin)  P(k=0)")

    c02 = perturbseq_moi_metrics(0.20)["clean_selected"] * 100.0
    c10 = perturbseq_moi_metrics(1.00)["clean_selected"] * 100.0
    ax.scatter([0.20, 1.00], [c02, c10], color=["#16A34A", "#D97706"], s=48, zorder=6, edgecolor="white", lw=1.0)
    ax.annotate(f"Single-Gene Sweet Spot\n(MOI = 0.1–0.3):\n{c02:.0f}% of selected cells\ncarry exactly 1 sgRNA!",
                xy=(0.20, c02), xytext=(0.56, 84.0),
                fontsize=7.9, fontweight="bold", color="#166534",
                arrowprops=dict(arrowstyle="->", color="#16A34A", lw=1.2),
                bbox=dict(boxstyle="round,pad=0.26", fc="#F0FDF4", ec="#86EFAC", lw=0.9))

    ax.annotate(f"MOI = 1.0:\n42% of selected cells\nreceive ≥2 guides!",
                xy=(1.00, c10), xytext=(1.22, 62.0),
                fontsize=7.9, fontweight="bold", color="#991B1B",
                arrowprops=dict(arrowstyle="->", color="#DC2626", lw=1.2),
                bbox=dict(boxstyle="round,pad=0.24", fc="#FEF2F2", ec="#FCA5A5", lw=0.9))

    ax.set_xlim(0.0, 2.02)
    ax.set_ylim(0, 108)
    ax.set_xlabel("Lentiviral Multiplicity of Infection (MOI = mean guides / cell)")
    ax.set_ylabel("Cell Population Share / Purity (%)")
    ax.set_title("Pooled Perturb-seq Design: Poisson Single-Guide Trade-Off vs. MOI", pad=10)
    ax.grid(True, linestyle="--", alpha=0.35)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(loc="lower right", frameon=True, facecolor="#F8FAFC", edgecolor="#CBD5E1", fontsize=7.6)

    plt.tight_layout()
    out = os.path.join(OUT_DIR, "perturbseq_moi_and_optical_codebook.png")
    plt.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(fig)
    print("Saved:", out)


if __name__ == "__main__":
    make_rare_cell_atlas_sampling()
    make_dissociation_bias_vs_snrna()
    make_combinatorial_splitpool_scaling()
    make_splicing_velocity_phase_portrait()
    make_spatial_resolution_vs_genes()
    make_perturbseq_moi_and_optical_codebook()
    print("All 6 Lecture 6 Part 2 figures generated successfully!")
