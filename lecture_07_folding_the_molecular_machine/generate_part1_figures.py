#!/usr/bin/env python3
"""
Generate 4 standalone single-panel Part 1 biological mechanism figures for
Lecture 7: Folding the Molecular Machine (Protein 3D Conformation).
Strictly spoiler-free with respect to Practice 7 Homework Tasks 1-5:
- No 2D contact-map diagonal/anti-parallel sheet cheat sheets (HW Task 2 / Q3)
- No 6LU7 max B-factor residue index (HW Task 3)
- No Chain C N3 atom count (HW Task 4)
"""
import os
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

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
# 1. Marginal Protein Folding Stability: Gibbs-Helmholtz Curve (Heat & Cold Unfolding)
# -----------------------------------------------------------------------------
def make_folding_thermodynamics():
    fig, ax = plt.subplots(figsize=(6.8, 4.1))

    T_c = np.linspace(-15, 88, 350)
    T = T_c + 273.15
    # Typical globular protein parameters (folding dG = G_folded - G_unfolded < 0 when stable)
    Tm = 66.0 + 273.15
    dHm = -112.0  # kcal/mol at Tm (favorable folding enthalpy)
    dCp = -2.55   # kcal/(mol*K) (hydrophobic burial reduces heat capacity upon folding)
    dG = dHm * (1.0 - T / Tm) + dCp * ((T - Tm) - T * np.log(T / Tm))

    ax.axhspan(-16, 0, color="#f0fdf4", alpha=0.65, zorder=0)
    ax.axhspan(0, 14, color="#fef2f2", alpha=0.65, zorder=0)
    ax.axhline(0, color="#475569", linestyle="--", linewidth=1.4)

    ax.plot(T_c, dG, color="#2563eb", linewidth=2.8, label=r"$\Delta G_{\mathrm{fold}}(T) = G_{\mathrm{native}} - G_{\mathrm{unfolded}}$")

    # Mark physiological 37 C and Tm
    idx37 = np.argmin(np.abs(T_c - 37.0))
    ax.scatter([37.0, 66.0], [dG[idx37], 0.0], color=["#16a34a", "#dc2626"], s=68, zorder=6, edgecolor="white", lw=1.2)
    # Find cold denaturation root
    cold_idx = np.argmin(np.abs(dG[:120]))
    T_cold = T_c[cold_idx]
    ax.scatter([T_cold], [0.0], color="#0284c7", s=64, zorder=6, edgecolor="white", lw=1.2)

    ax.annotate(f"Physiological 37 °C\nΔG ≈ {dG[idx37]:.1f} kcal/mol\n(≈ 3–5 H-bonds margin!)",
                xy=(37.0, dG[idx37]), xytext=(48.0, -13.2),
                arrowprops=dict(arrowstyle="->", color="#15803d", lw=1.3),
                fontsize=8.3, fontweight="bold", color="#15803d")

    ax.annotate("Heat denaturation\n(T_m = 66 °C, ΔG = 0)",
                xy=(66.0, 0.0), xytext=(50.0, 6.8),
                arrowprops=dict(arrowstyle="->", color="#b91c1c", lw=1.3),
                fontsize=8.3, fontweight="bold", color="#b91c1c")

    ax.annotate(f"Cold denaturation\n(T ≈ {T_cold:.0f} °C, hydrophobic\nΔC_p weakens water cages)",
                xy=(T_cold, 0.0), xytext=(-12.0, 6.2),
                arrowprops=dict(arrowstyle="->", color="#0369a1", lw=1.3),
                fontsize=8.1, fontweight="bold", color="#0369a1")

    ax.text(24.0, -1.2, "NATIVE FOLDED ZONE (ΔG < 0)", ha="center", va="top",
            fontsize=8.3, fontweight="bold", color="#166534")
    ax.text(24.0, 1.2, "UNFOLDED / DENATURED ZONE (ΔG > 0)", ha="center", va="bottom",
            fontsize=8.3, fontweight="bold", color="#991b1b")

    ax.set_xlim(-15, 88)
    ax.set_ylim(-15.5, 12.5)
    ax.set_xlabel("Temperature  T (°C)")
    ax.set_ylabel("Folding Free Energy  ΔG_fold (kcal/mol)")
    ax.set_title("Marginal Stability of Globular Proteins (Gibbs–Helmholtz Curve)", pad=10)
    ax.grid(True, linestyle="--", alpha=0.3, color="#94a3b8")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(loc="lower left", frameon=True, facecolor="white", edgecolor="#cbd5e1", fontsize=8.3)
    save_fig(fig, "part1_folding_thermodynamics.png")


# -----------------------------------------------------------------------------
# 2. Debye-Waller Thermal Attenuation exp(-B / (2 d^2)) Across Resolution d
# -----------------------------------------------------------------------------
def make_thermal_bfactor_debye():
    fig, ax = plt.subplots(figsize=(6.8, 4.1))

    d = np.linspace(1.1, 4.5, 300)
    curves = [
        (15,  "#16a34a", "-",  "B = 15 Å²  (Rigid core, σ_u = 0.44 Å)"),
        (30,  "#2563eb", "-",  "B = 30 Å²  (Ordered helix/sheet, σ_u = 0.62 Å)"),
        (60,  "#ea580c", "--", "B = 60 Å²  (Flexible surface loop, σ_u = 0.87 Å)"),
        (120, "#dc2626", "-.", "B = 120 Å² (Disordered loop/tail, σ_u = 1.23 Å)"),
    ]
    for B, col, ls, lbl in curves:
        # Intensity attenuation I/I0 = exp(-2 * B * (sin(theta)/lambda)^2) = exp(-B / (2 d^2))
        att = np.exp(-B / (2.0 * d**2)) * 100.0
        ax.plot(d, att, color=col, linestyle=ls, linewidth=2.4, label=lbl)

    ax.axvline(2.16, color="#0f172a", linestyle=":", linewidth=1.6)
    ax.text(2.22, 62, "6LU7 X-ray\nresolution\nd = 2.16 Å", ha="left", va="center",
            fontsize=8.1, fontweight="bold", color="#0f172a",
            bbox=dict(boxstyle="round,pad=0.25", facecolor="#f8fafc", edgecolor="#94a3b8"))

    # Highlight drastic drop at d=2.16 for B=120
    att120 = np.exp(-120.0 / (2.0 * 2.16**2)) * 100.0
    ax.scatter([2.16], [att120], color="#dc2626", s=58, zorder=6, edgecolor="white", lw=1.0)
    ax.annotate(f"B = 120 Å² at 2.16 Å:\nonly {att120:.4f}% Bragg intensity\n→ mobile loop vanishes!",
                xy=(2.16, att120), xytext=(2.68, 8.0),
                arrowprops=dict(arrowstyle="->", color="#b91c1c", lw=1.3),
                fontsize=8.1, fontweight="bold", color="#b91c1c",
                bbox=dict(boxstyle="round,pad=0.24", facecolor="#fef2f2", edgecolor="#fca5a5"))

    ax.set_xlim(1.1, 4.5)
    ax.set_ylim(-5, 105)
    ax.set_xlabel("Crystallographic Bragg Spacing / Resolution  d (Å)")
    ax.set_ylabel("Retained Bragg Intensity  exp(−B / 2d²) (%)")
    ax.set_title("Debye–Waller Thermal Disorder: Why Mobile Loops Disappear in X-Ray", pad=10)
    ax.grid(True, linestyle="--", alpha=0.3, color="#94a3b8")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(loc="upper left", frameon=True, facecolor="white", edgecolor="#cbd5e1", fontsize=7.8)
    save_fig(fig, "part1_thermal_bfactor_debye.png")


# -----------------------------------------------------------------------------
# 3. SARS-CoV-2 Mpro (306 aa, 6LU7) 3-Domain & Catalytic Dyad Architecture
# -----------------------------------------------------------------------------
def make_mpro_domain_architecture():
    from matplotlib.patches import Rectangle
    fig, ax = plt.subplots(figsize=(7.2, 3.6))

    # Backbone horizontal line
    ax.plot([1, 306], [0.52, 0.52], color="#64748b", linewidth=3.2, zorder=1)

    domains = [
        (8,   100, "#dbeafe", "#2563eb", "Domain I\n(aa 8–101)\nβ-barrel 1"),
        (103, 184, "#dcfce7", "#16a34a", "Domain II\n(aa 102–184)\nβ-barrel 2"),
        (186, 199, "#fef9c3", "#ca8a04", "L"),
        (202, 306, "#f3e8ff", "#7c3aed", "Domain III\n(aa 201–306)\n5-Helix Dimerizer"),
    ]
    for x0, x1, fc, ec, lbl in domains:
        box = Rectangle((x0, 0.34), x1 - x0, 0.36,
                        facecolor=fc, edgecolor=ec, linewidth=2.2, zorder=2)
        ax.add_patch(box)
        fs = 7.6 if (x1 - x0) < 25 else 8.6
        ax.text((x0 + x1) / 2, 0.52, lbl, ha="center", va="center",
                fontsize=fs, fontweight="bold", color="#0f172a", zorder=3)

    # Small label above loop
    ax.text(192.5, 0.72, "Loop\n185–200", ha="center", va="bottom",
            fontsize=7.3, fontweight="bold", color="#a16207")

    # Mark catalytic dyad His41 and Cys145
    ax.scatter([41, 145], [0.70, 0.70], color="#dc2626", s=82, zorder=5, edgecolor="white", lw=1.3)
    ax.annotate("His41 (General base)\ndeprotonates Cys145",
                xy=(41, 0.72), xytext=(55, 0.94),
                arrowprops=dict(arrowstyle="->", color="#b91c1c", lw=1.4),
                ha="center", fontsize=8.3, fontweight="bold", color="#b91c1c")
    ax.annotate("Cys145 (Catalytic thiolate −S⁻)\nnucleophilic attack & covalent N3",
                xy=(145, 0.72), xytext=(222, 0.94),
                arrowprops=dict(arrowstyle="->", color="#b91c1c", lw=1.4),
                ha="center", fontsize=8.3, fontweight="bold", color="#b91c1c")

    # Active-site cleft bracket below Domain I/II interface
    ax.annotate("", xy=(14, 0.25), xytext=(180, 0.25),
                arrowprops=dict(arrowstyle="<->", color="#ea580c", lw=1.9))
    ax.text(97, 0.20, "Substrate Cleft (P1-Gln ↓)\nbound by peptidomimetic N3",
            ha="center", va="top", fontsize=8.1, fontweight="bold", color="#c2410c")

    # Dimerization bracket below Domain III
    ax.annotate("", xy=(204, 0.25), xytext=(304, 0.25),
                arrowprops=dict(arrowstyle="<->", color="#7c3aed", lw=1.9))
    ax.text(254, 0.20, "Obligate Homodimer (~68 kDa)\nmonomer is inactive!",
            ha="center", va="top", fontsize=8.0, fontweight="bold", color="#6d28d9")

    ax.text(0, 0.52, "N ", ha="right", va="center", fontsize=9.5, fontweight="bold", color="#0f172a")
    ax.text(308, 0.52, " C (306)", ha="left", va="center", fontsize=8.8, fontweight="bold", color="#0f172a")

    ax.set_xlim(-14, 338)
    ax.set_ylim(0.02, 1.12)
    ax.axis("off")
    ax.set_title("SARS-CoV-2 Main Protease (Mpro / 6LU7): 3-Domain Fold & Catalytic Dyad", pad=8)
    save_fig(fig, "part1_mpro_domain_architecture.png")


# -----------------------------------------------------------------------------
# 4. Stokes-Einstein Rotational Tumbling & Solution NMR vs. Cryo-EM Size Regimes
# -----------------------------------------------------------------------------
def make_nmr_tumbling_noe_physics():
    fig, ax = plt.subplots(figsize=(6.8, 4.1))

    mw = np.logspace(np.log10(5), np.log10(600), 300)  # kDa
    # Empirical globular protein rotational correlation time in water at 25 C: tau_c ~ 0.6 ns / kDa
    tau_c = 0.60 * mw

    ax.axvspan(5, 30, color="#eff6ff", alpha=0.65, zorder=0)
    ax.axvspan(30, 100, color="#fefce8", alpha=0.70, zorder=0)
    ax.axvspan(100, 600, color="#f5f3ff", alpha=0.65, zorder=0)

    ax.loglog(mw, tau_c, color="#2563eb", linewidth=2.6,
              label=r"Stokes–Einstein tumbling: $\tau_c = 4\pi\eta r^3 / (3 k_B T) \propto \mathrm{MW}$")

    landmarks = [
        (8.6,   0.60*8.6,   "#16a34a", "Ubiquitin (1D3Z)\n8.6 kDa · τ_c ≈ 5 ns\nSharp HSQC + NOE", (11, 2.3)),
        (68.0,  0.60*68.0,  "#d97706", "SARS-CoV-2 Mpro dimer\n68 kDa · τ_c ≈ 41 ns\nNeeds X-ray or ²H-TROSY", (20, 92)),
        (380.0, 0.60*380.0, "#7c3aed", "TRPV1 tetramer (3J5P)\n~380 kDa · NMR-invisible\nPrime Cryo-EM target!", (135, 34)),
    ]
    for x, y, col, txt, (tx, ty) in landmarks:
        ax.scatter([x], [y], color=col, s=75, zorder=6, edgecolor="white", lw=1.2)
        ax.annotate(txt, xy=(x, y), xytext=(tx, ty),
                    arrowprops=dict(arrowstyle="->", color=col, lw=1.3),
                    fontsize=8.0, fontweight="bold", color=col)

    ax.text(11.5, 420, "Standard NMR\n(<30 kDa)", ha="center", va="top",
            fontsize=8.2, fontweight="bold", color="#1d4ed8")
    ax.text(55.0, 420, "²H-TROSY\n(30–100 kDa)", ha="center", va="top",
            fontsize=8.2, fontweight="bold", color="#a16207")
    ax.text(260.0, 420, "Cryo-EM Regime\n(>100 kDa)", ha="center", va="top",
            fontsize=8.2, fontweight="bold", color="#6d28d9")

    ax.set_xlim(5, 600)
    ax.set_ylim(1.5, 520)
    ax.set_xlabel("Macromolecular Complex Mass  MW (kDa, log scale)")
    ax.set_ylabel("Rotational Correlation Time  τ_c (ns, log scale)")
    ax.set_title("Brownian Tumbling Sets the Solution-NMR Size Wall (T₂ Broadening)", pad=10)
    ax.grid(True, which="major", linestyle="--", alpha=0.35, color="#94a3b8")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(loc="lower right", frameon=True, facecolor="white", edgecolor="#cbd5e1", fontsize=8.0)
    save_fig(fig, "part1_nmr_tumbling_noe_physics.png")


if __name__ == "__main__":
    make_folding_thermodynamics()
    make_thermal_bfactor_debye()
    make_mpro_domain_architecture()
    make_nmr_tumbling_noe_physics()
    print("All 4 Lecture 7 Part 1 standalone plots generated.")
