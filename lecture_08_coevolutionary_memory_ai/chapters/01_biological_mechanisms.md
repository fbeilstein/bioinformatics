:::titlepage
[[top]]
Part 1

[[title]]
Biological Mechanisms

[[subcaption]]
Thermodynamic Folding Cliffs &amp; Global Epistasis · 3D Compensatory Co-Evolution · Purifying Selection &amp; Boltzmann Ensembles · `avGFP`, `GB1` &amp; `BRCA1` · Mutagenesis &amp; Display Biology · Microbial Metagenomes
:::

---

# Biological Roadmap: From Molecular Evolution to Protein AI

Every high-throughput assay in Part 2 (`epPCR`, `NNK`, silicon oligo pools, `FACS-seq`, `Phage Display`, `VAMP-seq`, `BRCA1 SGE`, `MGnify`) and every sequence model in Parts 3–4 (`Potts J_{ij}`, `Multi-Head Attention`, `MLM`, `APC`, `ESMFold`) decodes **six physical and evolutionary mechanisms**:

:::static-diagram { width=96% center }
{
  "nodes": [
    { "id": "stab", "label": "Marginal Stability\nΔG_wt ≈ −4 kcal/mol\n& Folding Cliffs",      "x": 15,  "y": 30, "width": 175, "height": 74, "style": "fill: #2563EB; color: #fff;" },
    { "id": "epi",  "label": "3D Epistasis\n< 8 Å Contacts &\nCompensatory Swaps",          "x": 225, "y": 30, "width": 175, "height": 74, "style": "fill: #7C3AED; color: #fff;" },
    { "id": "sel",  "label": "Purifying Selection\n3.8 Gyr Filter &\nBoltzmann Balance",     "x": 435, "y": 30, "width": 175, "height": 74, "style": "fill: #D97706; color: #fff;" },
    { "id": "hero", "label": "Hero Proteins\navGFP · GB1\n& Human BRCA1",                   "x": 645, "y": 30, "width": 170, "height": 74, "style": "fill: #16A34A; color: #fff;" },
    { "id": "mut",  "label": "Mutagenesis & Link\nCodons · epPCR\nFACS · Phage · HDR",      "x": 850, "y": 30, "width": 175, "height": 74, "style": "fill: #0891B2; color: #fff;" },
    { "id": "meta", "label": "Microbial Biosphere\n>2.4B Metagenomes\n& Clade Structure",    "x": 1060,"y": 30, "width": 175, "height": 74, "style": "fill: #DC2626; color: #fff;" }
  ],
  "links": [
    { "from": "stab", "to": "epi"  },
    { "from": "epi",  "to": "sel"  },
    { "from": "sel",  "to": "hero" },
    { "from": "hero", "to": "mut"  },
    { "from": "mut",  "to": "meta" }
  ]
}
:::

:::matrix { .cards cols="1fr 1fr 1fr" gap="18px" }
[[0,0]]{ .purple }
### 1. Thermodynamics &amp; Epistasis
Marginal folding stability produces **nonlinear unfolding cliffs** (global epistasis), while direct `< 8 Å` contacts drive **compensatory 3D co-evolution**.

[[0,1]]{ .orange }
### 2. Natural Selection &amp; Model Folds
3.8 billion years of purifying selection turns homologous sequences into an evolutionary **Boltzmann ensemble**, tested on **`avGFP`**, **`GB1`**, and **`BRCA1`**.

[[0,2]]{ .teal }
### 3. Library Biology &amp; Dark Matter
Genetic-code skew, **`epPCR`** loads, physical **genotype–phenotype links**, and **unculturable metagenomes** feed both experimental DMS and Protein Language Models.
:::

---
# Marginal Stability &amp; the Cooperative Unfolding Transition

:::matrix { cols="1.05fr 0.95fr" gap="24px" }
[[0,0]]
Why do natural globular proteins hover barely above their unfolding threshold ($\Delta G_{\text{wt}} \approx -2\text{ to }-10\text{ kcal/mol}$ — equivalent to only a few hydrogen bonds)?

- **Diminishing evolutionary returns:** Once `~95–99%` of translated chains fold properly, purifying selection stops rewarding extra stability — and excess rigidity can even slow catalytic conformational motion.
- **All-or-nothing cooperativity:** Because hydrophobic packing and hydrogen-bond networks stabilize one another mutually, losing part of a fold destabilizes the rest — producing razor-sharp **sigmoidal denaturation transitions** against heat or denaturant (`GdnHCl`).
- **Two-state statistical mechanics:** Under thermal equilibrium between folded ($F$, energy $\varepsilon_F$) and unfolded ($U$, energy $\varepsilon_U$) ensembles, occupancy follows the Boltzmann weights $e^{-\beta \varepsilon}$ ($\beta = 1/RT$, with $RT = 0.592\text{ kcal/mol}$ at `298 K`):
  $$f_{\text{folded}}(\Delta G) = \frac{e^{-\beta \varepsilon_F}}{e^{-\beta \varepsilon_F} + e^{-\beta \varepsilon_U}} = \frac{1}{1 + \exp(\Delta G / RT)}$$

[[0,1]]
![Cooperative thermal and GdnHCl protein denaturation curves](lecture_08_coevolutionary_memory_ai/images/tb_lehninger_denaturation.png){ width=96% center }
<p class="credit">Cooperative thermal (a) and GdnHCl (b) unfolding transitions of RNase A and apomyoglobin (Lehninger 8th Ed., Fig. 4-24).</p>

![Boltzmann states and weights diagram](lecture_08_coevolutionary_memory_ai/images/tb_phillips_boltzmann.png){ width=84% center }
<p class="credit">Two-state Boltzmann statistical weights e^(-βε) govern equilibrium state occupancy (Phillips et al., 2nd Ed., Fig. 6.3B).</p>
:::

---
# Global Epistasis: Two Buffered Hits Collapse the Fold

:::matrix { cols="1.06fr 0.94fr" gap="22px" }
[[0,0]]
Typical missense mutations destabilize a protein by $\Delta\Delta G \approx +1\text{ to }+2\text{ kcal/mol}$. Even when two distant residues **never touch in 3D** ($\Delta\Delta G_{\text{int}} = 0$), the nonlinear Boltzmann curve generates dramatic **global (nonspecific) epistasis**:

![Two-state Boltzmann global epistasis cliff](lecture_08_coevolutionary_memory_ai/images/part1_global_epistasis_cliff.png){ width=98% center }
<p class="credit">Additive free-energy hits (ΔΔG_A = ΔΔG_B = +2.3 kcal/mol, ΔΔG_int = 0) stay buffered singly yet plunge together over ΔG = 0.</p>

[[0,1]]
![Empirical Hsp90 distribution of fitness effects](lecture_08_coevolutionary_memory_ai/images/tb_futuyma_dfe_hsp90.png){ width=96% center }
<p class="credit">Empirical DMS fitness spectrum of 560 yeast Hsp90 variants: synonymous (blue), stop codons (red), and bimodal missense (green) (Futuyma 4th Ed., Fig. 4.17A).</p>

- **Threshold buffering &amp; bimodal landscapes:** Variants on the folded plateau stay bright/active (`s ≈ 0`), whereas crossing $\Delta G > 0$ sends the chain straight to unfolding and cellular loss — explaining bimodal DMS distributions (`Hsp90`, `avGFP`) and why **monotonic rank correlation (`Spearman ρ`)** outshines linear correlation across steep cliffs!
:::

---
# Structural Anatomy of Destabilization &amp; Long-Range Contacts

Why do single amino-acid changes routinely cost `+2 to +5 kcal/mol` inside a folded core yet cost `~0 kcal/mol` on an exposed loop — and how do distant sequence positions interact?

:::matrix { .cards .compact cols="1fr 1fr" gap="22px" }
[[0,0]]{ .orange }
#### Core Cavities &amp; Broken Hydrogen-Bond Networks
![Wild-type vs D67H human lysozyme superposition](lecture_08_coevolutionary_memory_ai/images/tb_voet_lysozyme_mut.png){width=61}
<p class="credit">Superposition of wild-type (gray) and D67H mutant human lysozyme showing 11 Å loop shifts (Voet 4th Ed., Fig. 9-36).</p>

- Replacing `Asp67 → His` severs an internal H-bond network stabilizing lysozyme's $\beta$-domain, displacing nearby loops up to **`11 Å`** and lowering $T_m$ by **`> 10 °C`**.
- Conversely, burying a polar group without a partner (`Ile56 → Thr`) or introducing steric bulk into a packed core forces unfolding or aggregation.

[[0,1]]{ .blue }
#### Long-Range Spatial Pairs ($|i - j| \gg 1,\; d < 8\text{ Å}$)
![Myoglobin long-range ion pairs Lys77-Glu18 and Arg45-Asp60](lecture_08_coevolutionary_memory_ai/images/tb_voet_ionpairs.png){ width=78% center }
<p class="credit">Oppositely charged myoglobin side chains far apart in sequence closely pack in 3D ion pairs (Voet 4th Ed., Fig. 8-57).</p>

- Folding brings sequence-distant residues — such as **`Glu18 ↔ Lys77`** (`59` residues apart) and **`Arg45 ↔ Asp60`** — into sub-`4 Å` electrostatic or van der Waals contact.
- Mutating either partner leaves an unpaired buried charge or steric clash unless its **3D neighbor** mutates in concert!
:::

---
# Specific 3D Epistasis &amp; Rugged Adaptive Landscapes

When two mutated residues directly contact in 3D ($d(C_{\beta,i}, C_{\beta,j}) < 8\text{ Å}$), their free energies are **no longer additive**: $\Delta\Delta G_{AB} = \Delta\Delta G_A + \Delta\Delta G_B + \Delta\Delta G_{\text{int}}$, with $\Delta\Delta G_{\text{int}} \ne 0$.

:::matrix { cols="1.05fr 0.95fr" gap="22px" }
[[0,0]]
![Wright adaptive fitness landscape](lecture_08_coevolutionary_memory_ai/images/tb_futuyma_wright_landscape.png){width=91}
<p class="credit">Sewall Wright adaptive fitness landscapes showing smooth slopes, local optima, and fitness valleys separating peaks (Futuyma 4th Ed., Fig. 5.25).</p>

- **Fitness valleys &amp; sign epistasis:** Moving from one stable 3D packing state (`Gly + Trp`) to its swapped mirror (`Trp + Gly`) crosses a **deep lethal valley** (`Trp + Trp` steric clash or `Gly + Gly` cavity).
- **Specific vs. global epistasis:** Unlike nonspecific folding cliffs ($\Delta\Delta G_{\text{int}} = 0$), **specific epistasis** ($\Delta\Delta G_{\text{int}} \ne 0$) pinpoints physical 3D contacts directly in sequence space.

[[0,1]]
![Vertebrate rhodopsin epistasis mapped onto phylogeny](lecture_08_coevolutionary_memory_ai/images/tb_futuyma_rhodopsin_epistasis.png){width=89}
<p class="credit">Ancestral reconstruction of vertebrate rhodopsins: deep-sea blue shift (501 → 486 nm) requires synergistic epistasis among P194R, N195A, and A292S (Futuyma 4th Ed., Fig. 16.20).</p>

- **Empirical evolutionary synergy:** In conger-eel visual opsin, inserting `A292S` alone fails to shift spectral sensitivity (`501 nm`) — only the **epistatic triad** (`P194R + N195A + A292S`) shifts absorption to dim-light `486 nm`!
:::

---

# Compensatory Co-Evolution: Direct Couplings vs. Transitive Ghosts

Over millions of years, natural selection preserves a protein's 3D fold by fixing **compensatory double swaps** across touching residue pairs (`+ / −` $\to$ `− / +`, or `small / bulky` $\to$ `bulky / small`). Yet extracting true 3D contacts from aligned homologs faces a subtle statistical trap:

:::matrix { cols="0.88fr 1.12fr" gap="24px" }
[[0,0]]
- **Why single-site models fail:** Column-independent profiles treat every position as an isolated variable ($P(\mathbf{x}) = \prod_i P_i(x_i)$), completely erasing paired compensatory constraints between contacting sites $(i, j)$.
- **The transitive correlation trap:** If residue `1` touches residue `2` (`< 8 Å`), and residue `2` touches residue `3` (`< 8 Å`), co-evolution along `1 ↔ 2` and `2 ↔ 3` makes sites `1` and `3` strongly correlated in a multiple sequence alignment — even though `1` and `3` sit **`> 14 Å` apart**!
- **Global disentanglement:** Separating direct 3D couplings (`1 ↔ 2`, `2 ↔ 3`) from indirect transitive ghosts (`1 ⋯ 3`) motivates global inverse statistical mechanics (**Potts $J_{ij}$**), **multi-head self-attention**, and **Average Product Correction (`APC`)** in Part 3.

[[0,1]]
![Direct 3D spatial coupling vs transitive indirect correlation](lecture_08_coevolutionary_memory_ai/images/part1_direct_vs_indirect_coevolution.png){ width=98% center }
<p class="credit">Local pairwise Mutual Information (MI) scores the non-contacting pair (1, 3) as a false-positive ghost, whereas global Potts / Attention models isolate true direct contacts.</p>
:::

---
# Interactive Lab: Folding Cliffs, 3D Epistasis &amp; `epPCR` Load

<div style="float: right; width: 65%; margin-left: 18px; margin-bottom: 6px;">
<iframe src="lecture_08_coevolutionary_memory_ai/demo/coevolution_epistasis_lab.html" style="width: 100%; height: 530px; border: 1px solid var(--border-color); border-radius: 10px; background: var(--secondary-bg);" title="Interactive Folding Epistasis and Mutagenesis Lab"></iframe>
<div style="text-align: right; margin-top: 4px; font-size: 0.78em;"><a href="lecture_08_coevolutionary_memory_ai/demo/coevolution_epistasis_lab.html" target="_blank" style="color: var(--accent-color); text-decoration: none; font-weight: 600;">Open Fullscreen Lab ↗</a></div>
</div>

Explore both biological mechanisms hands-on:

- **Tab 1 — Folding Cliff &amp; 3D Epistasis:**
  - Start with **`Global Cliff (0 coupling)`**: two individually benign hits (`+2.3 kcal/mol` each, `95%` folded alone) collapse to `27%` together with $\Delta\Delta G_{\text{int}} = 0$.
  - Switch to **`3D Compensatory Rescue`** ($\Delta\Delta G_{\text{int}} = -3.8$) to watch two lethal single mutants rescue each other back onto the folded plateau!
  - Try **`Hyper-Stable Buffer`** ($\Delta G_{\text{wt}} = -6.5$) to see why thermostable scaffolds tolerate higher mutational loads.
- **Tab 2 — `epPCR` Poisson Load &amp; Codon Skew:**
  - Compare **`Singles Peak (λ = 1.0)`** (`36.8%` singles max) against **`avGFP epPCR (λ = 3.7)`** (`88.4%` multi-mutants).
  - Toggle **`NNN` → `NNK` → `Silicon Oligo`** to inspect `6:1 → 3:1 → 1:1` amino-acid skew and premature stop-codon waste!

---

# 3.8 Billion Years of Purifying Selection Across the Proteome

Nature has run a continuous, massively parallel mutagenesis experiment across trillions of organisms for `3.8` billion years. Every living sequence in today's databases is a **survivor** of **purifying (negative) selection**:

:::matrix { cols="1.05fr 0.95fr" gap="24px" }
[[0,0]]
![Proteome-wide dN/dS distribution across 15350 human-mouse genes](lecture_08_coevolutionary_memory_ai/images/tb_futuyma_dnds.png){ width=96% center }
<p class="credit">Distribution of dN/dS ratios across 15,350 human–mouse orthologs: almost the entire proteome sits well below dN/dS = 1 (Futuyma 4th Ed., Fig. 7.21).</p>

- **Overwhelming purifying filter:** Across `15,350` mammalian protein-coding genes, nonsynonymous substitutions ($d_N$) are purged dramatically faster than synonymous neutral changes ($d_S$), clustering at **$d_N / d_S \approx 0.05\text{–}0.25$**.

[[0,1]]
![Relative evolutionary rates across pseudogenes, introns, and coding DNA](lecture_08_coevolutionary_memory_ai/images/tb_futuyma_site_rates.png){ width=92% center }
<p class="credit">Functional purifying constraint slows human–chimp substitution rates ~4-fold inside coding exons relative to unconstrained pseudogenes (Futuyma 4th Ed., Fig. 7.19).</p>

- **Site-specific conservation fingerprints:** Purifying selection acts unequally along a single polypeptide — locking catalytic triads, prosthetic pockets, and buried hydrophobic cores in place while permitting neutral drift across flexible surface loops.
:::

---

# The Mutation–Selection Boltzmann Bridge &amp; Its Natural Limits

Under population-genetic mutation–selection equilibrium ($N_e s$ balance), the steady-state probability $P(\mathbf{x})$ of observing protein sequence $\mathbf{x}$ across natural homologs maps directly onto its thermodynamic fitness landscape:

:::matrix { cols="1.10fr 0.90fr" gap="24px" }
[[0,0]]
![Boltzmann mutation-selection equilibrium linking log-odds to folding stability](lecture_08_coevolutionary_memory_ai/images/part1_boltzmann_selection_landscape.png){ width=98% center }
<p class="credit">Under mutation–selection balance, evolutionary log-odds scores track folding destabilization ΔΔG across buried cores, secondary structures, and tolerant surface loops.</p>

[[0,1]]
- **Evolutionary Boltzmann ensemble:** Variants with higher fitness $F(\mathbf{x})$ fix exponentially more often than destabilized variants ($\propto e^{2 N_e F(\mathbf{x})}$). Because loss of fold stability lowers cellular fitness, evolutionary log-odds scale directly with physical stability:
  $$\log\frac{P(\mathbf{x}^{\text{mut}})}{P(\mathbf{x}^{\text{wt}})} \propto -\Delta\Delta G_{\text{fold}}$$
- **Why natural likelihood is powerful — and where it stops:**
  - **Excels** at zero-shot scoring of **structural stability**, conserved catalytic sites, and clinical loss-of-function variants without ever seeing 3D coordinates!
  - **Cannot guess non-natural goals:** Engineering an enzyme for a synthetic xenobiotic substrate, a shifted fluorescence wavelength, or a novel therapeutic antibody target still requires experimental **`DBTL` DMS** selection.
:::

---
# `avGFP` (`1EMA`) &amp; Autocatalytic Chromophore Chemistry


:::matrix { cols="80/20" gap="10px" }
[[0,0]]{.wrap}
<div class="float-left" style="width: 50%;">
![Aequorea victoria jellyfish and GFP beta-barrel structure](lecture_08_coevolutionary_memory_ai/images/tb_lehninger_gfp_barrel.png){width=100}
<p class="credit">Bioluminescent Aequorea victoria (a) and avGFP's rigid 11-strand β-barrel shielding its central chromophore (b) (Lehninger 8th Ed., Fig. 9-16a,b).</p>
</div>
Green Fluorescent Protein from the bioluminescent jellyfish *Aequorea victoria* (`avGFP`, `238 aa`) is the classic benchmark of Deep Mutational Scanning — and a vivid lesson in **post-translational biochemistry**.

- **Rigid protective cage:** Eleven antiparallel $\beta$-strands enclose a central coaxial $\alpha$-helix, sealing the fluorophore away from water quenching.
- **Autocatalytic maturation (no cofactor besides $\ce{O2}$):** Catalytic residues **`Arg96`** and **`Glu222`** drive backbone cyclization, dehydration, and oxidation (alongside N-terminal `Met1` cleavage):
  $$\text{Ser65–Tyr66–Gly67} + \ce{O2} \xrightarrow{\text{Arg96, Glu222}} \text{CRO 66} + \ce{H2O} + \ce{H2O2}$$
- **Modeling blind spot:** Single-sequence structure predictors (`ESMFold`) only model standard linear peptide backbones — explaining local geometry distortion at cyclized **`CRO 66`**, whereas mutations destabilizing the barrel darken fluorescence abruptly.

[[0,1]]
![Autocatalytic Ser65-Tyr66-Gly67 chromophore cyclization mechanism](lecture_08_coevolutionary_memory_ai/images/tb_lehninger_gfp_chromophore.png){width=100}
<p class="credit">Intramolecular cyclization, dehydration, and O2-dependent oxidation forming the mature CRO 66 fluorophore (Lehninger 8th Ed., Fig. 9-16c).</p>
:::

---

# Streptococcal `GB1` (`1PGA`) &amp; 3D Fold Recovery

Unlike `238 aa` `avGFP`, the immunoglobulin-binding **B1 domain of streptococcal Protein G (`GB1`, `56 aa`)** is tiny enough for **exhaustive combinatorial double-mutant scans**:

:::matrix { cols="0.72fr 1.28fr" gap="26px" }
[[0,0]]
![NMR 3D structure of Protein GB1](lecture_08_coevolutionary_memory_ai/images/tb_voet_gb1.png){ width=76% center }
<p class="credit">Compact 56-residue fold of Protein GB1: a 4-stranded mixed β-sheet packed tightly against one α-helix (Voet 4th Ed., Fig. 9-6).</p>

[[0,1]]
- **Tight hydrophobic core:** `GB1` packs a single $\alpha$-helix diagonally across a 4-stranded $\beta$-sheet around an interlocking core (**`Tyr3 – Leu5 – Phe30 – Trp43 – Val54`**) with zero disulfide bonds and zero post-translational cyclization.
- **Proof that epistasis encodes 3D structure:** Assaying **`536,944` pairwise double mutants** (`>96%` of all possible pairs across `56` residues) by IgG binding proved that pairs showing strong specific epistasis ($\Delta\Delta G_{\text{int}} \ne 0$) correspond overwhelmingly to physical `< 8 Å` contacts — enabling *de novo* 3D fold reconstruction directly from fitness measurements!
- **Clean single-chain folding benchmarks:** Alongside unmodified compact domains like **Ubiquitin (`1UBQ`, `76 aa`)** and **Crambin (`1CRN`, `46 aa`)**, `GB1` represents an ideal standard-backbone fold where sequence-to-structure language models face no chromophore chemistry artifacts.
:::

---

# Human `BRCA1`, Cryptic Splicing &amp; the `VUS` Bottleneck

Clinical genome sequencing uncovers thousands of rare human missense variants (`MAF < 1%`) in cancer-susceptibility genes such as **`BRCA1`** — most classified as **Variants of Uncertain Significance (`VUS`)**:

:::matrix { cols="1.15fr 0.85fr" gap="22px" }
[[0,0]]
![Exonic nucleotide substitutions creating cryptic splice sites or exon skipping](lecture_08_coevolutionary_memory_ai/images/tb_strachan_cryptic_splice.png){ width=77 }
<p class="credit">Single exonic base changes can activate a cryptic donor splice site (A) or trigger exon skipping even at a synonymous codon in SMN2 (B) (Strachan 5th Ed., Fig. 16.4).</p>

- **Beyond protein folding:** Inside human chromosomal exons, a single nucleotide change can abolish a canonical splice motif, activate a **cryptic splice site**, or disrupt an exonic splicing enhancer — producing truncated or skipped mRNA even when the amino-acid substitution looks benign or **synonymous**!
- **Why endogenous editing matters:** Testing variants on an intronless plasmid cDNA (or scoring only translated amino acids) misses every RNA-splicing defect — motivating endogenous **`BRCA1` Saturation Genome Editing (`SGE`)** in haploid human `HAP1` cells.

[[0,1]]
![Venn diagram of 96 uncommon missense variants across conserved, rare, damaging, and HGMD](lecture_08_coevolutionary_memory_ai/images/tb_strachan_vus_venn.png){width=85}
<p class="credit">Overlap of 96 rare missense variants across conservation, rarity, SIFT/PolyPhen damage, and HGMD pathogenicity (Strachan 5th Ed., Fig. 16.20).</p>

- **Clinical ambiguity &amp; compensation:** Heuristic predictors frequently disagree, and healthy genomes even harbor **compensated pathogenic deviations** rescued by a neighboring interacting residue — demanding quantitative functional &amp; co-evolutionary models.
:::

---

# The Combinatorial Wall &amp; Genetic Code Degeneracy Skew

Testing one mutant at a time via classical site-directed mutagenesis quickly hits an insurmountable combinatorial wall — and pooling random codons runs straight into the **asymmetry of the genetic code**:

:::matrix { cols="1.05fr 0.95fr" gap="22px" }
[[0,0]]
![Classical site-directed and oligonucleotide-directed mutagenesis](lecture_08_coevolutionary_memory_ai/images/tb_lehninger_mutagenesis.png){width=79}

<p class="credit">Classical one-by-one restriction/primer mutagenesis verified by Sanger sequencing (recA K72R) (Lehninger 8th Ed., Fig. 9-10).</p>

- **Combinatorial explosion (`avGFP`, $L = 238$):**
  - Exhaustive singles: $19L = 4,522$ variants.
  - Exhaustive doubles: $\binom{L}{2}\cdot 19^2 \approx 1.02 \times 10^7$ variants — impossible one tube at a time!

[[0,1]]
![Universal 64-codon DNA genetic code table](lecture_08_coevolutionary_memory_ai/images/tb_futuyma_codon_table.png){width=67}
<p class="credit">Universal 64-codon DNA table showing 6-fold degeneracy (Leu, Ser, Arg), 1-fold codons (Met, Trp), and 3 stop codons (TAA, TAG, TGA) (Futuyma 4th Ed., Fig. 4.2).</p>

- **Degeneracy skew in saturation libraries:**
  - **`NNN` (`64` codons):** `6:1` bias (`Leu/Ser/Arg` vs. `Met/Trp`) + `3/64 = 4.7%` premature stops (`TAA`/`TAG`/`TGA`).
  - **`NNK`/`NNS` (`32` codons, `K = G/T`):** cuts skew to `3:1` and leaves only `TAG` (`1/32 = 3.1%` stop).
  - **Silicon oligo pools:** exact `1:1` stoichiometry (`19` codons/site) with **`0%` stop waste**!
:::

---

# Polymerase Fidelity Chemistry: Error-Prone PCR Poisson Loads

How do biologists generate tens of thousands of **multi-mutant** variants across a full-length gene in a single afternoon to map folding cliffs and global epistasis?

:::matrix { cols="0.88fr 1.12fr" gap="24px" }
[[0,0]]
- **Divalent-ion catalysis chemistry:** High-fidelity *Taq* DNA polymerase coordinates two catalytic **$\ce{Mg^{2+}}$** ions to enforce strict Watson–Crick base-pair geometry (`~10⁻⁵` error/bp).
- **Relaxing fidelity with $\ce{Mn^{2+}}$:** Substituting **$\ce{Mn^{2+}}$** (plus unbalanced `dNTP` pools) widens active-site geometry, allowing non-canonical mismatches at `10⁻³–10⁻²` per bp across PCR cycles.
- **Poisson mutation-load law:** Because substitutions occur independently along the gene at mean rate $\lambda$, the fraction of clones carrying exactly $k$ mutations obeys:
  $$P(k;\lambda) = \frac{e^{-\lambda}\,\lambda^k}{k!}$$
  Single mutants hit a hard mathematical ceiling of **$e^{-1} \approx 0.368$ (`36.8%`)** at $\lambda = 1.0$, whereas pushing to $\lambda \approx 3.7$ yields **`88.4%` multi-mutants** (`k ≥ 2`) to probe epistasis!

[[0,1]]
![Error-prone PCR Poisson mutation load curves](lecture_08_coevolutionary_memory_ai/images/part1_epcr_poisson_load.png){ width=98% center }
<p class="credit">Poisson fractions of wild-type (k = 0), single mutants (k = 1, max 36.8% at λ = 1.0), and multi-mutants (k ≥ 2, 88.4% at λ = 3.7) across epPCR loads.</p>
:::

---
# Genotype–Phenotype: `FACS` Sorting &amp; Proteasome Clearance

Sequencing DNA only measures **genotypes**. Deep Mutational Scanning works only because a physical biological compartment links every **mutant protein's phenotype** directly to its **encoding nucleic acid**:

:::matrix { .cards .compact cols="1fr 1fr" gap="22px" }
[[0,0]]{ .green }
#### `FACS-seq` / `Sort-seq` (Optical Sorting)
![Fluorescence-activated cell sorter FACS diagram](lecture_08_coevolutionary_memory_ai/images/tb_lodish_facs.png){ width=78% center }
<p class="credit">Fluorescence-activated cell sorter deflecting single cells into discrete fluorescence bins via charged droplets (Lodish 9th Ed., Fig. 4-1).</p>

- Single-plasmid cells express one variant each; a laser measures **per-cell fluorescence** (`avGFP` brightness) and electrostatic plates deflect droplets into `4–8` intensity bins for `Illumina` counting.

[[0,1]]{ .orange }
#### `VAMP-seq` (26S Proteasome Stability Filter)
![Eukaryotic 26S proteasome 3D structure and schematic](lecture_08_coevolutionary_memory_ai/images/tb_lehninger_proteasome.png){ width=78% center }
<p class="credit">Eukaryotic 26S proteasome: 19S regulatory caps unfold polyubiquitinated misfolded substrates into the 20S proteolytic core (Lehninger 8th Ed., Fig. 27-48).</p>

- Fusing any target protein to `EGFP` lets cellular quality control (`Lys48` polyubiquitin + **26S proteasome**) selectively shred **destabilized/misfolded variants**, turning cellular abundance into a direct stability readout!
:::

---
# Phage Display &amp; Endogenous `CRISPR HDR`

When binding affinity, proteolytic stability, or native chromosomal splicing matters, molecular biology provides extracellular display and precision genome editing:

:::matrix { .cards .compact cols="58/42" gap="22px" }
[[0,0]]{ .blue }
#### Filamentous Phage Display (`10¹⁰`) &amp; cDNA Display
![Phage display coat fusion and panning workflow](lecture_08_coevolutionary_memory_ai/images/tb_brown_phage_display.png){width=58}
<p class="credit">Genetically fusing a mutant library to a phage coat gene displays each variant outside the capsid housing its exact ssDNA (Brown 5th Ed., Fig. 13.13).</p>

- **Phage ($10^{10}$) &amp; Yeast ($10^{8}$) display** pan massive libraries against immobilized ligands (e.g., `GB1` vs. `IgG`).
- **cDNA–protein fusions** (`Mega-Scale` proteolysis) covalently tether nascent domains to their mRNA/cDNA, quantifying $\Delta G_{\text{fold}}$ via **trypsin/chymotrypsin** resistance across `>776,000` proteins!

[[0,1]]{ .purple }
#### Endogenous `CRISPR-Cas9` `HDR` (`BRCA1 SGE`)
![Genome editing DSB repair by NHEJ vs donor-templated HDR](lecture_08_coevolutionary_memory_ai/images/tb_strachan_hdr_nhej.png){ width=88% center }
<p class="credit">Programmable DSB repair diverges into error-prone NHEJ indels (A) or precise donor-templated Homology-Directed Repair (HR/HDR) (B) (Strachan 5th Ed., Fig. 8.15).</p>

- Co-delivering `Cas9` + sgRNA + a pool of mutated donor oligos writes single-nucleotide edits directly into the **endogenous chromosomal exon** of haploid `HAP1` cells.
- Essential-gene depletion captures **both** protein misfolding (`RING`/`BRCT`) and **cryptic RNA splicing** in native chromatin!
:::

---
# Microbial Dark Matter, Metagenomes &amp; Phylogenetics

Experimental DMS covers only a handful of proteins — where do Protein Language Models (`ESM-2`, `ESMFold`) obtain **hundreds of millions of evolutionary sequences**, and what biological bias hides inside them?

:::matrix { cols="50/50" gap="10px" }
[[0,0]]
![Log-scale comparison of PDB structures vs MGnify metagenomic dark matter](lecture_08_coevolutionary_memory_ai/images/part1_metagenomic_dark_matter.png){ width=100}
<p class="credit">Environmental metagenomes (MGnify, BFD >2.4B sequences) outnumber experimental PDB 3D structures (~225k) by more than 10,000-fold.</p>

- **Unculturable biosphere (`>99%`):** Most microbes in oceans (`Tara Oceans`), hydrothermal vents, soils, and human guts refuse to grow on lab Petri dishes — unlocked only by **shotgun environmental metagenomics**.

[[0,1]]
![Circular 344-species phylogenetic tree showing clade non-independence](lecture_08_coevolutionary_memory_ai/images/tb_futuyma_phylo_clades.png){width=60}
<p class="credit">Shared evolutionary descent causes sister lineages across clades to share correlated traits non-independently (Futuyma 4th Ed., Fig. 16.22).</p>

- **Phylogenetic tree skew:** Databases heavily oversample clinical pathogens (*E. coli*, SARS-CoV-2) and mammals; shared ancestry mimics co-evolution unless removed by **`50%` identity clustering (`UniRef50`, `~65M` clusters)** and **`APC`**!
:::

---

# Part 1 Summary: Biological Principles → Parts 2–4 Engines

Every experimental protocol in Part 2 and every mathematical block in Parts 3–4 exists to measure or decode one of Part 1's physical and evolutionary mechanisms:

:::matrix { .cards .compact cols="1fr 1fr 1fr" gap="18px" margin-top: 8px; }
[[0,0]]{ .purple }
#### 1. Stability &amp; 3D Co-Evolution
- **Marginal stability** ($\Delta G_{\text{wt}} \approx -4\text{ kcal/mol}$) creates cooperative **Boltzmann cliffs** and **global epistasis** ($\Delta\Delta G_{\text{int}} = 0$).
- **Direct `< 8 Å` contacts** drive **specific epistasis** ($\Delta\Delta G_{\text{int}} \ne 0$) and compensatory swaps across time.
- *Part 3–4 bridge:* **Potts $J_{ij}$**, **multi-head self-attention**, and **`APC`** remove transitive `1 ⋯ 3` ghosts to read 3D contacts straight from sequence!

[[0,1]]{ .orange }
#### 2. Selection &amp; Hero Benchmarks
- **3.8 Gyr purifying selection** ($d_N/d_S \ll 1$) maps homologous sequence probability onto folding stability ($\log[P(\text{mut})/P(\text{wt})] \propto -\Delta\Delta G$).
- **`avGFP`** (`1EMA`) reveals autocatalytic `CRO 66` blind spots; **`GB1`** (`1PGA`) proves epistasis recovers 3D folds; **`BRCA1`** (`SGE`) exposes cryptic RNA splicing.
- *Part 3–4 bridge:* Zero-shot **Masked Language Modeling (`MLM`)** log-odds &amp; single-sequence **`ESMFold`**!

[[0,2]]{ .teal }
#### 3. Assays &amp; Metagenomic Scale
- **`NNN`/`NNK` vs. silicon oligo pools** and **$\ce{Mn^{2+}}$ `epPCR` Poisson loads** build exhaustive or epistatic libraries.
- **`FACS-seq`**, **26S proteasome `VAMP-seq`**, **Phage Display**, and **CRISPR `HDR`** physically couple phenotype to DNA barcodes.
- **`MGnify` dark matter (`>2.4B`)** + **`UniRef50` (`~65M`)** decluster phylogenetic clades to train modern Protein Language Models!
:::

---

# Reference Textbooks &amp; Source Material

Conceptual explanations and textbook illustrations in Part 1 are drawn from seven standard university references:

:::matrix { cols="1fr" margin-top: 8px; }
[[0,0]]{.dense}
| Reference Textbook | Edition / Publisher | Core Chapters Used | Topics &amp; Visuals Supplied to Part 1 |
| :--- | :--- | :--- | :--- |
| **Futuyma D. J., Kirkpatrick M.** *Evolution* | 4th Ed. (Sinauer Associates, 2017) | Ch. 4, Ch. 5, Ch. 7, Ch. 16 | Universal DNA codon table (`Fig. 4.2`), empirical yeast `Hsp90` DMS fitness spectrum (`Fig. 4.17A`), Wright adaptive landscapes (`Fig. 5.25`), coding constraint &amp; proteome $d_N/d_S$ (`Figs. 7.19, 7.21`), vertebrate rhodopsin epistasis (`Fig. 16.20`), and phylogenetic clade non-independence (`Fig. 16.22`) |
| **Nelson D. L., Cox M. M., Hoskins A. A.** *Lehninger Principles of Biochemistry* | 8th Ed. (W. H. Freeman, 2021) | Ch. 4 (`4.4`), Ch. 9 (`9.1–9.2`), Ch. 27 (`27.3`) | Cooperative thermal &amp; `GdnHCl` protein denaturation (`Fig. 4-24`), classical site-directed mutagenesis (`Fig. 9-10`), `avGFP` $\beta$-barrel &amp; autocatalytic `Ser65–Tyr66–Gly67` chromophore chemistry (`Fig. 9-16`), and the 26S eukaryotic proteasome (`Fig. 27-48`) |
| **Voet D., Voet J. G.** *Biochemistry* | 4th Ed. (Wiley, 2011) | Ch. 8 (`8.4`), Ch. 9 (`9.1, 9.5`) | Long-range 3D electrostatic ion pairs (`Fig. 8-57`), NMR 3D structure of streptococcal Protein `GB1` (`Fig. 9-6`), and structural destabilization of human lysozyme `D67H` (`Fig. 9-36`) |
| **Phillips R., Kondev J., Theriot J., Garcia H.** *Physical Biology of the Cell* | 2nd Ed. (Garland Science, 2013) | Ch. 6 (`6.1`) | Statistical mechanics of two-state Boltzmann microstates and weights $e^{-\beta \varepsilon}$ (`Fig. 6.3B`) grounding both cooperative folding cliffs and evolutionary ensembles |
| **Brown T. A.** *Genomes* | 5th Ed. (CRC Press, 2023) | Ch. 8 (`8.2`), Ch. 13 (`13.2`) | Environmental shotgun metagenomics of unculturable microbial communities (`Ch. 8.2`) and filamentous phage display genotype–phenotype coupling (`Fig. 13.13`) |
| **Lodish H., Berk A., Kaiser C. A., et al.** *Molecular Cell Biology* | 9th Ed. (W. H. Freeman, 2021) | Ch. 4 (`4.1`) | Fluorescence-activated cell sorting (`FACS`) deflecting single cells into charged fluorescence bins (`Fig. 4-1`) grounding `FACS-seq` / `Sort-seq` |
| **Strachan T., Read A.** *Human Molecular Genetics* | 5th Ed. (CRC Press / Garland Science, 2019) | Ch. 8 (`8.3`), Ch. 16 (`16.2, 16.4`) | Programmable DSB repair via `NHEJ` vs. donor-templated `HR`/`HDR` (`Fig. 8.15`), exonic cryptic splicing &amp; exon skipping (`Fig. 16.4`), and clinical `VUS` classification ambiguity (`Fig. 16.20`) |

:::
