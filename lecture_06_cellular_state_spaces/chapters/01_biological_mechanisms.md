:::titlepage
[[top]]
Lecture 6: Cellular State Spaces
[[title]]
Part 1: Biological Mechanisms
[[subcaption]]
Epigenetic Landscapes, Immune Lineages, Splicing Time, Tissue Niches & CRISPR Perturbations
:::

---

# Biological Roadmap

Every cell in a human body shares the exact same diploid genome (~20,000 protein-coding genes), yet occupies a sharply constrained **low-dimensional manifold** sculpted by gene regulatory networks, chromatin memory, tissue architecture, and developmental history.

:::static-diagram { width=96% center }
{
  "nodes": [
    { "id": "p1", "label": "1. Waddington GRNs\nToggle & PcG/TrxG",      "x": 15,   "y": 55, "width": 178, "height": 70, "style": "fill: #2563eb; color: #fff;" },
    { "id": "p2", "label": "2. Hematopoiesis\n8 PBMC3k Lineages",      "x": 215,  "y": 55, "width": 178, "height": 70, "style": "fill: #16a34a; color: #fff;" },
    { "id": "p3", "label": "3. Physical Time\nDPT, Velocity & 4sU",    "x": 415,  "y": 55, "width": 178, "height": 70, "style": "fill: #ea580c; color: #fff;" },
    { "id": "p4", "label": "4. Solid Organs\nsnRNA-seq & PFA Fix",     "x": 615,  "y": 55, "width": 178, "height": 70, "style": "fill: #dc2626; color: #fff;" },
    { "id": "p5", "label": "5. Spatial Niches\nFick, MERFISH & RCA",   "x": 815,  "y": 55, "width": 182, "height": 70, "style": "fill: #7c3aed; color: #fff;" },
    { "id": "p6", "label": "6. Causal GRNs\nNHEJ & Perturb-seq",       "x": 1020, "y": 55, "width": 182, "height": 70, "style": "fill: #0284c7; color: #fff;" }
  ],
  "links": [
    { "from": "p1", "to": "p2" },
    { "from": "p2", "to": "p3" },
    { "from": "p3", "to": "p4" },
    { "from": "p4", "to": "p5" },
    { "from": "p5", "to": "p6" }
  ]
}
:::

:::matrix { .cards cols="1fr 1fr 1fr" gap="18px" margin-top: 14px; }
[[0,0]]{ .blue }
#### State Geometry (Pillars 1–2)
Mutual-repression TF switches and Polycomb/Trithorax chromatin locks collapse $\mathbb{R}^{20{,}000}$ onto low-dimensional attractors (`PBMC3k` `8` immune lineages).

[[0,1]]{ .orange }
#### Dynamics & Tissue Context (Pillars 3–5)
Splicing lag (`u`/`s`) recovers physical time, `snRNA-seq`/fixation defeats `37 °C` dissociation artifacts, and spatial physics preserves morphogen niches.

[[0,2]]{ .purple }
#### Causal Perturbation (Pillar 6)
`CRISPR-Cas9` `NHEJ` scars record clonal ancestry (`GESTALT`), while `dCas9-KRAB`/`CRISPRa` `Perturb-seq` experimentally validates GRN wiring.
:::

---
# Pillar 1: Waddington's Epigenetic Landscape & GRN Switches

:::matrix { cols="54/46" gap="5px" }
[[0,0]]
- **The Central Mystery of Cellular Identity:** A human hepatocyte, cortical neuron, and `CD4+` T cell inherit the identical `3.2 Gb` DNA sequence, yet maintain radically distinct, heritable expression profiles for decades.
- **Waddington's Canalization Metaphor (1957):** A stem cell rolls downhill along bifurcating valleys (**attractors**) separated by high ridges (**epigenetic barriers**); each valley corresponds to a self-stabilizing **gene regulatory network (GRN)** fixed point.
- **Bistable Toggle Switch (Mutual Repression):** Two lineage-determining master transcription factors—such as myeloid `PU.1` ($X$) and erythroid `GATA1` ($Y$)—directly repress each other's enhancers with cooperative Hill binding ($n \ge 2$):
$$X'_t = \alpha[1 + (Y/K)^n]^{-1} - \gamma X,\\;  Y'_t = \alpha[1 + (X/K)^n]^{-1} - \gamma Y$$
- **Saddle-Node Bifurcation Geometry:**
  - Cooperative Hill exponent $n \ge 2$ bends the two nullclines into **three intersections**: two stable fate attractors (**high-$X$/low-$Y$** and **low-$X$/high-$Y$**) plus an unstable **saddle point** (`X = Y`).
  - The diagonal **separatrix** acts as the physical ridge: tiny stochastic bursts near the ridge irreversibly commit a progenitor to one valley!
  - If cooperativity drops to $n = 1$, bistability vanishes and the system collapses to a single indecisive monostable fixed point.

[[0,1]]
![Waddington epigenetic landscape](lecture_06_cellular_state_spaces/images/tb_strachan_fig10_5_waddington.png){ width=96% center }
<p class="credit">Waddington epigenetic landscape driven by antagonistic lineage transcription factors A, B, C, and D (Strachan &amp; Read, Human Molecular Genetics 5th Ed., Fig. 10.5).</p>

![Bistable toggle switch phase portrait](lecture_06_cellular_state_spaces/images/tb_alon_fig5_9_toggle.png){ width=50% center }
<p class="credit">Mutual-repression toggle switch phase portrait: two stable attractors separated by an unstable saddle and separatrix ridge (Alon, Intro. to Systems Biology 2nd Ed., Fig. 5.9).</p>
:::

---

# Epigenetic Barrier: Polycomb (PRC2) vs. Trithorax Memory

:::matrix { cols="53/47" gap="24px" }
[[0,0]]
- **Why Differentiated Cells Stay Locked After the Signal Vanishes:** Morphogens or cytokines may vanish within hours, yet daughter cells remember their identity across dozens of mitotic divisions.
  - **Trithorax (`TrxG`) / `SWI-SNF` (Active Valley):** Deposits `H3K4me3` at active promoters and `H3K27ac` at lineage enhancers, recruiting nucleosome remodelers to keep chromatin open (`Pol II` accessible).
  - **Polycomb (`PRC2` / `PRC1`, Repressive Ridge):** `PRC2` (`EZH2`) catalyzes **`H3K27me3`** across alternative-lineage genes, recruiting `PRC1` to compact chromatin into transcriptionally silent facultative heterochromatin.
  - **Bivalent Stem-Cell Promoters:** Pluripotent and multipotent progenitors carry *both* `H3K4me3` and `H3K27me3` on poised fate genes—sitting right atop the Waddington saddle ready to resolve cleanly in either direction.
- **Reinforced Lock-In (`H3K9me3` + `5mC`):** Constitutive heterochromatin (`H3K9me3` via `SETDB1`) and `CpG` DNA methylation (`5mC`) erect deep thermodynamic barriers against spontaneous transdifferentiation.
- **Consequence for State-Space Clustering:** Only a tiny fraction of chromatin-state combinations are biologically permitted across tissues—turning gene expression space into sparse islands and thin developmental ridges.

[[0,1]]
![Polycomb vs Trithorax chromatin memory](lecture_06_cellular_state_spaces/images/tb_paro_fig3_3_pcg_trxg.png){ width=49 center }
<p class="credit">Antagonistic Trithorax (H3K4me3, SWI-SNF activation) and Polycomb (PRC2 H3K27me3, PRC1 compaction) chromatin maintenance complexes (Paro et al., Intro. to Epigenetics, Fig. 3.3).</p>

![Chromatin states across human cell types](lecture_06_cellular_state_spaces/images/tb_strachan_fig10_4_chromatin_states.png){ width=94% center }
<p class="credit">15 discrete chromatin states mapped across 9 human cell types showing cell-type-specific enhancer activation vs. Polycomb repression (Strachan &amp; Read 5th Ed., Fig. 10.4).</p>
:::

---
# Why 20,000 Genes Collapse onto a Low-Dimensional Manifold

:::matrix { cols="46/54" gap="24px" }
[[0,0]]
- **The Curse of Ambient Dimensionality ($\mathbb{R}^{20{,}000}$):** In a single-cell count matrix (`PBMC3k`: `13,638` expressed genes after QC), if genes varied independently, Euclidean distances between every pair of cells would become nearly equidistant—destroying neighborhood graphs!
- **Co-Regulated TF Regulons Create Extreme Rank Collapse:**
  - A single master transcription factor (`PU.1`, `PAX5`, `TBX21`, `GATA3`) simultaneously binds and co-activates `50–500` target genes as one coordinated **regulon**.
  - Therefore, `~1,800–2,000` **Highly Variable Genes (HVGs)** vary along only **$d \approx 10\text{–}40$ effective biological degrees of freedom**, while the remaining `>13,000` dimensions are mostly Poisson/NB sampling shot noise!
- **Why Variance Scaling (`sc.pp.scale`) Is Biologically Essential:**
  - Without z-scoring (`unit variance`), ultra-abundant housekeeping transcripts (`MALAT1`, `RPL`/`RPS` ribosomal proteins) carry huge raw variance and hijack `PC1`—burying low-copy master TFs and subtle signaling receptors (**Practice 6 HW Q6.3**).

[[0,1]]
- **The Manifold Hypothesis (Bridge to Part 3):** Cells do not fill $\mathbb{R}^{13{,}638}$; they populate a curved low-dimensional **Riemannian manifold** captured by `n_pcs = 40` PCA spikes rising above the Marchenko–Pastur random-matrix noise bulk.
![TF regulon covariance collapses ambient space onto 40D PCA](lecture_06_cellular_state_spaces/images/part1_regulon_manifold_geometry.png){ width=90}

> **Practice 6 Direct Anchor (`HW Tasks 1–3 & Q6.1`):** Retaining `n_pcs = 40` preserves `PC1–PC5` (major Myeloid/B/T lineages) *plus* `PC6–PC40` (minor `cDC`, `NK`, and `0.5%` Platelet regulons) while rejecting isotropic shot noise before building the `k = 10` `k-NN` graph.

:::

---

# Pillar 2: Bone-Marrow Hematopoiesis & Lymphoid Divergence

Blood (`PBMC3k`) is a living snapshot of **hematopoiesis**: pluripotent bone-marrow stem cells (`HSCs`, `~0.05%` of marrow) branch into distinct **myeloid** and **lymphoid** arms whose shared transcriptional ancestry directly dictates graph connectivity in Practice 6!

:::matrix { cols="48/52" gap="22px" .cards .compact }
[[0,0]]{ .green }
#### 1. Clonal Divergence from `HSC` → `CLP`
![Hematopoietic lymphoid lineage tree](lecture_06_cellular_state_spaces/images/tb_abbas_fig8_2_lymphoid_tree.png){ width=47% center }
<p class="credit">Pluripotent HSC branching through the Common Lymphoid Progenitor (CLP) into B, T, and NK lineages (Abbas et al., Cellular and Molecular Immunology 7th Ed., Fig. 8-2).</p>

- **Deep Lineage Fork (`B` Island):** `PAX5` and `EBF1` irreversibly lock `B` cells (`MS4A1`/`CD20`, `CD79A`) inside bone marrow into a completely isolated transcriptomic island—**zero PAGA edges** to T cells or monocytes!
- **Rare Stem Cells (`~0.05%`):** `HSCs` are too scarce for a `2,700`-cell `PBMC3k` sample, motivating `100k–1M`-cell atlases in Part 2.

[[0,1]]{ .blue }
#### 2. Shared Cytotoxic Program (`CD8+ T ↔ NK`)
![Shared perforin granzyme cytotoxic killing](lecture_06_cellular_state_spaces/images/tb_abbas_fig10_13_ctl_killing.png){ width=92% center }
<p class="credit">Perforin and granzyme exocytosis killing mechanism shared identically by adaptive CD8+ cytotoxic T lymphocytes and innate NK cells (Abbas et al. 7th Ed., Fig. 10-13A).</p>

- **Why `PAGA` Bridges `CD4+ T ↔ CD8+ T ↔ NK`:** Unlike B cells, adaptive `CD8+` cytotoxic T cells and innate `NK` cells co-express the exact same **perforin/granzyme** granule machinery (`NKG7`, `GNLY`, `PRF1`, `GZMB`) driven by `TBX21`/`EOMES`.
- **Topological Prediction:** In `PBMC3k`, `CD4+ T`, `CD8+ T`, and `NK` form one **connected lymphoid super-bridge**, while `CD14+`/`FCGR3A+` monocytes form a separate **myeloid branch**!
:::

---
# The 8 PBMC3k Immune Lineages

:::matrix { cols="46/54" gap="24px" }
[[0,0]]
- **From Unsupervised Leiden Clusters to Cell Biology:** Graph clustering partitions cells purely by k-NN community modularity (Part 3); biological identity requires matching **Wilcoxon rank-sum differentially expressed markers** against canonical immunology.
- **Leiden Resolution $\gamma$ Sweeps a Real Hierarchy (HW Task 4 & Q6.4):**
  - **Coarse ($\gamma = 0.1$):** Groups blood into 3–4 broad arms (`Lymphoid T/NK`, `B`, `Myeloid Mono/DC`).
  - **Standard ($\gamma = 0.5\text{–}1.0$):** Cleanly resolves all **8 canonical `PBMC3k` immune states**—separating `CD4+` vs. `CD8+` T cells, `NK` cells, and `CD14+` vs. `FCGR3A+` monocytes.
  - **Fine ($\gamma = 1.5\text{–}2.0$):** Splits naive (`CCR7+`) vs. memory (`S100A4+`) `CD4+` T subpopulations, risking over-splitting sampling noise if pushed too far.
- **Homework Task 5 — The Tiny "Mystery Cluster" (`~0.5%`, `~12–15` Cells):**
  - Bone-marrow **megakaryocytes** shed anucleate cytoplasmic fragments (**platelets**) packed with lingering spliced transcripts (`PPBP`, `PF4`, `GP9`, `TUBB1`) that survive `UMI` capture and form a tiny isolated island!

[[0,1]]
![PBMC3k 8-lineage immune atlas and canonical markers](lecture_06_cellular_state_spaces/images/part1_pbmc3k_lineage_markers.png){ width=98% center }

:::matrix { cols="1fr" .cards }
[[0,0]]{ .orange }
**Annotation Rule of Thumb:** Never trust a single marker gene (dropout can zero it out!). Combine **Wilcoxon DE markers** with multi-gene module scores (`sc.tl.score_genes`) and inspect `PAGA` topology to confirm lineage relationships.
:::
:::

---
# Pillar 3: Discrete Islands vs. Continuous Monocyte Maturation

:::matrix { cols="52/48" gap="24px" }
[[0,0]]
![Continuous monocyte maturation along DPT](lecture_06_cellular_state_spaces/images/part1_monocyte_maturation_switch.png){ width=79}

- **Not All Biology Is Discrete Clusters!** While mature `B` cells and `Platelets` sit in isolated islands, circulating human blood monocytes undergo **live, continuous maturation** in the bloodstream over several days:
  - **Classical (`CD14++ CD16-`, `~18%`):** Emerge fresh from bone marrow; strongly express phagocytic/LPS-sensing markers (`CD14`, `LYZ`, `S100A8/A9`).
  - **Intermediate Transition:** Gradually downregulate `CD14`/`LYZ` while inducing vascular-patrolling programs.
  - **Non-Classical (`CD14+ CD16++`, `~6.2%`):** Express `FCGR3A` (`CD16`), `MS4A7`, and `LST1` to patrol endothelial walls.
[[0,1]]
![Smoluchowski driven diffusion on potential landscape](lecture_06_cellular_state_spaces/images/tb_phillips_fig13_18_smoluchowski.png){ width=44 }
<p class="credit">Stochastic drift-diffusion on an effective potential hill governed by the Smoluchowski equation (Phillips et al., Physical Biology of the Cell 2nd Ed., Fig. 13.18).</p>

- **Smoluchowski Drift-Diffusion on a Potential Surface:** Single-cell state dynamics obey stochastic Fokker–Planck / Smoluchowski drift down the Waddington gradient $-\nabla U(\mathbf{x})$ plus transcriptional bursting noise $D$:
$$\frac{\partial P(\mathbf{x}, t)}{\partial t} = \nabla \cdot \\!\Big(D\nabla P + \mu P\nabla U(\mathbf{x})\Big)$$
- **Steady-State Boltzmann Inversion (Practice 6 Part 11 & Q6.5):** Where cell density $\hat{p}(\mathbf{x}) \propto e^{-U(\mathbf{x})/D}$ peaks, the data-driven **Waddington pseudo-potential** $U(\mathbf{x}) = -\log \hat{p}(\mathbf{x})$ forms deep attractor valleys; sparse transition bridges appear as mountain passes!

:::

---
# Co-Transcriptional Splicing Velocity & 4sU Pulse Labeling

:::matrix { cols="48/52" gap="24px" }
[[0,0]]
- **The Fundamental Blind Spot of Static Snapshots (`DPT`):** A single-cell manifold reveals the *unoriented highway* between states, but cannot tell whether cells travel forward (`A → B`), reverse (`B → A`, dedifferentiation), or cycle—unless you manually inject a known biological root cell!
- **RNA Velocity Breaks Time-Reversal Symmetry:** Standard `3'` scRNA-seq inadvertently captures both **intronic unspliced pre-mRNA** $u(t)$ (internal priming on intronic poly-A tracts) and **exonic mature mRNA** $s(t)$, governed by first-order splicing kinetics:
$u'_t = \alpha(t) - \beta u, \qquad s'_t = \beta u - \gamma s$
  - **Transcriptional Induction ($\alpha > 0$):** Nascent $u$ surges *before* mature $s$ accumulates $\implies$ cells arch **above** the steady-state line $u = (\gamma/\beta)s$ (positive velocity $\dot{s} > 0$).
  - **Transcriptional Repression ($\alpha = 0$):** Nascent $u$ collapses *before* stable $s$ decays $\implies$ cells curve **below** the diagonal (negative velocity $\dot{s} < 0$).
- **Metabolic Time-Stamping (`4sU` + `IAA`):** Feeding cells `4-thiouridine` (`4sU`) for `15–60 min`, then alkylating with iodoacetamide (`IAA`), forces RT to misread labeled `U` as `C` ($\ce{T -> C}$ transitions)—measuring exact nascent synthesis rates even for intronless genes or rapid kinetic boosts where steady-state `velocyto` fails!


[[0,1]]
![Co-transcriptional splicing ODE phase portrait](lecture_06_cellular_state_spaces/images/part1_splicing_velocity_4su.png){ width=96% }

> **When Splicing Velocity Misleads:** Multi-rate kinetics (sudden transcription bursts), variable splicing rate $\beta$, or genes with short introns distort the simple diagonal assumption—motivating dynamical `scVelo` likelihood models and `4sU` metabolic labeling (`scNT-seq` / `Dynamo`).

:::

---

# Pillar 4: Solid-Organ ECM, Warm Dissociation Bias & Fixation

:::matrix { cols="46/54" gap="24px" }
[[0,0]]
![Solid organ dissociation bias vs snRNA-seq and fixed cells](lecture_06_cellular_state_spaces/images/part1_organ_dissociation_bias.png){ width=96% center }

- **Blood Is Easy — Solid Organs Fight Back:** `PBMCs` float naturally in liquid plasma; brain, heart, liver, and solid tumors are tightly woven into **collagen/laminin extracellular matrix (ECM)** and tight junctions.
- **Two Failure Modes of `37 °C` Warm Enzymatic Dissociation:**
  1. **Severe Cell-Type Attrition (`3–5×` skew):** Fragile, elongated parenchymal cells (arborized cortical neurons, giant `100 µm` cardiomyocytes, adipocytes) shear apart under collagenase + pipetting, while tough fibroblasts and immune cells survive effortlessly.


[[0,1]]
  2. **Dissociation-Induced Transcriptional Artifacts:** At `37 °C`, live cells remain transcriptionally active for `30–60 min` of enzymatic stress—massively inducing **Immediate-Early Genes (`FOS`, `JUN`, `EGR1`)** and heat-shock chaperones (`HSPA1A`) that generate **fake Leiden clusters**!
- **Two Biochemical Escapes (Bridge to Part 2):**
  - **Single-Nucleus RNA-seq (`snRNA-seq`):** Flash-freeze tissue in liquid $\ce{N2}$ (`-196 °C`) and mechanically liberate detergent-stripped **nuclei**—freezing transcription instantly and recovering neurons/cardiomyocytes without size bias (at the cost of higher intronic reads).
  - **Paraformaldehyde (`PFA` / $\ce{HCHO}$) Crosslinking:** Chemically locks RNA and proteins inside intact, permeabilized cell shells—turning each fixed cell into a leak-proof micro-reactor for **`Split-Pool` ($W^R$)** million-cell atlases and **`10x Flex`** probe-ligation assays!



> **Why Scale Matters (`100k–1M` Cells):** Capturing `50` rare stem cells (`~0.05%` `HSCs`) or minority tumor clones demands `≥100,000` cells—impossible in classic `10k`-cell droplet runs, driving combinatorial `Split-Pool` barcoding (`Part 2`).

:::

---
# Pillar 5: Spatial Tissue Niches & Fickian Lateral Diffusion Limits

:::matrix { cols="50/50" gap="24px" }
[[0,0]]
:::matrix{cols="50/50"}
[[0,0]]
![Morphogen gradient tissue patterning](lecture_06_cellular_state_spaces/images/tb_alon_fig12_1_morphogen.png){width=100}
<p class="credit">Secreted morphogen concentration gradient M(x) specifying sharp spatial domains A, B, and C at threshold levels (Alon 2nd Ed., Fig. 12.1).</p>
[[0,1]]
![3D Fickian diffusion flux](lecture_06_cellular_state_spaces/images/tb_phillips_fig13_12_fick.png){ width=100 }
<p class="credit">3D Fickian mass-transport flux driven by concentration gradients governing mRNA lateral blur during tissue permeabilization (Phillips et al. 2nd Ed., Fig. 13.12).</p>
:::

- **Dissociation Destroys the Neighborhood Graph of Reality:** Turning a tumor or embryo into a single-cell suspension erases the $(x, y, z)$ tissue coordinates that dictate **paracrine morphogen gradients**, **juxtacrine `Notch–Delta` contacts**, and **immune-exclusion boundaries**.
- **Morphogen Positional Information:** A localized signaling source secretes a morphogen $M(x)$ that decays exponentially via reaction-diffusion ($\lambda = \sqrt{D/k}$), switching distinct target gene domains (`A`, `B`, `C`) at sharp concentration thresholds $T_1, T_2$.
[[0,1]]
- **The Biophysics of Capture-Based Spatial Transcriptomics (`Visium` / `Stereo-seq`):**
  - During tissue permeabilization on a barcoded glass slide, released mRNA molecules undergo **3D Fickian Brownian diffusion** ($\mathbf{J} = -D\nabla c$) before hybridizing to poly-dT capture probes on the surface.
  - Lateral spread $\sigma_{\text{diff}} = \sqrt{2 D t_{\text{perm}}}$ adds in quadrature to array pitch quantization, fixing an irreducible **effective spatial resolution floor**:
$$\sigma_{\text{eff}} = \sqrt{\sigma_{\text{diff}}^2 + \frac{\text{pitch}^2}{12}}$$
  - Even if DNA-nanoball array pitch shrinks from `55 µm` (`Visium`) $\to$ `2 µm` (`Visium HD`) $\to$ `0.5 µm` (`Stereo-seq`), over-permeabilization ($t_{\text{perm}}$) blurs transcripts straight across adjacent cell boundaries!

:::

---

# Optical Diffraction vs. Rolling-Circle DNA Nanoballs

To reach **true subcellular resolution** without permeabilization blur, imaging-based spatial platforms leave RNA crosslinked in situ—confronting two fundamental physical limits of microscopy and enzymatic amplification:

:::matrix { cols="1fr 1fr" gap="22px" .cards .compact }
[[0,0]]{ .purple }
#### 1. Abbe Optical Diffraction Floor (`MERFISH`)
![Optical resolution diffraction limit](lecture_06_cellular_state_spaces/images/tb_cooper_fig1_25_optics.png){ width=45 }
<p class="credit">Optical diffraction Airy disk limit restricting light microscopy resolution to ~200 nm (Cooper, The Cell 8th Ed., Fig. 1.25).</p>

- **Optical Crowding Ceiling:** Visible fluorescence (`λ ≈ 500–650 nm`, `NA ≈ 1.4`) blurs every single mRNA into an Airy spot of diameter $d \approx 0.61\lambda/\text{NA} \approx \mathbf{200\text{ nm}}$—if two mRNAs sit closer, their spots collide!
- **Combinatorial `MHD4` Error-Correcting Barcodes:** `MERFISH` spreads `1,000–10,000` genes across `16–69` hybridization rounds using sparse Hamming-weight-`4` binary codewords (`Hamming distance ≥ 4`), guaranteeing single-bit optical error correction while keeping each imaging frame optically sparse.

[[0,1]]{ .green }
#### 2. Padlock Ligation & `Phi29` `RCA` (`Xenium` / `CosMx`)
![Rolling-circle DNA amplification](lecture_06_cellular_state_spaces/images/tb_brown_fig15_7_rca.png){ width=78% center }
<p class="credit">Isothermal rolling-circle DNA amplification (RCA) copying a circular template into a dense concatemer (Brown, Genomes 5th Ed., Fig. 15.7).</p>

- **Autofluorescence Problem in FFPE Tissue:** Clinical formalin-fixed tissues emit strong background autofluorescence that drowns out single-molecule smFISH probes.
- **Isothermal `Phi29` Signal Amplification:** A split **padlock probe** circularizes *only* upon base-perfect hybridization to its target mRNA/cDNA, then strand-displacing `Phi29` DNA polymerase spins out `~500–1,000` tandem repeats—collapsing into a blazing-bright **`~300 nm` DNA nanoball (rolony)** readable by cyclic fluorescent sequencing-by-hybridization!
:::

---
# Waddington Toggle Switch & Splicing Velocity

<iframe src="lecture_06_cellular_state_spaces/demo/waddington_velocity_spatial_lab.html" title="Waddington Toggle Switch, Splicing Velocity & Spatial Physics Lab" style="float: right; width: 67%; height: 570px; border: 1px solid var(--border-color); border-radius: 10px; background: #fff; margin: 0 0 0 18px;"></iframe>

Explore the two core mathematical engines linking Part 1 biology to Practice 6 and Part 2 instrumentation:

- **Tab 1 — Waddington Toggle Switch (`PU.1` vs. `GATA1`):**
  1. Lower Hill cooperativity $n$ from `3.0` $\to$ `1.0` and watch the two valleys merge into a single monostable fixed point!
  2. Click **CRISPRi (`PU.1` $\downarrow$)** or **CRISPRa (`PU.1` $\uparrow$)** to tilt the effective Waddington potential $U(q)$ and push cells across the separatrix ridge.
- **Tab 2 — Splicing Velocity & Spatial Resolution:**
  1. Vary splicing rate $\beta$ and decay $\gamma$ to see how slow decay widens the clockwise $(s, u)$ induction/repression loop.
  2. Compare **Visium (`55 µm`)**, **Visium HD (`2 µm`)**, and **Stereo-seq (`0.5 µm`)** as permeabilization time $t_{\text{perm}}$ increases Fickian blur $\sigma_{\text{eff}}$.

<div style="margin-top: 14px;">
  <a href="lecture_06_cellular_state_spaces/demo/waddington_velocity_spatial_lab.html" target="_blank" rel="noopener noreferrer" style="display: inline-block; padding: 8px 14px; border-radius: 8px; background: var(--accent-color, #2563eb); color: #fff; text-decoration: none; font-weight: 600; font-size: 0.9em;">Open Fullscreen Lab ↗</a>
</div>

<div style="clear: both;"></div>

---
# Pillar 6: Heritable CRISPR-Cas9 Lineage Scarring

Transcriptomes only tell us a cell's *current* state—two convergent lineages can adopt the exact same expression profile! **CRISPR lineage tracing** writes permanent, heritable molecular mutations directly into genomic DNA during embryonic cell divisions:

:::matrix { cols="48/52" gap="22px" .cards .compact }
[[0,0]]{ .blue }
#### 1. Programmable `SpCas9` DNA Cleavage
![CRISPR-Cas9 PAM recognition and cleavage](lecture_06_cellular_state_spaces/images/tb_brown_fig6_8_cas9.png){ width=42% center }
<p class="credit">Streptococcus pyogenes Cas9 guided by crRNA/tracrRNA (sgRNA) cleaving target DNA upstream of a 5'-NGG-3' PAM site (Brown, Genomes 5th Ed., Fig. 6.8).</p>

- **Targeted Molecular Recorder:** A `20-nt` guide RNA (`sgRNA`) directs `SpCas9` to an engineered transgenic **barcode array** (e.g. `RFP` or `GFP` `3' UTR` expressed as poly-A mRNA) next to a `5'-NGG-3'` **PAM** motif.
- **Simultaneous Readout:** Because the scarred barcode is transcribed into polyadenylated mRNA, standard `10x` `scRNA-seq` reads *both* the cell's transcriptome and its clonal scar inside the same droplet!

[[0,1]]{ .orange }
#### 2. Error-Prone `NHEJ` Clonal Barcoding
![NHEJ double-strand break repair indels](lecture_06_cellular_state_spaces/images/tb_brown_fig6_7_nhej.png){ width=49 }
<p class="credit">Non-homologous end joining (NHEJ) repairing Cas9 double-strand breaks via stochastic insertions and deletions (Brown, Genomes 5th Ed., Fig. 6.7).</p>

- **Irreversible Molecular Clock:** Cells repair Cas9 double-strand breaks (`DSBs`) via error-prone **Non-Homologous End Joining (`NHEJ`)**, introducing unique stochastic insertions/deletions (**indels**) that destroy the guide target so it never cuts twice.
- **Clonal Phylogeny (`GESTALT` / `LINNAEUS`):** Every daughter cell inherits its mother's exact indel scar plus new cuts at unedited sites—allowing phylogenetic reconstruction of true **cell-division lineage trees** overlaid directly onto UMAP state spaces!
:::

---
# Causal GRN Perturbations: CRISPRi, CRISPRa & Perturb-seq

:::matrix { cols="55/45" gap="4px" }
[[0,0]]
- **Correlation vs. Causality in State Spaces:** Observational `scRNA-seq` reveals that `PU.1` and `LYZ` co-vary, but cannot prove whether `PU.1` *drives* `LYZ` or both respond to an upstream signal.
- **Catalytically Dead `dCas9` (`D10A` + `H840A`):** Mutating both nuclease pockets (`RuvC` `D10A` and `HNH` `H840A`) turns `Cas9` into a non-cutting, programmable DNA-binding scaffold:
  - **`CRISPRi` (`dCas9-KRAB`):** Recruits `KAP1` (`TRIM28`) and `SETDB1` to deposit repressive **`H3K9me3`** across a target promoter or enhancer—silencing transcription cleanly *without* toxic DNA double-strand breaks!
  - **`CRISPRa` (`dCas9-VP64` / `VPR`):** Recruits `p300` (`H3K27ac`) and Mediator to forcibly activate silent chromatin—driving direct lineage shifts across Waddington ridges (mirroring `+OKSM` reprogramming across `H3K9me3`/`H3K27me3`/`5mC` barriers).
- **Pooled `Perturb-seq` Design Trade-Off (`MOI`):**
  - **Low `MOI ≈ 0.1–0.3` (Single-Gene Screens):** Poisson transduction guarantees `>85%` of infected cells receive **exactly `1` sgRNA** (clean single-knockdown phenotype per cell).
  - **High `MOI = 5–15` (Enhancer Screens):** Packs `~10` random enhancer perturbations per cell and uses regularized regression (`LASSO`/`GLM`) to map thousands of non-coding *cis*-regulatory links at `10×` lower sequencing cost!

[[0,1]]
![Cas9 RuvC and HNH nuclease domains](lecture_06_cellular_state_spaces/images/tb_strachan_fig8_18_cas9_domains.png){ width=96% center }
<p class="credit">Cas9 RuvC and HNH cleavage domains and catalytic inactivation (D10A nickase; D10A+H840A dCas9 scaffold) (Strachan &amp; Read 5th Ed., Fig. 8.18).</p>

![Epigenetic barriers during somatic cell reprogramming](lecture_06_cellular_state_spaces/images/tb_paro_fig7_4_reprogramming.png){ width=80 }
<p class="credit">Somatic fibroblast to iPSC (+OKSM) reprogramming overcoming H3K9me3, H3K27me3, and 5mC chromatin barriers (Paro et al., Intro. to Epigenetics, Fig. 7.4).</p>
:::

---

# Practice 6 Quantitative Anchors & Homework Pitfalls Preview

Every single algorithmic decision and homework question in `practice_06_cellular_state_spaces.ipynb` (`PBMC3k`) stems directly from the biological mechanisms established in Part 1:

:::matrix { cols="1fr 1fr" gap="22px" .cards }
[[0,0]]{ .blue }
#### Manifold Pipeline & Geometry Pitfalls
- **HVG Selection (`13,638 → ~1,800` genes):** Strips away constant housekeeping noise while retaining dynamic TF regulons (`PU.1`, `PAX5`, `TBX21`) before computing covariance.
- **Z-Score Scaling (`sc.pp.scale`, HW Q6.3):** Prevents ultra-abundant `MALAT1`/`RPL` transcripts from hijacking `PC1`, giving low-copy master TFs equal geometric leverage.
- **`n_pcs = 40` & `k = 10` Graph (HW Tasks 1–3, Q6.1):** Preserves minor lineages (`cDC`, `Platelets`) while filtering out Marchenko–Pastur shot noise; varying `k` trades local sensitivity against cross-lineage bridging.
- **UMAP Non-Metric Warning (HW Q6.2):** UMAP optimizes local fuzzy-simplicial topology—**global inter-cluster gaps and island areas are NOT quantitative distances!** Never measure Euclidean distances between UMAP islands (`B` vs. `Monocytes`); use `PAGA` edge weights in `40D PCA` space instead!

[[0,1]]{ .orange }
#### Clustering, Lineages & Trajectories
- **Leiden Resolution Sweep ($\gamma \in [0.1, 2.0]$, HW Task 4 & Q6.4):** There is no single "true" $\gamma$—low $\gamma$ merges `T`/`NK` along their shared cytotoxic bridge, while high $\gamma$ resolves naive vs. memory `CD4+` T states.
- **The "Mystery Cluster" (HW Task 5):** The smallest isolated island (`~0.5%`, `PPBP+`, `PF4+`) is **Megakaryocytes / Platelets**—anucleate blood fragments packed with residual spliced transcripts.
- **Continuous Monocyte `DPT` (`Practice 6 Part 10`):** Rooted in `CD14+` Classical Monocytes (`LYZ+`), `DPT` traces smooth in-blood maturation into `FCGR3A+` (`CD16+`, `MS4A7+`) Non-Classical patrolling monocytes.
- **Empirical Waddington Landscape (`Part 11` & HW Q6.5):** Kernel density inversion $U(x, y) = -\log \hat{p}(x, y)$ turns dense attractors into valleys and transition corridors into saddle ridges.
:::

---

# Biology-to-Digital Traceability Map (Part 1 → Parts 2–4)

:::matrix { cols="1fr" }
[[0,0]]
| Biological Mechanism (Part 1) | Physical / Biochemical Constraint | Instrumental & Algorithmic Solution (Parts 2–3) | Practice 6 / Scanpy Workflow (Part 4) |
| :--- | :--- | :--- | :--- |
| **Waddington GRN Attractors & `PcG`/`TrxG`** | `~50–500` target genes co-regulated per master TF; chromatin locks sparse valleys | Marchenko–Pastur spike PCA (`d ≈ 40`) & Riemannian `k-NN` manifold graph | `highly_variable_genes` $\to$ `scale` $\to$ `pca(n_comps=50)` $\to$ `neighbors(n_pcs=40)` |
| **Hematopoiesis (`B` Island vs. `T/NK` Bridge)** | Shared `PRF1`/`NKG7`/`GNLY` cytotoxic granules unite `CD8+` T & `NK`; `PAX5` isolates `B` | Leiden graph modularity $\gamma$ sweep & `PAGA` coarse-grained graph abstraction | `sc.tl.leiden`, `sc.tl.paga`, `rank_genes_groups('wilcoxon')`, `score_genes` |
| **Continuous Maturation & Splicing Lag** | Static `DPT` lacks time arrow; nascent intronic $u(t)$ leads mature exonic $s(t)$ | Diffusion Maps (`DPT`), `velocyto`/`scVelo` ODE velocity, `4sU`+`IAA` (`T→C`) | `sc.tl.diffmap`, `sc.tl.dpt` (`CD14+ → FCGR3A+`), `U = -log p(x,y)` |
| **Solid-Organ ECM & Rare `HSCs` (`~0.05%`)** | `37 °C` protease shears neurons & triggers `FOS`/`JUN` IEGs; `10k` cells miss `0.05%` | Liquid-$\ce{N2}$ `snRNA-seq`, `PFA`-fixed `Split-Pool` ($W^R$) & `10x Flex` probes | Ambient/IEG QC filtering, `100k–1M` atlas integration (`Harmony`/`scVI`) |
| **Tissue Morphogens, Fick Blur & Optics** | Permeabilization $\sigma_{\text{eff}} = \sqrt{\sigma_{\text{diff}}^2 + \text{pitch}^2/12}$; `~200 nm` Abbe floor | `Visium HD` (`2 µm`), `Stereo-seq` (`0.5 µm`), `MERFISH` `MHD4`, `Xenium` `Phi29` `RCA` | `Squidpy` spatial neighbor graphs, `Moran's I` & niche enrichment |
| **Clonal Ancestry & Causal GRN Wiring** | Convergent states hide lineage; observational covariance $\neq$ causal regulation | `Cas9` `NHEJ` scars (`GESTALT`), `dCas9-KRAB` (`H3K9me3`) `CRISPRi`/`a` `Perturb-seq` | `mixscape` perturbation scoring, `MOI` deconvolved `GLM`/`LASSO` |
:::

---

# Summary: Biological Foundations of Cellular State Spaces

:::matrix { cols="1fr 1fr 1fr" gap="18px" .cards }
[[0,0]]{ .blue }
#### 1. Low-D Attractor Geometry
- Mutual-repression TF switches ($n \ge 2$) and antagonistic `PcG`/`TrxG` chromatin memory compress `20,000` genes onto a `~40D` regulon manifold.
- Bone-marrow hematopoiesis directly explains `PBMC3k`'s `8` immune states: isolated `B` & `Platelet` (`PPBP`/`PF4`) islands versus the connected `CD4 T ↔ CD8 T ↔ NK` cytotoxic bridge.

[[0,1]]{ .green }
#### 2. Physical Time & Tissue Fidelity
- Blood monocytes execute continuous `CD14+ → FCGR3A+` maturation captured by `DPT` and $U = -\log\hat{p}$, while splicing lag (`u`/`s`) and `4sU` metabolic labeling inject a physical arrow of time.
- Flash-frozen `snRNA-seq` and `PFA`-fixed `Split-Pool` bypass `37 °C` warm dissociation shearing and `FOS`/`JUN`/`HSP` stress clusters.

[[0,2]]{ .purple }
#### 3. Spatial & Causal Completion
- Spatial transcriptomics must beat Fickian permeabilization blur ($\sigma_{\text{eff}}$), the `~200 nm` Abbe diffraction limit (`MERFISH` `MHD4`), or tissue autofluorescence (`Phi29` `RCA` DNA nanoballs).
- `Cas9` `NHEJ` scars reconstruct mitotic lineage trees while `dCas9-KRAB`/`CRISPRa` `Perturb-seq` turns correlation into causal GRN maps.
:::

> **Next up — Part 2 (Instrumental Methods):** How do `Split-Pool` combinatorial indexing, `Visium HD`/`Stereo-seq` capture arrays, `MERFISH`/`Xenium` optical decoding, and `10x` Feature Barcoding (`Perturb-seq`) physically engineer these assays at million-cell scale?

---
# Reference Textbooks & Primary Sources (Part 1)

:::matrix { cols="50/50" gap="10px" .cards }
[[0,0]]{ .blue }
#### Textbooks & Core Reference Chapters
- **Strachan, T. & Read, A.** *Human Molecular Genetics* (5th Ed., CRC Press, 2019) — Ch. 8 (`CRISPR-Cas9` nuclease domains & `dCas9`) & Ch. 10 (Chromatin states & Waddington landscape).
- **Alon, U.** *An Introduction to Systems Biology* (2nd Ed., CRC Press, 2019) — Ch. 5 (Bistable toggle switch phase portrait) & Ch. 12 (Morphogen patterning).
- **Paro, R., Grossniklaus, U., Santoro, R. & Wutz, A.** *Introduction to Epigenetics* (Springer, 2021) — Ch. 3 (`PcG`/`TrxG` memory) & Ch. 7 (Somatic reprogramming barriers).
- **Abbas, A. K., Lichtman, A. H. & Pillai, S.** *Cellular and Molecular Immunology* (7th Ed., Elsevier) — Ch. 8 (Lymphoid hematopoiesis) & Ch. 10 (`CD8+` CTL/`NK` perforin/granzyme killing).
- **Phillips, R. et al.** *Physical Biology of the Cell* (2nd Ed., Garland Science) — Ch. 13 (3D Fickian flux & Smoluchowski drift-diffusion).
- **Cooper, G. M.** *The Cell: A Molecular Approach* (8th Ed., Oxford) — Ch. 1 (Optical diffraction resolution limit).
- **Brown, T. A.** *Genomes 5* (5th Ed., CRC Press, 2023) — Ch. 6 (`SpCas9` cleavage & `NHEJ` indels) & Ch. 15 (`Phi29` `RCA`).

[[0,1]]{ .green }
#### Primary Literature & Benchmark Datasets
- **Zheng, G. X. Y. et al.** (2017). Massively parallel digital transcriptional profiling of single cells (`PBMC3k` benchmark). *Nature Communications*, 8, 14049.
- **Wolf, F. A. et al.** (2019). `PAGA`: graph abstraction reconciles clustering with trajectory inference. *Genome Biology*, 20, 59.
- **La Manno, G. et al.** (2018) & **Bergen, V. et al.** (2020). RNA velocity of single cells (`velocyto` / `scVelo`). *Nature*, 560, 494–498; *Nature Biotechnology*, 38, 1408–1414.
- **Qiu, Q. et al.** (2020). Massively parallel and time-resolved RNA sequencing (`scNT-seq` `4sU`+`IAA`). *Nature Methods*, 17, 991–1001.
- **van den Brink, S. C. et al.** (2017). Single-cell sequencing reveals dissociation-induced gene expression (`FOS`/`JUN`/`HSP`). *Nature Methods*, 14, 935–936.
- **Chen, K. H. et al.** (2015) & **Janesick, A. et al.** (2023). `MERFISH` (`MHD4`) & `10x Xenium` / `Visium` high-resolution spatial atlases. *Science*, 348, aaa6090; *Nature Communications*, 14, 8353.
- **McKenna, A. et al.** (2016) & **Dixit, A. et al.** (2016). `GESTALT` CRISPR lineage scarring & `Perturb-seq`. *Science*, 353, aaf7907; *Cell*, 167, 1853–1866.
:::

<!-- Part 1 Extracted Figures Manifest (all read-only from /data/BooksSorting/ at 250 DPI + 5 standalone Python plots):
  tb_strachan_fig10_5_waddington.png, tb_alon_fig5_9_toggle.png,
  tb_paro_fig3_3_pcg_trxg.png, tb_strachan_fig10_4_chromatin_states.png,
  tb_abbas_fig8_2_lymphoid_tree.png, tb_abbas_fig10_13_ctl_killing.png,
  tb_phillips_fig13_18_smoluchowski.png, tb_alon_fig12_1_morphogen.png,
  tb_phillips_fig13_12_fick.png, tb_cooper_fig1_25_optics.png,
  tb_brown_fig15_7_rca.png, tb_brown_fig6_8_cas9.png,
  tb_brown_fig6_7_nhej.png, tb_strachan_fig8_18_cas9_domains.png,
  tb_paro_fig7_4_reprogramming.png,
  part1_regulon_manifold_geometry.png, part1_pbmc3k_lineage_markers.png,
  part1_monocyte_maturation_switch.png, part1_splicing_velocity_4su.png,
  part1_organ_dissociation_bias.png
-->
