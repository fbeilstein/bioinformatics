:::titlepage
[[top]]
Part 1

[[title]]
Biological Mechanisms

[[subcaption]]
Waddington's Landscape &amp; GRN Attractors · Hematopoiesis &amp; PBMC Lineages · Splicing Velocity &amp; Time · Solid-Organ ECM &amp; Fixation · Spatial Biophysics · CRISPR Lineage &amp; Causality
:::

---
# Curriculum &amp; Biological-to-Digital Roadmap

Every experimental platform in Part 2 (`Split-Pool`, `10x Flex`, `snRNA-seq`, `Visium HD`, `MERFISH`, `Xenium`, `4sU` pulse labeling, `GESTALT`, `Perturb-seq`) and every manifold algorithm in Parts 3–4 (`HVG`, `PCA`, `k-NN`, `Leiden`, `PAGA`, `DPT`, `UMAP`, `Wilcoxon`, `KDE` pseudo-potential) encodes a **developmental, immunological, chemical, or biophysical mechanism**:

:::matrix { .cards cols="1fr 1fr" gap="22px" margin-top: 8px; }
[[0,0]]{ .purple }
### 1. Waddington's Landscape, GRN Attractors &amp; Manifold Geometry
- **Epigenetic landscape &amp; bistable switches**: Conrad Waddington's valleys (1957) represent stable differentiated **attractor basins** sustained by self-reinforcing master TF loops; mutually repressive **toggle switches** (e.g., `PU.1` vs. `GATA1` driving myeloid/erythroid bifurcation) form saddle points that lock lineage commitment.
- **Epigenetic barrier chemistry**: **Polycomb (`PRC2` depositing `H3K27me3`)**, constitutive heterochromatin (`H3K9me3`), and CpG DNA methylation (`5mC`) physically silence alternative fates, erecting chromatin ridges that prevent spontaneous dedifferentiation.
- **Why cells lie on a low-dimensional manifold**: shared TF regulons force thousands of genes to co-vary coherently, confining cells from $\mathbb{R}^{20{,}000}$ onto a curved Riemannian submanifold where co-regulated gene modules add constructively into top PCs (`PC1–PC40`) above isotropic Marchenko–Pastur noise.
- *Bridge to Parts 2–4*: `HVG` selection, 40D `PCA` denoising, `Leiden` attractor basins, `PAGA` saddle-pass edges, `KDE` pseudo-potential $U(\mathbf{x}) = -\log(\hat{p}+\epsilon)$, and causal `Perturb-seq`.

[[0,1]]{ .blue }
### 2. Hematopoiesis &amp; Immune Lineage Determination (`PBMC3k` Atlas)
- **Hierarchical bone-marrow hematopoiesis**: rare **Hematopoietic Stem Cells (`HSCs`, `~0.05%` — motivating `67k+` organ atlases)** branch into the **Common Lymphoid Progenitor (`CLP`)** and **Common Myeloid Progenitor (`CMP`)**.
- **Lymphoid lineages (`CLP`)**:
  - **CD4⁺ Helper T** (`IL7R`, `CCR7`, `LDHB`), **CD8⁺ Cytotoxic T** (`CD8A`, `CD8B`, `GZMK`), and **NK cells** (`GNLY`, `NKG7`, `KLRD1` — shared cytotoxic granule effectors with CD8 T explaining the `CD4 T ↔ CD8 T ↔ NK` PAGA bridge).
  - **B cells** (`MS4A1`/CD20, `CD79A`, `CD79B` — diverged early in bone marrow; zero PAGA edges to monocytes).
- **Myeloid lineages (`CMP`)**: **CD14⁺ Classical Monocytes** (`CD14`, `LYZ`, `S100A8/A9`), **FCGR3A⁺ (`CD16⁺`) Non-Classical Monocytes** (`FCGR3A`, `MS4A7`, `LST1`), **Dendritic cells** (`FCER1A`, `CST3`, `CLEC10A`, `<1%`), and anucleate **Megakaryocytes / Platelets** (`PPBP`, `PF4`, `<1%` — Homework Task 5).
- *Bridge to Parts 2–4*: `Wilcoxon` marker discovery, `score_genes` module scoring, `Leiden` resolution $\gamma$ hierarchy, and `PAGA` topology validation.
:::

---
# Curriculum (Continued): Dynamics, Tissues, Space &amp; Causality

:::matrix { .cards cols="1fr 1fr" gap="20px" margin-top: 8px; }
[[0,0]]{ .orange }
### 3. Continuous Transitions, Splicing Kinetics &amp; Physical Time
- **Discrete islands vs. active maturation bridges**: peripheral B and T cells completed commitment upstream in bone marrow and thymus, whereas circulating **Classical (`CD14++ CD16−`) $\to$ Non-Classical (`CD14+ CD16++`) monocytes** mature continuously in blood (`CD14`/`LYZ` fall while `FCGR3A`/`MS4A7` rise monotonically — Practice 6 Q5).
- **Co-transcriptional splicing ODE &amp; RNA velocity**: intron excision lag ($\dot{u} = \alpha(t) - \beta u,\ \dot{s} = \beta u - \gamma s$) creates clockwise phase portraits sampled via intronic poly(A) internal priming, breaking the time-reversal ambiguity of static `DPT` snapshots.
- **Metabolic pulse chemistry (`4sU` + `IAA`)**: live cells incorporate **4-thiouridine (`4sU`)** into nascent RNA; iodoacetamide (`IAA`) thiol alkylation converts `4sU` to a cytidine-like base during RT (diagnostic $\ce{T -> C}$ transitions), stamping physical time onto newly transcribed molecules.

[[0,1]]{ .green }
### 4. Solid-Organ ECM, Stress Artifacts &amp; Fixed Micro-Reactors
- **Extracellular matrix (`ECM`) &amp; fragile parenchymal cells**: collagen, laminin, and integrin networks anchor long-axon neurons, `>100 μm` cardiomyocytes, and buoyant adipocytes across `50–200+` organ niches (`<0.05%` rare cells).
- **Warm dissociation bias &amp; `IEG` artifacts**: `37 °C` protease digestion selectively destroys fragile parenchymal cells (skewing composition $3\text{–}5\times$ toward resilient fibroblasts/immune cells) and activates **Immediate-Early Stress Genes (`FOS`, `JUN`, `EGR1`, `HSPA1A`)** fabricating artificial `Leiden` clusters.
- **Fixation chemistry &amp; nuclear isolation**: **formaldehyde / PFA ($\ce{HCHO}$)** methylene crosslinking immobilizes mRNAs so permeabilized fixed cells serve as intact micro-reactors (`Split-Pool` $W^R$ barcoding &amp; `10x Flex` FFPE probe capture), while flash-frozen **`snRNA-seq`** recovers unbiased nuclei enriched in unspliced introns.

[[1,0]]{ .blue }
### 5. Spatial Niches, Lateral Diffusion &amp; In Situ Optics
- **Native `(x, y, z)` tissue architecture**: paracrine morphogen gradients, cortical layers, and tumor–immune borders encode cellular interactions erased by dissociation.
- **Fickian diffusion floor ($\sigma_{\text{diff}} \sim \sqrt{2Dt}$)**: lateral mRNA spreading during slide permeabilization enforces the physical resolution ceiling $\sigma_{\text{eff}} = \sqrt{\sigma_{\text{diff}}^2 + \text{pitch}^2/12}$ on spatial capture arrays (`Visium`, `Visium HD`, `Stereo-seq`).
- **Optical diffraction &amp; enzymatic amplification**: visible light's `~200–300 nm` Abbe diffraction limit and `4–5` fluorophore spectral ceiling motivate combinatorial **`MERFISH`** (`MHD4` binary codebooks); clinical FFPE autofluorescence is overcome by single-base-specific **padlock ligation** + isothermal **`Phi29` Rolling-Circle Amplification (`RCA`)** generating bright `~300 nm` DNA nanoballs (`Xenium` / `CosMx`).

[[1,1]]{ .purple }
### 6. `CRISPR-Cas9` Lineage Scars &amp; Causal GRN Perturbations
- **Heritable clonal scarring (`SpCas9` + `NHEJ`)**: `sgRNA`-guided `SpCas9` cleaves target DNA next to a `5'-NGG-3'` `PAM` via HNH (`H840`) and RuvC domains; error-prone **Non-Homologous End Joining (`NHEJ`)** creates permanent, heritable indel "scars" transmitted from mother to daughter cells (`GESTALT` / `LINNAEUS` — separating true clonal ancestry from convergent transcriptomes).
- **Epigenetic silencing &amp; causal `Perturb-seq`**: catalytically dead **`dCas9` (`D10A/H840A`) fused to `KRAB`** recruits `KAP1`/`SETDB1` to deposit repressive `H3K9me3` heterochromatin (**CRISPRi**) — or transcriptional activators (**CRISPRa**) — delivered via pooled lentivirus (`MOI ≈ 0.1–0.3` single-gene vs. `MOI = 5–15` enhancer screens) to causally push cells over Waddington barriers.
:::

---
# Reference Textbooks &amp; Source Material

Conceptual explanations and textbook illustrations in Part 1 are drawn from the following standard university references:

:::matrix { cols="1fr" margin-top: 6px; }
[[0,0]]{ .dense }
| Reference Textbook | Edition / Publisher | Core Chapters Used | Topics &amp; Visuals Supplied to Part 1 |
| :--- | :--- | :--- | :--- |
| **Strachan T., Read A.** *Human Molecular Genetics* | 5th Ed. (CRC Press / Garland Science, 2019) | Ch. 4 (`4.1–4.2`), Ch. 8 (`8.4–8.5`), Ch. 10 (`10.1–10.4`) | **Waddington's epigenetic landscape (`Fig. 10.5`)**, mammalian stem-cell hierarchies &amp; fate commitment (`PU.1`/`GATA1`), chromatin accessibility &amp; epigenetic memory, programmable **`CRISPR-Cas9`** (`PAM`, `NHEJ` indel editing) &amp; gene silencing |
| **Paro R., Grossniklaus U., Santoro R., Wutz A.** *Introduction to Epigenetics* | 1st Ed. (Springer, 2021 — Open Access) | Ch. 1, Ch. 3 (`3.1–3.5`), Ch. 7 (`7.2–7.4`) | Histone modification &amp; DNA methylation (`5mC`) chemistry, **Polycomb (`PcG`/`H3K27me3`) &amp; Trithorax (`TrxG`) cellular fate memory** maintaining Waddington ridges, adult stem cells &amp; chromatin dynamics during cellular reprogramming |
| **Abbas A. K., Lichtman A. H., Pillai S.** *Cellular and Molecular Immunology* | 7th Ed. (Elsevier / Saunders, 2012) | Ch. 2, Ch. 4, Ch. 8, Ch. 10, Ch. 11 | Bone-marrow **hematopoiesis (`HSC → CLP / CMP`)**, maturation &amp; canonical markers of all 8 `PBMC3k` immune lineages (`CD4`/`CD8` T, `NK` cytotoxic granules `GNLY`/`NKG7`, `B` `CD20`/`CD79A`, `CD14⁺` vs. `CD16⁺`/`FCGR3A` monocytes, DCs, megakaryocytes/platelets) |
| **Lodish H., Berk A., Kaiser C. A., et al.** *Molecular Cell Biology* | 9th Ed. (W. H. Freeman, 2021) | Ch. 4 (`4.2`), Ch. 6 (`6.5–6.6`), Ch. 8 (`8.6`), Ch. 20 (`20.1–20.4`), Ch. 22 (`22.1–22.3`) | Light/fluorescence microscopy &amp; optical diffraction limit, **in situ mRNA hybridization (`smFISH`)**, **`CRISPR-Cas9` / `CRISPRi` (`dCas9`) / `CRISPRa` &amp; pooled sgRNA screens**, solid-organ **ECM** (collagen, laminin, integrins), stem-cell niches &amp; asymmetric division |
| **Alon U.** *An Introduction to Systems Biology: Design Principles of Biological Circuits* | 2nd Ed. (CRC Press, 2020) | Ch. 5 (`5.1`), Ch. 6 (`6.5`), Ch. 12 | Developmental **GRN motifs**, positive-feedback &amp; mutually repressive **toggle switches** generating **bistability, hysteresis, and attractor memory**, Waddington canalization &amp; robust morphogen spatial patterning |
| **Phillips R., Kondev J., Theriot J., Garcia H.** *Physical Biology of the Cell* | 2nd Ed. (Garland Science, 2013) | Ch. 13 (`13.1–13.3`), Ch. 19 (`19.3`), Ch. 20 (`20.3`) | **Fickian diffusion** ($L \sim \sqrt{2Dt}$, explaining lateral mRNA blurring on spatial arrays), **Smoluchowski potential landscapes** (`13.2.4`, physical basis of KDE pseudo-potential), mRNA synthesis/degradation ODEs &amp; **multistable genetic switches (`19.3.5`)**, reaction–diffusion gradients |
| **Brown T. A.** *Genomes* | 5th Ed. (CRC Press, 2023) | Ch. 6 (`6.2`), Ch. 14 (`14.2–14.3`), Ch. 15 (`15.1`) | `CRISPR-Cas9` cleavage &amp; `NHEJ` repair, chromatin &amp; transcriptome remodeling during cellular differentiation, and **rolling-circle DNA amplification (`Fig. 15.7`)** underlying isothermal `Phi29` `RCA` DNA nanoballs in `Xenium`/`CosMx` |
:::

<!-- Read-only source library manifest (/data/BooksSorting/ — NEVER modify source files; copy/extract figures into lecture_06_cellular_state_spaces/images/):
1. Біологія/Генетика/Strachan T., Read A., Human Molecular Genetics.pdf
2. Біологія/Молекулярна біологія/Paro R., Grossniklaus U., Santoro R., Wutz A., Introduction to Epigenetics.pdf
3. Біологія/Імунологія/Abbas A., Lichtman A., Pillai S., Cellular and molecular immunology.pdf
4. Біологія/Молекулярна біологія/Lodish H., Berk A., Kaiser C., Krieger M., Bretscher A., Ploegh H., Martin K., Yaffe M., Amon A., Molecular Cell Biology.pdf
5. Біологія/Системна біологія/Alon U., An Introduction to Systems Biology. Design Principles of Biological Circuits.pdf
6. Біологія/Системна біологія/Phillips R., Kondev J., Theriot J., Garcia H., Physical Biology of the Cell.pdf
7. Біологія/Генетика/Brown T., Genomes.pdf
-->
