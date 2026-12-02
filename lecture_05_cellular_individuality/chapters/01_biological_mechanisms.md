:::titlepage
[[top]]
Part 1

[[title]]
Biological Mechanisms

[[subcaption]]
Tissue Heterogeneity · Transcriptional Bursting · Lysis &amp; Microfluidic Physics · mtDNA &amp; Apoptosis · Human PBMCs · Multimodal Chromatin
:::

---
# Curriculum & Biological-to-Digital Roadmap

Every physical design choice in Part 2 (`Ficoll`, laminar `Re ≪ 1` chips, close-packed hydrogel beads, `DTT` + `TSO`, `CITE-seq`, `Multiome`) and every QC algorithm in Parts 3–4 (`Knee Plot`, `EmptyDrops`, `1.4826 MAD`, `Scrublet`, `Poisson Dropout`, `UMI Collisions`, `CP10k`) solves a **cellular, biophysical, or immunological mechanism**:

:::matrix { .cards cols="1fr 1fr" gap="22px" margin-top: 8px; }
[[0,0]]{ .purple }
### 1. Tissue Heterogeneity, Microenvironments &amp; Cell Scale
- **Multicellular specialization**: coexisting immune, stromal, and epithelial lineages plus rare (`1–2%`) stem or drug-resistant clones share one genome via differential **heterochromatin silencing** (`>50%` of genes silenced per lineage).
- **Simpson's bulk-averaging paradox**: blending subtypes measures only $\bar{y}_g = \sum_c \pi_c \mu_{c,g}$, erasing bimodal mixtures and rare clones — and explaining why **heterotypic doublets** (`B + Monocyte`) fabricate fake hybrid states.
- **Cell-volume &amp; RNA-budget scaling**: mammalian cells (`~0.5–4 pL`, `50k–300k` mRNAs) vary $30\times$ across resting lymphocytes, anucleate platelets, and large monocytes — yet sit $1{,}000\times$ denser than `1 nL` oil droplets.
- *Bridge to Parts 2–4*: biological silence in `97%` sparsity, `Knee Plot` cliff &amp; `EmptyDrops` small-cell rescue, `Scrublet` bridges, and `CP10k` library-size scaling.

[[0,1]]{ .blue }
### 2. Transcriptional Bursting &amp; Single-Cell Sparsity
- **Two-state telegraph promoter kinetics** (chromatin opening/closing &amp; episodic Pol II bursts):
  $$\text{OFF} \underset{k_{\text{off}}}{\overset{k_{\text{on}}}{\rightleftharpoons}} \text{ON} \xrightarrow{k_{\text{syn}}} \text{mRNA} \xrightarrow{\gamma} \varnothing$$
- **Burst size ($b = k_{\text{syn}}/k_{\text{off}}$) &amp; frequency ($k_{\text{on}}$)**: single-cell mRNA counts obey a Beta–Poisson / Negative Binomial law with $\operatorname{Var}/\mu = 1 + b > 1$ and excess zeros $P_{\text{NB}}(0) = (1 + \alpha\mu)^{-1/\alpha} > e^{-\mu}$.
- **Three distinct origins of `97%` zeros**: (1) epigenetic silence, (2) transcriptional bursting, and (3) technical binomial thinning (`q ≈ 10–20%` RT capture $\implies P(0) = e^{-\mu}$ at low $\mu$).
- *Bridge to Parts 2–4*: `PBMC3k`'s exact zero-fraction transition (`μ < 0.1` Poisson vs. `μ ≥ 1` biological overdispersion, $\operatorname{Var}/\mu = 3.78$).
:::

---
# Curriculum (Continued): Lysis, Apoptosis, PBMCs & Multimodal Layers

:::matrix { .cards cols="1fr 1fr" gap="20px" margin-top: 8px; }
[[0,0]]{ .orange }
### 3. Membrane Lysis, Hydrogel Chemistry &amp; Microfluidics
- **Detergent lysis kinetics**: non-ionic surfactants (`NP-40`/`Triton X-100` above CMC) form mixed phospholipid–detergent micelles, rupturing plasma membranes in milliseconds inside `1 nL` droplets while preserving `M-MLV RT` activity.
- **Redox &amp; RT enzymology**: `DTT` reduces bead disulfide ($\ce{-S-S-}$) crosslinks to release `Poly(dT)` oligos; `M-MLV` adds untemplated `CCC` at the 5' cap for `rGrGrG` `TSO` template switching.
- **ECM dissociation vs. nuclei**: protease digestion (`37 °C` collagenase risks `FOS`/`JUN`/`HSP` stress &amp; shear) vs. `4 °C` cold proteases or **`snRNA-seq`** nuclei (frozen tumors/neurons; loses cytoplasmic mRNA &amp; `MT-`).
- **Low-Reynolds laminar flow ($\operatorname{Re} = \rho v D/\eta \approx 0.1 \ll 1$)**: turbulence-free streamlines + capillary pinch-off (`Ca`) + deformable hydrogel close-packing (`82%` 1-bead vs. `36.8%` Poisson).

[[0,1]]{ .green }
### 4. `mtDNA`, Organelle Anchoring &amp; Apoptotic Leakage
- **Human circular `mtDNA` (`16.6 kb`)**: encodes exactly **13 polyadenylated `MT-` OXPHOS genes** (Complex I `MT-ND1..6/4L`, III `MT-CYB`, IV `MT-CO1..3`, V `MT-ATP6/8` — distinct from nuclear-encoded mitochondrial genes!).
- **Apoptosis &amp; size-asymmetric cytoplasmic leakage**: plasma-membrane perforation lets small soluble cytoplasmic mRNAs (`~10–30 nm`, high Stokes–Einstein diffusivity $D = k_B T / (6\pi\eta r)$) escape into ambient buffer while bulky **`~0.5–1 μm` double-membrane mitochondria** stay trapped in the collapsed cytoskeleton!
- **Mass-balance &amp; tissue baselines**: explains both the **`2% → 50%` `MT-` spike** (Homework Q3) and **`3×` `MT-` ambient soup** (`6.62%` vs. `2.15%`), while heart/kidney cells naturally sit at `8–15%` (`MAD` beats fixed `5%`!).

[[1,0]]{ .blue }
### 5. Human Peripheral Blood &amp; `PBMC3k` Immune Biology
- **Ficoll-Paque density separation (`1.077 g/mL`)**: pellets dense erythrocytes &amp; granulocytes while floating the **PBMC buffy coat** (plus residual anucleate platelets).
- **Major PBMC lineages** *(bridging directly into Lecture 6 clustering)*:
  - **T cells (`50–70%`, `CD3D`, `CD4`/`CD8A`) &amp; NK cells (`5–15%`)**: small resting cells (`6–8 μm`, `~2k` UMIs, TCR `V(D)J`).
  - **B cells (`5–15%`, `MS4A1`, `CD19`)**: humoral immunity (BCR `V(D)J`).
  - **Monocytes (`10–25%`, `CD14`, `LYZ`, `FTL`) &amp; DCs**: larger myeloid phagocytes (`12–20 μm`, $3\text{–}5\times$ higher mRNA &amp; UMI saturation ceiling!).
  - **Abundant structural/housekeeping drivers**: `MALAT1`, `B2M` (Cell Hashing target), `TMSB4X`, ribosomal `RPS`/`RPL` (Homework Task 3).

[[1,1]]{ .purple }
### 6. Surface Proteomes &amp; Open Chromatin (Multimodal Preview)
- **mRNA vs. protein copy discordance**: stable surface receptors (`CD4`, `CD8`, `CD19`, `CD14`) exist at `10⁴–10⁶` proteins/cell even when cognate mRNAs sit at `1–10` copies (`50–80%` RT dropout) $\implies$ motivates **`CITE-seq`** poly-A antibody-derived tags (`ADTs`) and **`Cell Hashing` (`HTOs`)**.
- **Nucleosome packaging &amp; accessible enhancers**: nucleosome-free euchromatin at active promoters/enhancers exposes linker DNA to hyperactive **Tn5 transposase** (`10x Multiome` `scATAC-seq + scRNA-seq`, linking cis-regulatory elements to transcription inside the same nucleus!).
:::

---
# Reference Textbooks & Source Material

Conceptual explanations and textbook illustrations in Part 1 are drawn from the following standard university references:

:::matrix { cols="1fr" margin-top: 6px; }
[[0,0]]{ .dense }
| Reference Textbook | Edition / Publisher | Core Chapters Used | Topics & Visuals Supplied to Part 1 |
| :--- | :--- | :--- | :--- |
| **Abbas A. K., Lichtman A. H., Pillai S.** *Cellular and Molecular Immunology* | 7th Ed. (Elsevier / Saunders, 2012) | Ch. 2, Ch. 4, Ch. 8, Appendix IV | Human PBMC immune lineages (T, B, NK, Monocytes, DCs), surface `CD` markers (`CD3`, `CD4`, `CD8`, `CD14`, `CD19`, `B2M`), TCR/BCR `V(D)J` recombination (`10x 5'`), monoclonal antibody staining &amp; **FACS** flow cytometry |
| **Lodish H., Berk A., Kaiser C. A., et al.** *Molecular Cell Biology* | 9th Ed. (W. H. Freeman, 2021) | Ch. 7, Ch. 10 (`10.1–10.2`), Ch. 22 (`22.4`) | Euchromatin vs. heterochromatin silencing &amp; accessible enhancers, lipid bilayer architecture &amp; non-ionic detergent micellar lysis, regulated **apoptosis** (mitochondrial permeabilization, caspases, membrane rupture) |
| **Kumar V., Abbas A. K., Aster J. C.** *Robbins &amp; Cotran Pathologic Basis of Disease* | 10th Ed. (Elsevier, 2021) | Ch. 2 | Cellular pathology of **apoptosis vs. necrosis**, plasma-membrane perforation kinetics, cytoplasmic leakage vs. intact organelle retention, tissue dissociation injury |
| **Nelson D. L., Cox M. M., Hoskins A. A.** *Lehninger Principles of Biochemistry* | 8th Ed. (W. H. Freeman, 2021) | Ch. 11 (`11.1–11.2`), Ch. 19 (`19.1`, `19.4–19.5`), Ch. 26 (`26.3`) | Amphipathic detergents &amp; CMC membrane solubilization, disulfide ($\ce{-S-S-}$) redox chemistry, **human circular `mtDNA` &amp; 13 `MT-` OXPHOS genes** (Complexes I, III, IV, V), mitochondrial apoptosis, reverse transcriptase |
| **Cooper G. M.** *The Cell: A Molecular Approach* | 8th Ed. (Sinauer Associates / Oxford, 2019) | Ch. 13 (`13.1`), Ch. 14, Ch. 15 (`15.1`), Ch. 16, Ch. 19 (`19.3`) | Mitochondrial genome &amp; double-membrane `~1 μm` organelle structure, cytoskeletal anchoring, plasma membrane &amp; extracellular matrix (`ECM`) dissociation biology, programmed cell death |
| **Phillips R., Kondev J., Theriot J., Garcia H.** *Physical Biology of the Cell* | 2nd Ed. (Garland Science, 2013) | Ch. 12 (`12.4`), Ch. 13 (`13.1`, `13.3`), Ch. 19 (`19.3`) | **Low-Reynolds-number fluid mechanics ($\operatorname{Re} \ll 1$)** governing microfluidic chips, **Stokes–Einstein cytoplasmic diffusion** vs. large trapped organelles &amp; capture kinetics, **two-state transcriptional bursting** &amp; super-Poisson mRNA distributions |
:::

<!-- Read-only source library manifest (/data/BooksSorting/ — NEVER modify source files; copy/extract figures into lecture_05_cellular_individuality/images/):
1. Біологія/Імунологія/Abbas A., Lichtman A., Pillai S., Cellular and molecular immunology.pdf
2. Біологія/Молекулярна біологія/Lodish H., Berk A., Kaiser C., Krieger M., Bretscher A., Ploegh H., Martin K., Yaffe M., Amon A., Molecular Cell Biology.pdf
3. Медицина/Kumar V., Abbas A., Aster J., Robbins and Cotran Pathologic basis of disease.pdf
4. Хімія/Біохімія/Nelson D., Cox M., Lehninger principles of biochemistry, Ed.8.pdf
5. Біологія/Молекулярна біологія/Cooper G., The Cell. A Molecular Approach.pdf
6. Біологія/Системна біологія/Phillips R., Kondev J., Theriot J., Garcia H., Physical Biology of the Cell.pdf
-->
