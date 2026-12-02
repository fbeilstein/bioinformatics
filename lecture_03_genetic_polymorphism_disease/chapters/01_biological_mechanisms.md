:::titlepage
[[top]]
Part 1

[[title]]
Biological Mechanisms

[[subcaption]]
Human SNPs &amp; Diploidy · HWE &amp; Allele Frequency · Hybridization &amp; DNA Damage · Penetrance · Variant Consequences · BRCA1 &amp; Cancer
:::

---
# Curriculum & Biological-to-Digital Roadmap

Every assay choice in Part 2 (`WES Capture`, `Cot-1`, `Fold-80`, `UMIs / Duplex`, `GIAB`, `ClinVar`) and every model in Parts 3–4 (`HWE Bayesian Genotyper`, `freebayes Haplotypes`, `DP ≥ 15`, `AAF Spectrum`, `CLNSIG`) is governed by **human diploid genetics, nucleic-acid biophysics, and molecular pathology**:

:::matrix { .cards cols="1fr 1fr" gap="22px" margin-top: 8px; }
[[0,0]]{ .blue }
### 1. Human Genetic Variation &amp; Diploid Genomes
- **Variation spectrum**: SNPs (`MAF ≥ 1%`) vs. rare SNVs, small indels, MNPs, and structural/copy-number variants (`CNVs` / whole-exon deletions).
- **Diploid autosomes (`3.1 Gb`, `~1.5%` exome `~40 Mb` housing `~85%` of Mendelian pathogenic mutations)**: `0/0` hom-ref, `0/1` het, `1/1` hom-alt, plus **haplotypes &amp; `cis` vs. `trans` phasing** (`|` vs. `/`, compound heterozygosity).
- **Genomic confounders**: high-GC **CpG islands (`70–85%` GC)** over first exons and processed/duplicated **pseudogenes** (`BRCA1P1`, `PMS2CL`).
- *Bridge to Parts 2–4*: `1.5% / 85%` WES leverage, `Fold-80` GC dropout, `MAPQ = 0` pseudogene co-capture, `freebayes` haplotype calling, and diploid genotype classification.

[[0,1]]{ .green }
### 2. Population Genetics &amp; Hardy–Weinberg Priors
- **Allele frequency spectrum (`1000 Genomes` / `gnomAD`)**: $> 99.9\\%$ of sites are `0/0`; purifying selection keeps high-penetrance Mendelian disease alleles ultra-rare (mutation–selection balance, $f \ll 1\\%$), while common variants (`f > 1%`) are overwhelmingly benign.
- **Hardy–Weinberg Equilibrium (HWE)**: random mating $\implies P(0/0)=(1-f)^2,\ P(0/1)=2f(1-f),\ P(1/1)=f^2$, giving $2(1-f)/f$ heterozygote-to-homozygote odds (`198×` at $f = 0.01$!).
- **HWE deviations**: consanguinity/inbreeding, population structure (Wahlund effect), and genotyping artifacts.
- *Bridge to Parts 2–4*: Homework Task 3 **HWE Bayesian prior**, `gnomAD` ACMG Benign rule, and SNP microarrays (common GWAS) vs. WES/WGS (rare/*de novo*).
:::

---
# Curriculum (Continued): Biophysics, Pathology & BRCA1

:::matrix { .cards cols="1fr 1fr" gap="20px" margin-top: 8px; }
[[0,0]]{ .purple }
### 3. Hybridization Thermodynamics &amp; Pre-PCR Damage
- **Duplex hybridization ($\Delta G^\circ = \Delta H^\circ - T\Delta S^\circ$, $T_m$)**: RNA–DNA heteroduplex stability, intramolecular hairpins &amp; G-quadruplexes in GC-rich exons, and **mismatch/indel destabilization** ($\Delta\Delta G > 0 \implies e^{-\Delta\Delta G/RT} < 1$ capture drop).
- **Biotin–streptavidin affinity** ($K_d \approx 10^{-14}\text{ M}$) anchoring magnetic bead pull-down against stringent washes.
- **Pre-PCR single-strand DNA lesions**: FFPE hydrolytic deamination ($\ce{C -> U}$, reading `C>T`) and oxidative `8-oxoG` ($\ce{G -> T}$) affect **one strand only**.
- *Bridge to Parts 2–4*: **reference capture bias** (`rs3092994` het AAF `0.475`), GC dropout, and why **Duplex UMIs (`DCS`)** beat single-strand UMIs (`SSCS`) down to `10⁻⁷`.

[[0,1]]{ .orange }
### 4. Mendelian Inheritance, Penetrance &amp; Dominance
- **Inheritance modes**: autosomal dominant (AD), autosomal recessive (AR &amp; compound het), X-linked, and *de novo* germline mutations (`NA12878` parental trio validation).
- **Penetrance vs. Variable Expressivity**: probability of expressing a trait (complete vs. **incomplete / age-dependent penetrance**, e.g., *BRCA1* lifetime breast `~60–72%`, ovarian `~40–45%`) vs. clinical severity range.
- **Pathogenic mechanisms**: **Loss-of-Function (LoF)** (haploinsufficiency, recessive deficiency, tumor suppression), **dominant-negative** subunit poisoning, and **Gain-of-Function (GoF)** activation.
- *Bridge to Parts 2–4*: ACMG/AMP 5-tier clinical framework (Pathogenic $\to$ VUS $\to$ Benign) &amp; pedigree co-segregation.

[[1,0]]{ .blue }
### 5. Molecular Consequences: Why Missense $\ne$ Pathogenic
- **Coding &amp; non-coding consequence hierarchy**:
  - **Synonymous / Intronic / UTR**: typically benign unless hitting canonical `±1–2 bp` `GT–AG` splice sites or splice enhancers (`rs1060915`, `rs16940`).
  - **Missense**: tolerated on solvent-exposed loops (**Benign ★★★** in `NA12878`: `rs1799966`, `rs16942`, `rs16941`, `rs799917`), yet **pathogenic LoF** when disrupting buried cores, catalytic sites, or metal-binding motifs!
  - **Nonsense &amp; Frameshift indels**: premature `STOP` $\implies$ **Nonsense-Mediated mRNA Decay (NMD)** or non-functional truncation (`chr17:43,071,077 T>TC` pathogenic frameshift vs. `T>C` benign missense!).
- *Bridge to Parts 2–4*: matching exact `(CHROM, POS, REF, ALT)` in `ClinVar` and resolving `VUS` via Saturation Genome Editing (`SGE`).

[[1,1]]{ .green }
### 6. Case Study: *BRCA1* (`17q21.31`), HR Repair &amp; Cancer
- ***BRCA1* biology**: 23 exons (`3.4 kb` Exon 11, minus strand) coordinating **homologous recombination (HR)** repair of DNA double-strand breaks (`DSBs`); pathogenic missense hotspots cluster in the $\ce{Zn^{2+}}$-binding **`RING`** domain (`BARD1` E3 ligase, e.g. `C61G`) and tandem **`BRCT`** phosphopeptide repeats (*PARP-inhibitor synthetic lethality*).
- **Knudson's Two-Hit Hypothesis**: dominant pedigree risk (`0/1` germline hit, `VAF ≈ 50%`), **recessive at the cellular level** — tumorigenesis requires a somatic second hit (`LOH`, somatic mutation, or promoter hypermethylation).
- **Germline vs. Somatic / `ctDNA` genetics**: tumor purity &amp; clonal heterogeneity (`VAF = 5–20%`) and plasma `ctDNA` (`0.1–1%`) break diploid HWE, driving Part 2's `500–20,000×` UMI panels and Part 3's AAF spectrum diagnostics.
:::

---
# Reference Textbooks & Source Material

Conceptual explanations and textbook illustrations in Part 1 are drawn from the following standard university references:

:::matrix { cols="1fr" margin-top: 6px; }
[[0,0]]{ .dense }
| Reference Textbook | Edition / Publisher | Core Chapters Used | Topics & Visuals Supplied to Part 1 |
| :--- | :--- | :--- | :--- |
| **Strachan T., Read A.** *Human Molecular Genetics* | 5th Ed. (CRC Press / Garland Science, 2019) | Ch. 5, 6 (`6.3`), 9, 11, 12, 16, 19 | Pedigrees &amp; Mendelian patterns, nucleic-acid hybridization principles, pseudogenes &amp; CpG islands, human variation &amp; HWE (`Ch. 12`), molecular pathology (LoF/GoF, NMD, why missense $\ne$ pathogenic, `ClinVar`/`VUS`), *BRCA1* HR repair, Knudson two-hit &amp; somatic cancer genomics |
| **Nussbaum R. L., McInnes R. R., Willard H. F., Hamosh A.** *Thompson &amp; Thompson Genetics in Medicine* | 8th Ed. (Elsevier, 2016) | Ch. 4, 7, 9, 11, 15, 18 | Human SNPs, indels &amp; polymorphism vs. mutation, autosomal dominant/recessive inheritance, incomplete/age-dependent penetrance &amp; expressivity, HWE &amp; population variation, LoF/dominant-negative/GoF mechanisms, *BRCA1* hereditary breast–ovarian cancer, clinical exome genomics |
| **Kumar V., Abbas A. K., Aster J. C.** *Robbins &amp; Cotran Pathologic Basis of Disease* | 10th Ed. (Elsevier, 2021) | Ch. 5, Ch. 7, Ch. 23 | Clinical pathology of Mendelian disorders (penetrance, expressivity, haploinsufficiency), neoplasia &amp; Knudson two-hit tumor suppression, *BRCA1/2* homologous recombination deficiency, tumor clonal heterogeneity, hereditary breast cancer |
| **Cooper G. M.** *The Cell: A Molecular Approach* | 8th Ed. (Sinauer Associates / Oxford, 2019) | Ch. 7 (`7.2`), Ch. 20 | Molecular mechanism of DNA double-strand break repair by homologous recombination (`BRCA1/2` / `RAD51`), cell-cycle checkpoints, oncogenes vs. tumor suppressor genes, somatic mutation accumulation in cancer |
| **Nelson D. L., Cox M. M., Hoskins A. A.** *Lehninger Principles of Biochemistry* | 8th Ed. (W. H. Freeman, 2021) | Ch. 8 (`8.2–8.3`), Ch. 25 (`25.2–25.3`) | Duplex hybridization thermodynamics ($T_m$, mismatch $\Delta\Delta G$, G-quadruplexes), high-affinity non-covalent ligand binding, pre-PCR single-strand chemical damage (hydrolytic $\ce{C -> U}$ deamination, oxidative `8-oxoG`), homologous recombination biochemistry |
| **Futuyma D. J., Kirkpatrick M.** *Evolution* | 4th Ed. (Sinauer Associates, 2017) | Ch. 5, Ch. 7 | Population-genetics derivation of Hardy–Weinberg Equilibrium, mutation–selection balance keeping lethal/high-penetrance disease alleles rare ($f \ll 1\\%$), inbreeding &amp; Wahlund population stratification |
:::

<!-- Read-only source library manifest (/data/BooksSorting/ — NEVER modify source files; copy/extract figures into lecture_03_genetic_polymorphism_disease/images/):
1. Біологія/Генетика/Strachan T., Read A., Human Molecular Genetics.pdf
2. Біологія/Генетика/Nussbaum R., McInnes R., Willard H., Hamosh A., Thompson & Thompson Genetics in Medicine.pdf
3. Медицина/Kumar V., Abbas A., Aster J., Robbins and Cotran Pathologic basis of disease.pdf
4. Біологія/Молекулярна біологія/Cooper G., The Cell. A Molecular Approach.pdf
5. Хімія/Біохімія/Nelson D., Cox M., Lehninger principles of biochemistry, Ed.8.pdf
6. Біологія/Еволюція/Futuyma D., Kirkpatrick M., Evolution.pdf
-->
