:::titlepage
[[top]]
Part 1

[[title]]
Biological Mechanisms

[[subcaption]]
Human SNPs &amp; Diploidy · HWE &amp; Allele Frequency · Hybridization &amp; DNA Damage · Penetrance · Variant Consequences · BRCA1 &amp; Cancer
:::

---
# Biological Roadmap

Every clinical assay in **Part 2** (`WES Capture`, `Fold-80`, `Duplex UMIs`, `GIAB`, `ClinVar`) and every model in **Parts 3–4** (`HWE Bayesian Genotyper`, `freebayes`, `AAF Spectrum`, `CLNSIG`) is governed by human diploid genetics and molecular pathology:

:::static-diagram { width=96% center }
{
  "nodes": [
    { "id": "p1", "label": "1. Human SNPs,\nIndels & Diploidy",      "x": 15,  "y": 55, "width": 175, "height": 68, "style": "fill: #2563eb; color: #fff;" },
    { "id": "p2", "label": "2. Population AF\n& HWE Priors",          "x": 215, "y": 55, "width": 175, "height": 68, "style": "fill: #16a34a; color: #fff;" },
    { "id": "p3", "label": "3. Hybridization &\nPre-PCR Damage",      "x": 415, "y": 55, "width": 175, "height": 68, "style": "fill: #7c3aed; color: #fff;" },
    { "id": "p4", "label": "4. Inheritance,\nPenetrance & Dosage",    "x": 615, "y": 55, "width": 175, "height": 68, "style": "fill: #ea580c; color: #fff;" },
    { "id": "p5", "label": "5. Consequences,\nNMD & Missense",        "x": 815, "y": 55, "width": 180, "height": 68, "style": "fill: #0284c7; color: #fff;" },
    { "id": "p6", "label": "6. BRCA1, HR Repair\n& Knudson Two-Hit",  "x": 1020,"y": 55, "width": 185, "height": 68, "style": "fill: #dc2626; color: #fff;" }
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

:::matrix { .cards cols="1fr 1fr 1fr" gap="20px" margin-top: 14px; }
[[0,0]]{ .blue }
### Diploidy, HWE &amp; Capture
Variation classes, `cis`/`trans` phasing, **HWE priors**, hybridization $\Delta\Delta G$ bias, and single-strand DNA lesions explain **WES**, **Duplex UMIs**, and **Bayesian genotyping**.

[[0,1]]{ .orange }
### Inheritance &amp; Pathology
AD/AR pedigrees, **incomplete penetrance**, haploinsufficiency, dominant-negative poisoning, and **NMD** explain why **`ClinVar`** requires exact alleles and why **missense $\ne$ pathogenic**.

[[0,2]]{ .green }
### *BRCA1* &amp; Cancer Genomics
Homologous recombination (`RING`/`BRCT`), **Knudson's two-hit** LOH, and tumor/ctDNA subclonal VAF anchor **`NA12878`** Practice 3 and clinical oncology panels.
:::

---
# Pillar 1: Human Genetic Variations (`SNPs`, Indels &amp; `CNVs`)

:::matrix { cols="46/54" gap="24px" }
[[0,0]]
![Classes of human short indels in homopolymer and tandem repeat contexts](lecture_03_genetic_polymorphism_disease/images/tb_strachan_fig11_11_indels.png){ width=95 center }
![Balanced structural variants versus unbalanced deletions and multi-allelic CNVs](lecture_03_genetic_polymorphism_disease/images/tb_strachan_fig11_9_sv_cnv.png){ width=95 center }
<p class="credit">Human short indel classes (Strachan &amp; Read, Human Molecular Genetics, 5th Ed., Fig. 11.11) and structural/copy-number variation (Fig. 11.9).</p>

[[0,1]]
Any two unrelated human genomes differ at `~4–5 million` sites (`~0.1%` of `3.1 Gb`) — spanning single-base substitutions to multi-megabase copy-number shifts.

### From Single Bases to Whole-Exon Copy Changes (`1000G`)
- **`SNVs` / `SNPs` (`~87%`, `~3.5–4.3M`/person):** Single-base changes; called a **`SNP`** when common (`MAF ≥ 1%`), or rare **`SNV`** when `< 1%`.
- **Short indels (`~13%`, `1–50 bp`) &amp; `MNPs`:** Enriched in homopolymers &amp; tandem repeats — directly causing the **indel left-alignment ambiguity** (`rs8176144` `TA>T` vs. `TAAAAAAAT>TAAAAAAT`) resolved by `bcftools norm` in Part 4!
- **Structural / Copy-Number Variants (`SVs`/`CNVs`, `>50 bp`, `~0.05%` of count yet `~18 Mb`!):** Balanced inversions/translocations vs. unbalanced deletions &amp; multi-exon `BRCA1` CNVs missed by short-read callers ($\implies$ `MLPA` in Part 2!).
- **The `1.5% / 85%` Clinical Leverage:** Protein-coding exons span just **`~1.5%` (`~40 Mb`)** of our `3.1 Gb` genome, yet harbor **`~85%` of known high-penetrance Mendelian disease mutations** — motivating **Whole-Exome Sequencing (`WES`)**!
:::

---
# Diploid Genomes, Phasing &amp; Genomic Confounders

Humans are **diploid** (`2n = 46`, one maternal + one paternal autosome), creating two critical realities for every variant caller: **haplotype phase** and **homologous genomic traps**:

:::matrix { cols="42/58" gap="26px" }
[[0,0]]
![Tandem gene duplication by unequal crossover generating paralogs and pseudogenes](lecture_03_genetic_polymorphism_disease/images/tb_strachan_fig9_6_duplication.png){ width=88 center }
<p class="credit">Unequal crossover creating duplicated gene copies that can degenerate into homologous pseudogenes (Strachan &amp; Read, 5th Ed., Fig. 9.6).</p>

### Diploid Genotypes &amp; `cis` vs. `trans` Phase
- At any autosomal biallelic site, a diploid person carries **`0/0`** (`Hom-Ref`), **`0/1`** (`Het`), or **`1/1`** (`Hom-Alt`).
- **Unphased (`/`) vs. Phased (`|`):** Two recessive LoF hits in one gene mean **healthy carrier in `cis` (`1|0` + `1|0`)**, yet **affected compound heterozygote in `trans` (`1|0` + `0|1`)**!

[[0,1]]
### Two Physical Confounders Lurking in Clinical Exomes
1. **High-GC `CpG` Islands (`70–85%` GC over Exon 1):**
   - Promoters and first exons of housekeeping &amp; tumor-suppressor genes stay unmethylated and GC-rich — forming stable secondary **hairpins &amp; G-quadruplexes** that resist hybridization capture and PCR!
   - *Bridge to Part 2:* Drives **`Fold-80` GC dropout** valleys where WES read depth plummets below `15×`!
2. **Homologous Pseudogenes (`BRCA1P1`, `PMS2CL`):**
   - Duplicated non-processed pseudogenes (introns intact) and retrotransposed processed pseudogenes share **`>95–99%` identity** with clinical exons.
   - *Bridge to Parts 2–4:* Exome baits co-capture pseudogene DNA, causing **`MAPQ = 0` multi-mapping reads** and false somatic-like calls — requiring `freebayes` local haplotype assembly &amp; `MAPQ` filtering!
:::

---
# Pillar 2: Allele Frequency Spectrum &amp; Mutation–Selection Balance

:::matrix { cols="48/52" gap="26px" }
[[0,0]]
Why does `gnomAD` population frequency immediately separate **benign polymorphisms** from **Mendelian disease mutations**? Because natural selection enforces **mutation–selection balance**:
![Mutation-selection balance comparing allele frequency in gnomAD versus disease odds ratio](lecture_03_genetic_polymorphism_disease/images/part1_allele_freq_spectrum.png){ width=96 center }

[[0,1]]
### Why High-Penetrance Disease Alleles Must Be Ultra-Rare
- **Equilibrium balance:** New deleterious mutations enter at rate $\mu$ per generation while purifying selection removes carriers with selection coefficient $s$:
  $$f_{\text{dom}} \approx \frac{\mu}{s} \qquad \text{and} \qquad f_{\text{rec}} \approx \sqrt{\frac{\mu}{s}}$$
  For severe dominant risk ($\mu \sim 10^{-6}$, $s \sim 0.05$), equilibrium frequency stalls at **$f \sim 10^{-5}\text{–}10^{-4}$** (`< 0.01%`)!
- **Overwhelming `0/0` sparsity:** Across any human's `3.1 Gb`, **`> 99.9%`** of genomic bases are `0/0` homozygous reference!
- **ACMG Benign Rule (`BA1 / BS1`):** A variant present at **`f > 1–5%`** in `1000 Genomes` / `gnomAD` (like `NA12878`'s `BRCA1` missense SNPs `rs1799966`, `rs16942`, `rs799917` at `f ≈ 25–35%`!) is **far too common** to cause a rare Mendelian disorder!
- **Assay bridge (Part 2):** **SNP microarrays** cheaply genotype known common SNPs (`GWAS`), whereas detecting rare or *de novo* pathogenic mutations requires **WES / WGS**!
:::

---
# Hardy–Weinberg Equilibrium (`HWE`) &amp; Diploid Bayesian Priors

:::matrix { cols="48/52" gap="26px" }
[[0,0]]
When a locus has population alternate allele frequency $f$ under random mating, diploid genotype frequencies lock onto the **Hardy–Weinberg Equilibrium (`HWE`)** parabola:
![Hardy-Weinberg diploid genotype priors showing 198 to 1 heterozygote odds at f equals 0.01](lecture_03_genetic_polymorphism_disease/images/part1_hwe_parabola.png){ width=96 center }

[[0,1]]
### Exact Diploid Genotype Priors (`Homework Task 3`)
$$P(0/0) = (1 - f)^2, \qquad P(0/1) = 2f(1 - f), \qquad P(1/1) = f^2$$
- **The Rare-Allele `Het : Hom-Alt` Leverage:**
  $$\frac{P(0/1)}{P(1/1)} = \frac{2(1 - f)}{f} \xrightarrow{f = 0.01} \mathbf{198\times} \qquad \xrightarrow{f = 0.001} \mathbf{1{,}998\times}!$$
  At low depth (`DP = 5–10`), a flat prior hallucinates `1/1` calls when a heterozygote randomly drops its ref allele; **HWE priors prevent false homozygotes**!

### Three Classic Causes of HWE Deviation
1. **Consanguinity / Inbreeding ($F > 0$):** Excess homozygotes (`P(0/1) = 2f(1-f)(1-F)`), elevating autosomal recessive disease risk!
2. **Population Stratification (`Wahlund Effect`):** Pooling subpopulations with different $f_i$ creates an apparent heterozygote deficit.
3. **Genotyping / Capture Artifacts:** Reference capture bias or paralog mapping (`BRCA1P1`) causes extreme excess heterozygosity — flagged immediately by `VCF` HWE QC tests!
:::

---
# Pillar 3: Hybridization Biophysics &amp; Pre-PCR Single-Strand Damage

How does **Whole-Exome Capture** fish `40 Mb` of exons out of `3,100 Mb` of DNA — and why do `FFPE` biopsies require **Duplex UMIs**? Both are pure nucleic-acid thermodynamics and chemistry:

:::matrix { cols="46/54" gap="24px" }
[[0,0]]
:::matrix { cols="52/48" gap="10px" align-items: center; }
[[0,0]]
![Low-stringency versus high-stringency nucleic acid hybridization mismatch selectivity](lecture_03_genetic_polymorphism_disease/images/tb_strachan_fig6_13_hybridization.png){ width=98 center }
[[0,1]]
![Cytosine and 5-methylcytosine hydrolytic deamination to uracil and thymine](lecture_03_genetic_polymorphism_disease/images/tb_strachan_fig11_7_deamination.png){ width=96 center }
:::
<p class="credit">Left: Mismatch destabilization in hybridization (Strachan &amp; Read 5th Ed., Fig. 6.13). Right: Hydrolytic C→U / 5mC→T deamination (Fig. 11.7).</p>

[[0,1]]
### 1. Capture Thermodynamics &amp; Reference Bias (`Part 2`)
- **Free energy ($\Delta G^\circ = \Delta H^\circ - T\Delta S^\circ$):** `120-nt` biotinylated RNA baits form stable RNA–DNA heteroduplexes; **biotin–streptavidin ($K_d \approx 10^{-14}\text{ M}$)** anchors magnetic beads against stringent washes.
- **Reference Capture Bias ($\Delta\Delta G > 0$):** Baits match the **GRCh38 reference**. An alternate SNP or indel creates a mismatch bubble lowering capture efficiency by $e^{-\Delta\Delta G/RT} < 1$ — pulling `NA12878` heterozygous `rs3092994` down to **`AAF = 0.475`** (and even lower for indels)!
- **GC Hairpins &amp; G-Quadruplexes:** Intramolecular folding in GC-rich Exon 1 competes with bait annealing $\implies$ **GC dropout**!

### 2. Pre-PCR Single-Strand Damage $\implies$ Duplex UMIs
- Formalin fixation (**`FFPE`**) &amp; acoustic shearing cause **hydrolytic $\ce{C -> U}$ (`C>T`)** and **oxidative `8-oxoG` (`G>T`)** lesions on **ONE strand only**!
- Single-strand UMIs (`SSCS`) faithfully amplify that lesion into a fake consensus; **Duplex UMIs (`DCS`)** require both original complementary strands to agree, slashing errors to **`10⁻⁷`**!
:::

---
# Pillar 4: Mendelian Inheritance — `AD`, `AR` &amp; Trio Validation

Before interpreting a clinical variant in `ClinVar`, geneticists classify how phenotypes segregate across diploid families:

:::matrix { cols="44/56" gap="24px" }
[[0,0]]
![Ideal autosomal dominant pedigree showing vertical 50 percent transmission](lecture_03_genetic_polymorphism_disease/images/tb_strachan_fig5_3_ad_pedigree.png){ width=96 center }
![Autosomal recessive pedigree with obligate carriers and consanguineous mating](lecture_03_genetic_polymorphism_disease/images/tb_strachan_fig5_4_ar_pedigree.png){ width=52 center }
<p class="credit">Top: Autosomal dominant pedigree (Strachan &amp; Read, 5th Ed., Fig. 5.3). Bottom: Autosomal recessive pedigree with carriers and consanguinity (Fig. 5.4).</p>

[[0,1]]
### Four Classic Mendelian Modes
1. **Autosomal Dominant (`AD`):** Vertical transmission across generations; heterozygous `0/1` parent passes the allele with **`50%`** probability to sons and daughters alike (e.g., hereditary *BRCA1* cancer predisposition, Marfan, Huntington).
2. **Autosomal Recessive (`AR`):** Horizontal pattern among siblings born to unaffected `0/1` carriers (**`25%`** risk per child; enriched in consanguinity or via **`trans` compound heterozygosity** in non-consanguineous families — e.g., cystic fibrosis `CFTR`).
3. **X-Linked Recessive:** Hemizygous males (`XY`, `1` copy) express the trait while females (`XX`) are usually asymptomatic carriers — **no male-to-male transmission** (e.g., hemophilia A, Duchenne muscular dystrophy).
4. ***De Novo* Germline Mutations (`~40–80` new SNVs/genome):** Absent from both parents (`0/0` × `0/0` $\to$ `0/1` child) — major cause of severe sporadic neurodevelopmental syndromes!
- **Bridge to Part 2 (`GIAB`):** `NA12878`'s truth callset was validated via **parental trio (`NA12891` + `NA12892`) Mendelian inheritance consistency**!
:::

---
# Incomplete Penetrance, Expressivity &amp; Clinical Risk

:::matrix { cols="44/56" gap="24px" }
[[0,0]]
![Pedigree showing incomplete penetrance skipping an obligate carrier mother](lecture_03_genetic_polymorphism_disease/images/tb_thompson_fig7_10_penetrance.png){ width=89 center }
<p class="credit">Failure of penetrance in an obligate carrier mother (Thompson &amp; Thompson Genetics in Medicine, 8th Ed., Fig. 7-10).</p>
![Cumulative age-dependent breast and ovarian cancer risk in pathogenic BRCA1 carriers](lecture_03_genetic_polymorphism_disease/images/part1_brca1_penetrance_age.png){ width=94 center }

[[0,1]]
Carrying a pathogenic mutation does **not** act like a deterministic binary light switch — two crucial clinical realities govern genetic counseling and `ACMG` curation.

### 1. Penetrance vs. Variable Expressivity
- **Penetrance (`P(Disease | Genotype)`):** Probability that a carrier develops the clinical phenotype at all.
  - **Incomplete &amp; age-dependent penetrance:** Pathogenic ***BRCA1*** carriers have **`~65–72%` lifetime breast cancer** and **`~40–44%` ovarian cancer** risk by age 80 — meaning **`~28%` never develop breast cancer**, and pedigrees can appear to "skip" a generation!
- **Variable Expressivity:** Among affected carriers of the **exact same allele**, clinical severity varies widely due to modifier genes, epigenetic stochasticity, and environment (e.g., `NF1` mild skin spots vs. severe neurofibromas).

### 2. The 5-Tier `ACMG/AMP` Clinical Framework (`Part 2` &amp; `ClinVar`)
- Because real human genetics is probabilistic, `ClinVar` never outputs a crude binary "bad/good" flag — it integrates population rarity (`gnomAD`), functional assays, segregation, and computational evidence into five clinical tiers:
  **`Pathogenic` $\cdot$ `Likely Pathogenic` $\cdot$ `VUS` $\cdot$ `Likely Benign` $\cdot$ `Benign`**!
:::

---
# `LoF`, Haploinsufficiency, Dominant-Negative &amp; `GoF`


:::matrix { cols="40/60" gap="24px" }
[[0,0]]
![Four dosage-phenotype curves comparing recessive buffering versus dominant haploinsufficiency](lecture_03_genetic_polymorphism_disease/images/tb_strachan_fig16_17_dosage.png){ width=80}
![Dominant-negative poisoning of type I collagen triple helices versus mild null haploinsufficiency](lecture_03_genetic_polymorphism_disease/images/tb_strachan_fig16_8_dom_neg.png){ width=80}
<p class="credit">Top: Residual gene function vs. phenotype (Strachan &amp; Read 5th Ed., Fig. 16.17). Bottom: Dominant-negative collagen poisoning vs. null allele (Fig. 16.8).</p>

[[0,1]]
**Molecular pathologies.** How does a single heterozygous `0/1` DNA change cause dominant disease when the cell still possesses a healthy wild-type copy? Three distinct biochemical mechanisms explain dominance.

### 1. Loss-of-Function (`LoF`) — Recessive vs. Haploinsufficient
- **Recessive buffering (`Fig. 16.17A`):** Most metabolic enzymes operate with huge safety margins — `50%` activity in a `0/1` carrier is completely healthy; disease requires knocking out **both alleles (`0%`)**.
- **Haploinsufficiency (`Fig. 16.17B`):** Dosage-sensitive transcription factors &amp; structural scaffolds fail at `50%` protein level $\implies$ **dominant** phenotype from a single null allele!

### 2. Dominant-Negative Poisoning (`Fig. 16.8`)
- When a protein assembles into a **multimer** (e.g., collagen triple helix `COL1A1`, `TP53` tetramer), a missense mutant chain **co-assembles with normal chains and destroys `75–94%` of complexes**!
- Paradox: a subtle missense change (`severe OI`, `3/4` ruined!) is **far worse** than a complete null deletion (`mild OI`, `1/2` normal)!

### 3. Gain-of-Function (`GoF`) Activation
- Specific hotspot missense changes lock an enzyme or receptor **constitutively ON** (`KRAS G12D`, `BRAF V600E`, `FGFR3`) or create a toxic new activity (`IDH1 R132H`) — inherently **dominant**!
:::

---
# Pillar 5: Variant Consequences &amp; Nonsense-Mediated Decay (`NMD`)

Before trusting any variant annotation, you must understand how cells physically process **synonymous, intronic, missense, nonsense, and frameshift** changes:

:::matrix { cols="46/54" gap="26px" }
[[0,0]]
![Mechanism of Nonsense-Mediated mRNA Decay using the pioneer ribosome and exon junction complexes](lecture_03_genetic_polymorphism_disease/images/tb_strachan_fig16_7_nmd.png){ width=96 center }
<p class="credit">Nonsense-Mediated mRNA Decay (NMD): pioneer ribosome displaces red Exon Junction Complexes (EJCs); stalling >50 nt upstream of the last splice junction triggers mRNA destruction (Strachan &amp; Read, 5th Ed., Fig. 16.7).</p>

### The Exact-Allele Trap (`chr17:43,071,077`)
- At **one single coordinate** in `NA12878`:
  - **`T > C` (`rs1799966`):** Benign ★★★ missense (`S1613G`)!
  - **`T > TC`:** **Pathogenic ★★★ frameshift $\to$ NMD!**
  - Matching by position alone falsely diagnoses healthy `NA12878` with hereditary cancer!

[[0,1]]
### The Molecular Consequence Hierarchy
1. **Synonymous / Intronic / UTR:** Usually benign (`rs1060915`, `rs16940` in `NA12878`) — **critical exception:** disrupting canonical **`±1–2 bp` `GT–AG` splice junctions** or exonic splice enhancers causes exon skipping and severe LoF!
2. **Missense (1 amino acid swapped):** Highly **context-dependent** — harmless on flexible loops, catastrophic inside buried hydrophobic cores, metal ligands, or active sites!
3. **Nonsense (`UAA/UAG/UGA`) &amp; Frameshift Indels:**
   - Cells rarely translate truncated garbage proteins — on the ribosome's **pioneer round**, splicing leaves **Exon Junction Complexes (`EJCs`)** upstream of every exon–exon boundary (`Fig. 16.7A`).
   - If the ribosome hits a premature `STOP` **`> 50 nt` upstream of the last exon junction**, remaining downstream EJCs recruit `UPF1` and **shred the mRNA via `NMD`** $\implies$ clean complete **null LoF**!
   - Premature stops in the **final exon** escape `NMD` and produce truncated proteins (sometimes dominant-negative!).
:::

---
# Why Missense $\ne$ Pathogenic: `NA12878` &amp; the *BRCA1* Domain

In Practice 3, healthy **`NA12878`** carries **four heterozygous missense variants** inside *BRCA1* — yet **all four are ENIGMA Benign ★★★**! Mapping them onto *BRCA1*'s 3D architecture immediately reveals why:



:::matrix { cols="65/35" gap=10px}
[[0,0]]{ .dense .smaller-table }
![BRCA1 1863 amino acid domain architecture comparing RING and BRCT pathogenic hotspots against NA12878 benign missense SNPs](lecture_03_genetic_polymorphism_disease/images/part1_brca1_domain_map.png){width=100}

### `NA12878` High-Depth Coding `BRCA1` Variants (`Part 4`)
| Position (`chr17`) | Allele | `dbSNP` | Protein / Consequence | `ClinVar` (`ENIGMA`) |
| :--- | :---: | :--- | :--- | :--- |
| `43,071,077` | `T>C` | `rs1799966` | `p.Ser1613Gly` (missense) | **Benign ★★★** |
| `43,071,077` | **`T>TC`** | *(not in NA12878!)* | Frameshift $\to$ **`NMD`** | **Pathogenic ★★★** |
| `43,091,983` | `T>C` | `rs16942` | `p.Lys1183Arg` (Exon 11) | **Benign ★★★** |
| `43,092,418` | `T>C` | `rs16941` | `p.Glu1038Gly` (Exon 11) | **Benign ★★★** |
| `43,092,919` | `G>A` | `rs799917` | `p.Pro871Leu` (Exon 11) | **Benign ★★★** |
| `43,082,453` / `93,220` | `A>G` | `rs1060915` / `rs16940` | Synonymous coding | **Benign ★★★** |

[[0,1]]
### Resolving `VUS` Beyond Naive Sequence Rules
- **Hotspot clustering:** Virtually all validated pathogenic *BRCA1* missense mutations cluster in two structured cores — the N-terminal $\ce{Zn^{2+}}$-binding **`RING`** (`C61G`, `BARD1` E3 ligase) and C-terminal tandem **`BRCT`** repeats (`M1775R`).
- **Exon 11 (`~3.4 kb`):** Largely disordered flexible linker tolerating common missense polymorphisms!
- **Saturation Genome Editing (`SGE`):** CRISPR-editing **every possible single-nucleotide variant** across `RING` &amp; `BRCT` directly measures cell survival — reclassifying thousands of `VUS` into actionable Benign/Pathogenic calls!
:::

---
# Pillar 6: *BRCA1*, Homologous Recombination &amp; `PARP` Lethality

Why does losing *BRCA1* (`17q21.31`) drive breast and ovarian cancer — and simultaneously hand oncologists a precision-medicine vulnerability? Because *BRCA1* is the master coordinator of **error-free Double-Strand Break (`DSB`) repair**:

:::matrix { cols="46/54" gap="24px" }
[[0,0]]
:::matrix { cols="52/48" gap="10px" align-items: center; }
[[0,0]]
![Roles of BRCA1, CtIP, PALB2, BRCA2, and RAD51 in homologous recombination DSB repair](lecture_03_genetic_polymorphism_disease/images/tb_strachan_fig19_17_brca1_hr.png){ width=81 center }
[[0,1]]
![Error-prone Non-Homologous End Joining causing base loss at DNA double-strand breaks](lecture_03_genetic_polymorphism_disease/images/tb_cooper_fig7_25_nhej.png){ width=96 center }
:::
<p class="credit">Left: BRCA1/BRCA2/RAD51 homologous recombination (Strachan &amp; Read 5th Ed., Fig. 19.17). Right: Error-prone NHEJ fallback (Cooper, The Cell, 8th Ed., Fig. 7.25).</p>

[[0,1]]
### 1. *BRCA1* Molecular Machinery (`chr17q21.31`, minus strand)
1. **DSB sensing &amp; end-resection:** `MRN` senses a collapsed fork or DSB and recruits **`BRCA1` + `CtIP`** (via `BRCT` domains) to resect `5'→3'` ends into `RPA`-coated single-stranded `3'` overhangs.
2. **`RAD51` loading &amp; D-loop repair:** `BRCA1` bridges via `PALB2` to **`BRCA2`**, which loads **`RAD51`** filaments to invade the undamaged **sister chromatid** (`S/G₂` phase) and restore the exact sequence with **zero errors**!
3. **When *BRCA1* is lost (`HRD`):** Cells fall back on error-prone **Non-Homologous End Joining (`NHEJ`)**, chewing ends and stitching wrong chromosomes together $\implies$ massive deletions, translocations, and chromosomal chaos!

### 2. Precision Oncology: **`PARP`-Inhibitor Synthetic Lethality**
- **`PARP1`** repairs everyday single-strand breaks (`SSBs`). Inhibiting `PARP` (`olaparib`) turns SSBs into replication-fork **DSBs**:
  - **Normal cells (`BRCA1 +/-`):** Repair those DSBs effortlessly via HR $\implies$ survive!
  - **Tumor cells (`BRCA1 -/-`):** Zero HR $\implies$ catastrophic chromosome shattering and selective **tumor death**!
:::

---
# Knudson's Two-Hit Hypothesis &amp; Loss of Heterozygosity (`LOH`)

A clinical paradox: hereditary *BRCA1* cancer runs through families as an **autosomal dominant** pedigree (`50%` inheritance), yet at the **cellular level** *BRCA1* behaves as a **recessive** tumor suppressor!

:::matrix { cols="46/54" gap="24px" }
[[0,0]]
![Knudson two-hit model comparing inherited n mu versus sporadic n mu squared tumorigenesis](lecture_03_genetic_polymorphism_disease/images/tb_strachan_fig19_8_knudson.png){ width=96 center }
![Loss of heterozygosity electropherogram comparing balanced blood DNA against tumor DNA](lecture_03_genetic_polymorphism_disease/images/tb_strachan_fig19_10_loh.png){ width=92 center }
<p class="credit">Top: Knudson two-hit probability nμ vs. nμ² (Strachan &amp; Read 5th Ed., Fig. 19.8). Bottom: Real tumor LOH vs. normal blood (Fig. 19.10).</p>

[[0,1]]
### Why Inherited Carriers Develop Cancer Decades Earlier
- **Sporadic cancer (`0/0` at birth):** One single somatic cell out of $n$ target cells must independently suffer **two** rare inactivation events on both alleles $\implies$ probability $\propto n\mu^2$ (rare, late-onset, unilateral).
- **Hereditary *BRCA1* (`0/1` at birth, `VAF ≈ 50%` in blood):** Every single breast/ovarian cell already carries **Hit 1**! Only **one** somatic Hit 2 is needed in any of $n \sim 10^8$ dividing cells $\implies$ probability $\propto n\mu$ (high lifetime risk, early-onset, bilateral)!

### Three Molecular Routes to the Somatic Second Hit
1. **Loss of Heterozygosity (`LOH`):** Mitotic recombination, chromosome deletion, or nondisjunction wipes out the remaining wild-type `17q` allele — shifting tumor allele ratio from `50:50` (`blood`) toward **`80–95%`** (never `100%` because biopsies contain normal diploid stromal cells — look at `Fig. 19.10`!).
2. **Somatic point mutation / frameshift** hitting the wild-type allele.
3. **Epigenetic silencing:** Somatic **`CpG`-island promoter hypermethylation** shutting off wild-type *BRCA1* transcription!
:::

---
# Germline vs. Somatic Oncology &amp; Liquid Biopsy `ctDNA`

In Practice 3 (`NA12878`), diploid germline variants sit cleanly at **`AAF ≈ 0.50`** (`0/1`) and **`1.00`** (`1/1`) — so why do cancer sequencing assays break standard HWE variant callers?

:::matrix { cols="46/54" gap="24px" }
[[0,0]]
![Intratumor heterogeneity, branching clonal evolution, and tumor invasion](lecture_03_genetic_polymorphism_disease/images/tb_strachan_fig19_26_clonal.png){width=87}
<p class="credit">Intratumor clonal heterogeneity &amp; branching somatic evolution (Strachan &amp; Read 5th Ed., Fig. 19.26A–C).</p>
![Expected VAF spectra comparing diploid germline, somatic tumor subclones, and plasma ctDNA](lecture_03_genetic_polymorphism_disease/images/part1_germline_vs_somatic_vaf.png){width=87}

[[0,1]]
### Why Diploid HWE Fails in Tumors &amp; Blood Plasma
- **Tumor purity ($\alpha < 1$) + clonal heterogeneity (`CCF < 1`):** A solid biopsy mixes normal stroma, immune cells, and branching tumor subclones! A heterozygous somatic driver present in fraction $\text{CCF}$ of tumor cells appears at:
  $$\mathrm{VAF}_{\text{somatic}} \approx \frac{\alpha \cdot \mathrm{CCF}}{2} \in \mathbf{5\text{–}25\\%}$$
  *(e.g., $\alpha = 40\%, \text{CCF} = 50\% \implies \mathrm{VAF} = \mathbf{10\\%}$ — rejected immediately by a diploid `freebayes` HWE caller!)*
- **Circulating Tumor DNA (`ctDNA` liquid biopsy):** Apoptotic tumor cells shed fragmented DNA into bloodstream plasma at **`0.1–1%` VAF** — **right at or below Illumina's `Q30` (`0.1%`) sequencing error floor!**
- **Direct bridge to Part 2 (`Clinical Depth Regimes`):**
  - **Germline (`NA12878`, Practice 3):** `30×` WGS / `100×` WES (`VAF = 50% / 100%`, HWE valid).
  - **Solid Tumor Somatic:** **`500×`** targeted panels + paired tumor–normal subtraction.
  - **Plasma `ctDNA`:** **`5,000–20,000×` Duplex UMIs** (`10⁻⁷` error floor)!
:::

---
# Interactive Lab — `HWE` Priors, Phasing &amp; *BRCA1* Interpreter

<div style="float: right; width: 65%; margin: 4px 0 12px 26px;">
  <iframe src="lecture_03_genetic_polymorphism_disease/demo/hwe_penetrance_brca1_lab.html" title="HWE Priors, Reference Capture Bias and BRCA1 Variant Interpreter Lab" style="width: 100%; height: 455px; border: 1px solid var(--border-color); border-radius: 10px; background: var(--secondary-bg); display: block;"></iframe>
</div>

### Guided Exploration
- **Tab 1 (`HWE Priors, Phasing & Capture Bias`):**
  - Set **$f = 0.01$ (`Homework Task 3`)**: confirm **`P(0/1) = 1.98%`** vs. **`P(1/1) = 0.01%`** — a **`198×` prior odds** advantage for heterozygotes!
  - Drag **Inbreeding / Wahlund $F$** up to `0.20`: watch heterozygotes drop while `1/1` homozygotes surge.
  - Drag **Capture Mismatch $\Delta\Delta G$** from `0.08` (SNP, `AAF ≈ 0.470`) to `0.60 kcal/mol` (indel): watch reference bias pull het `AAF` down to `~0.29`!
  - Toggle **`cis` vs. `trans` phasing** to see why two `0/1` variants mean healthy carrier vs. affected compound heterozygote.
<button class="demo-btn" style="float:right; top:0px"  onclick="window.open('lecture_03_genetic_polymorphism_disease/demo/hwe_penetrance_brca1_lab.html', '_blank')">Open Fullscreen ↗</button>
- **Tab 2 (`BRCA1 Variant Interpreter & Tumor VAF`):**
  - Compare **`43071077 T>C` (`NA12878` Benign ★★★)** vs. **`43071077 T>TC` (Pathogenic frameshift + NMD)** at the *exact same genomic position*!
  - Slide **Tumor Purity $\alpha$** and **Subclonal Fraction `CCF`** to see why somatic VAF drops to `5–20%` while germline + `LOH` rises to `70–95%`.

---
# Biology-to-Digital Traceability Map (`Part 1` $\to$ `Parts 2–4`)

Every experimental safeguard in **Part 2** and every statistical caller rule in **Parts 3–4** solves a concrete human genetic or biochemical mechanism from **Part 1**:

:::matrix { cols="1fr" margin-top: 6px; }
[[0,0]]{ .dense }
| Biological / Pathological Mechanism (`Part 1`) | Clinical Assay &amp; Data Impact (`Part 2`) | Algorithm &amp; Practice 3 Tool (`Parts 3–4`) |
| :--- | :--- | :--- |
| **`1.5%` coding exome holds `~85%` of Mendelian disease** | Solution-phase **WES** (`100×` on `~5 Gb` vs. `95 Gb` WGS) | `chr17` `BRCA1` `CRAM` exon slice (`NA12878`) |
| **Short tandem indels &amp; multi-exon `CNVs`** | Short-read indel ambiguity; `MLPA` for whole-exon dels | `bcftools norm -f -a -m -any` left-alignment (`rs8176144`) |
| **GC-rich `CpG` Exon 1 &amp; `BRCA1P1`/`PMS2CL` pseudogenes** | **`Fold-80`** GC dropout valleys &amp; `MAPQ = 0` co-capture | `DP ≥ 15` filter, `freebayes` haplotypes &amp; `MAPQ` check |
| **Mutation–selection balance ($f \ll 1\\%$) &amp; `HWE`** | `gnomAD` rarity (`BA1/BS1`); SNP arrays vs. WES/WGS | Homework Task 3 **HWE Bayesian genotyper** (`198×` het odds) |
| **Hybridization mismatch $\Delta\Delta G > 0$ &amp; biotin pull-down** | **Reference capture bias** (`rs3092994` het `AAF = 0.475`) | Practice 3 **AAF spectrum** diagnostic (`Task 2`) |
| **Single-strand `FFPE` $\ce{C -> U}$ &amp; `8-oxoG` damage** | Single-strand `SSCS` fails $\implies$ **Duplex UMIs (`DCS`)** | Error floor pushed from `10⁻³` down to **`10⁻⁷`** |
| **Mendelian pedigrees, *de novo* &amp; incomplete penetrance** | `NA12878` parental trio (`GIAB`) &amp; 5-tier **`ACMG`** | `ClinVar` review stars (`★★★` ENIGMA expert panel) |
| **Missense context (`Exon 11` vs. `RING`/`BRCT`) &amp; `NMD`** | Saturation Genome Editing (`SGE`) resolves `VUS` | Match exact **`(CHROM, POS, REF, ALT)`** (`43071077`) |
| ***BRCA1* HR repair (`RAD51`), `NHEJ` &amp; Knudson two-hit** | Tumor **LOH** &amp; **PARP-inhibitor** synthetic lethality | Distinguishes germline `0/1` carrier vs. somatic Hit 2 |
| **Tumor purity $\alpha$, subclones &amp; plasma `ctDNA` (`0.1–1%`)** | **`500×`** somatic panels &amp; **`20,000×` Duplex UMIs** | Diploid HWE breaks $\implies$ somatic/low-VAF callers |
:::

---
# Summary &amp; Bridge to Part 2 (Instrumental Methods)

:::matrix { .summary cols="1fr 1fr 1fr" gap="20px" }
[[0,0]]{ .blue }
### Variation &amp; Priors
#### Diploid Population Physics
- `~4–5M` variants/genome; `1.5%` exome houses `~85%` of Mendelian mutations
- `cis` vs. `trans` phase separates carriers from compound hets; `CpG` islands &amp; pseudogenes confound capture
- Purifying selection keeps pathogenic alleles ultra-rare ($f \ll 1\%$); **HWE** gives **`198×` Het:HomAlt** prior odds at $f = 0.01$

[[0,1]]{ .orange }
### Biophysics &amp; Pathology
#### Why Context Matters
- Hybridization $\Delta\Delta G$ causes reference bias; single-strand `FFPE` lesions demand **Duplex UMIs**
- Incomplete penetrance (*BRCA1* `~72%` breast / `~44%` ovarian) &amp; `LoF`/haploinsufficiency/dominant-negative/`GoF` shape risk
- **NMD** shreds premature `STOP`s; `NA12878` proves **missense $\ne$ pathogenic** (`T>C` Benign vs. `T>TC` Pathogenic!)

[[0,2]]{ .green }
### *BRCA1* &amp; Oncology
#### Germline to `ctDNA`
- *BRCA1* (`RING`/`BRCT`) drives error-free **HR** DSB repair; HR loss forces error-prone **NHEJ** &amp; `PARP` sensitivity
- **Knudson two-hit**: dominant family risk (`0/1`), recessive cellular LOH (`nμ` vs. `nμ²`)
- Tumor purity ($\alpha$), subclones (`5–25%` VAF), &amp; `ctDNA` (`0.1–1%`) break diploid HWE $\implies$ ultra-deep UMI panels
:::

> **Next up (Part 2 — Instrumental Methods):** Now that we understand the `1.5% / 85%` exome leverage, hybridization mismatch $\Delta\Delta G$, `CpG` hairpins, pseudogene co-capture, single-strand `FFPE` damage, and somatic `ctDNA` dilution, **Part 2** shows how clinical laboratories engineer **Solution-Phase Hybridization Capture**, **`Cot-1` repeat blocking**, **`Fold-80` uniformity**, **`Duplex UMIs`**, and **`GIAB` / `ClinVar` validation** to produce the `NA12878` `BRCA1` `BAM` analyzed in Parts 3 and 4!

---
# Reference Textbooks &amp; Source Material

Conceptual explanations and textbook illustrations in Part 1 are drawn from the following standard university references:

:::matrix { cols="1fr" margin-top: 6px; }
[[0,0]]{ .dense }
| Reference Textbook | Edition / Publisher | Core Chapters Used | Topics &amp; Visuals Supplied to Part 1 |
| :--- | :--- | :--- | :--- |
| **Strachan T., Read A.** *Human Molecular Genetics* | 5th Ed. (CRC Press / Garland Science, 2019) | Ch. 5 (`Figs. 5.3, 5.4`), Ch. 6 (`Fig. 6.13`), Ch. 9 (`Fig. 9.6`), Ch. 11 (`Figs. 11.7, 11.9, 11.11`), Ch. 12, Ch. 16 (`Figs. 16.7, 16.8, 16.17`), Ch. 19 (`Figs. 19.8, 19.10, 19.17, 19.26`) | AD/AR pedigrees, hybridization stringency, duplicated pseudogenes, indels &amp; CNVs, CpG deamination, HWE, dosage/haploinsufficiency, dominant-negative poisoning, NMD, *BRCA1* HR repair, Knudson two-hit, LOH &amp; clonal heterogeneity |
| **Nussbaum R. L., McInnes R. R., Willard H. F., Hamosh A.** *Thompson &amp; Thompson Genetics in Medicine* | 8th Ed. (Elsevier, 2016) | Ch. 4, Ch. 7 (`Fig. 7-10`), Ch. 9, Ch. 11, Ch. 15, Ch. 18 | Incomplete &amp; age-dependent penetrance, variable expressivity, carrier frequencies, *BRCA1* hereditary breast–ovarian cancer, ACMG clinical exome interpretation |
| **Kumar V., Abbas A. K., Aster J. C.** *Robbins &amp; Cotran Pathologic Basis of Disease* | 10th Ed. (Elsevier, 2021) | Ch. 5, Ch. 7, Ch. 23 | Molecular pathology of Mendelian traits, Knudson two-hit tumor suppression, *BRCA1/2* homologous recombination deficiency &amp; `PARP` synthetic lethality, tumor heterogeneity |
| **Cooper G. M.** *The Cell: A Molecular Approach* | 8th Ed. (Sinauer Associates / Oxford, 2019) | Ch. 7 (`Fig. 7.25`), Ch. 20 | Error-prone **NHEJ** vs. error-free **HR** DSB repair (`BRCA1/2` / `RAD51`), tumor suppressor checkpoints, somatic cancer evolution |
| **Nelson D. L., Cox M. M., Hoskins A. A.** *Lehninger Principles of Biochemistry* | 8th Ed. (W. H. Freeman, 2021) | Ch. 8 (`8.2–8.3`), Ch. 25 (`25.2–25.3`) | Duplex hybridization thermodynamics ($T_m$, mismatch $\Delta\Delta G$, G-quadruplexes), high-affinity biotin–streptavidin binding, single-strand hydrolytic &amp; oxidative DNA damage |
| **Futuyma D. J., Kirkpatrick M.** *Evolution* | 4th Ed. (Sinauer Associates, 2017) | Ch. 5, Ch. 7 | Hardy–Weinberg Equilibrium derivation, mutation–selection balance ($f \approx \mu/s$, $\sqrt{\mu/s}$) keeping high-penetrance disease alleles rare, inbreeding &amp; Wahlund stratification |
:::

<!-- Read-only source library manifest (/data/BooksSorting/ — NEVER modify source files; copy/extract figures into lecture_03_genetic_polymorphism_disease/images/):
1. Біологія/Генетика/Strachan T., Read A., Human Molecular Genetics.pdf
2. Біологія/Генетика/Nussbaum R., McInnes R., Willard H., Hamosh A., Thompson & Thompson Genetics in Medicine.pdf
3. Медицина/Kumar V., Abbas A., Aster J., Robbins and Cotran Pathologic basis of disease.pdf
4. Біологія/Молекулярна біологія/Cooper G., The Cell. A Molecular Approach.pdf
5. Хімія/Біохімія/Nelson D., Cox M., Lehninger principles of biochemistry, Ed.8.pdf
6. Біологія/Еволюція/Futuyma D., Kirkpatrick M., Evolution.pdf
-->
