:::titlepage
[[top]]
Part 2

[[title]]
Instrumental Methods

[[subcaption]]
Targeted Exome Capture · Amplicon &amp; Microarrays · Capture Biases · Depth Accumulation · UMIs · GIAB &amp; ClinVar
:::

---

# Curriculum & Clinical Data-Supply Roadmap

In Practice 3, you stream a **`2.0 MB` Whole-Exome Sequencing (WES)** slice of **`NA12878`** across **`BRCA1`** (`chr17:43.04–43.17 Mb`), observe sharp exon spikes (`1,111×`), intronic valleys (`4×`), `11%` PCR duplicates, and `0.475` het AAF, and annotate against `ClinVar`. Where do every one of those physical signals come from?

:::static-diagram { width=96% center }
{
  "nodes": [
    { "id": "dna",  "label": "Patient DNA\nBlood / Saliva / FFPE",     "x": 20,  "y": 65,  "width": 170, "height": 62 },
    { "id": "lib",  "label": "Shear & Adapters\n(+ Optional UMIs)",     "x": 230, "y": 65,  "width": 175, "height": 62, "style": "fill: #9C27B0; color: #fff;" },
    { "id": "cap",  "label": "Exome Hyb Capture\nCot-1 + Biotin Baits", "x": 445, "y": 65,  "width": 185, "height": 62, "style": "fill: #2196F3; color: #fff;" },
    { "id": "pcr",  "label": "Bead Pull-Down\n+ Post-Capture PCR",      "x": 670, "y": 65,  "width": 180, "height": 62, "style": "fill: #FF9800; color: #fff;" },
    { "id": "seq",  "label": "Deep Illumina SBS\n100× WES / 500× Panel","x": 890, "y": 65,  "width": 185, "height": 62, "style": "fill: #4CAF50; color: #fff;" },
    { "id": "bam",  "label": "Aligned BAM/CRAM\nMAPQ · FLAG 0x400",     "x": 670, "y": 205, "width": 180, "height": 62, "style": "fill: #2196F3; color: #fff;" },
    { "id": "clin", "label": "Part 3 & ClinVar\nBayes HWE · Norm · QC", "x": 445, "y": 205, "width": 185, "height": 62, "style": "fill: #4CAF50; color: #fff;" }
  ],
  "links": [
    { "from": "dna", "to": "lib" },
    { "from": "lib", "to": "cap" },
    { "from": "cap", "to": "pcr" },
    { "from": "pcr", "to": "seq" },
    { "from": "seq", "to": "bam" },
    { "from": "bam", "to": "clin" }
  ]
}
:::

:::matrix { .cards cols="1fr 1fr" gap="28px" margin-top: 10px; }
[[0,0]]{ .blue }
### Pillar 1 — Targeted Enrichment Physics
- Why clinical genetics enriches the **`~1.5%` coding exome** (`40 Mb`) via **biotinylated hybridization baits** vs. multiplex amplicon PCR or SNP microarrays.
- Physical origin of exon spikes, GC dropouts (`Fold-80`), **reference capture bias**, pseudogene `MAPQ=0` reads, and `FLAG 0x400` duplicates.

[[0,1]]{ .green }
### Pillar 2 — Depth Accumulation, UMIs & Ground Truth
- Why overdispersed WES demands `100×` mean depth while WGS needs `30×`.
- **Unique Molecular Identifiers (UMIs) & Duplex Sequencing** breaking the `Q30` error floor for somatic/ctDNA assays, plus **NIST GIAB (`NA12878`)** & **`ClinVar`** provenance.
:::

---

# Why Target the Exome? Economics of Variant Discovery

Sequencing an entire diploid human genome (`3.1 Gb`) deeply enough to call every heterozygote with near-zero dropout costs $10\times$ more compute and storage than focusing exclusively on protein-coding exons.

:::matrix { .cards cols="1fr 1fr" gap="28px" margin-top: 12px; }
[[0,0]]{ .blue }
### The `1.5%` / `85%` Clinical Leverage Rule
- Protein-coding exons + canonical splice junctions span only **`~35–45 Mb`** (**`~1.5%`**) of the `3.1 Gb` human genome.
- Yet **`~85%` of known Mendelian pathogenic disease variants** (such as `BRCA1`, `CFTR`, `TP53` in ClinVar) alter coding amino acids or splice sites!
- **Enrichment Payoff:** Concentrating sequencing reads onto `40 Mb` delivers **`100×` clinical exome depth** from just **`~6–8 Gb`** of raw data — versus **`~95 Gb`** needed for `30×` Whole-Genome Sequencing (WGS)!

[[0,1]]{ .orange }
### Trade-Off: What Targeted Exomes Miss
- **Deep intronic & regulatory variants:** Promoters, distant enhancers, and deep splice-branch mutations lie outside exon baits (no reads $\implies$ invisible!).
- **Uneven depth & copy-number noise:** Hybridization kinetics vary by GC content and probe density, making structural variant (SV) and CNV calling harder than in PCR-free WGS.
- **Updating targets:** Newly annotated exons require redesigning physical capture bait pools!
:::

---
# Assay Landscape: SNP Arrays vs. Panels vs. WES vs. WGS

Before diving into exome capture chemistry, notice how clinical genomics spans four complementary hardware platforms — trading off **breadth**, **depth**, and **novel-variant discovery**:

:::matrix { cols="0.62fr 1.38fr" gap="26px" }
[[0,0]]
<div style="text-align:center;">
  <img src="lecture_03_genetic_polymorphism_disease/images/wiki_dna_microarray.jpg" alt="Illumina BeadChip SNP genotyping microarray held in hand" style="max-height:420px; width:auto; border-radius:10px; border:1px solid var(--border-color);">
</div>
<p style="font-size:0.70em; color:var(--muted-color, #64748b); margin:4px 0 0 0;"><em>24-sample SNP genotyping BeadChip microarray — ErikAbner (CC BY 4.0, Wikimedia Commons).</em></p>

[[0,1]]
### SNP Genotyping Microarrays (GWAS Workhorse)
- Glass slide coated with millions of microscopic beads carrying allele-specific oligos; single-base fluorescent extension assays **`~0.6–2M` pre-selected known common SNPs** for **`< \$50` / sample**.
- **Critical limit:** Arrays can **only** test variants pre-printed on the chip — completely **blind to novel or ultra-rare pathogenic mutations** (`de novo` or private family `BRCA1` alleles)!

:::matrix {cols="1fr" }
[[0,0]]
| Assay Platform | Footprint | Typical Depth | Discovers Novel Rare Variants? | Typical Clinical Role |
| :--- | :---: | :---: | :---: | :--- |
| **SNP Microarray** | `~1M` fixed sites | Optical intensity | **No** (known SNPs only) | Biobank GWAS, ancestry, PRS |
| **Targeted Gene Panel** | `0.1 – 5 Mb` | `500 – 2,000×` | Yes (inside panel genes) | Hereditary cancer (`BRCA1/2`), tumor hotspots |
| **Whole-Exome (WES)** | `~40 Mb` (`1.5%`) | `100 – 150×` | Yes (all coding exons) | Rare Mendelian diagnosis (**Practice 3**) |
| **Whole-Genome (WGS)** | `3.1 Gb` (`100%`) | `30 – 40×` | Yes (coding + non-coding + SVs) | Comprehensive clinical & population cohorts |
:::
:::

---

# Solution-Phase Hybridization Capture Chemistry

How do wet labs physically fish `~1.5%` of the human genome (all ~180,000 exons) out of a tube containing sheared whole-genome DNA?

:::static-diagram { width=96% center }
{
  "nodes": [
    { "id": "c1", "label": "1. Adapter Library\nSheared 200 bp dsDNA\nwith P5/P7 adapters",     "x": 15,  "y": 40, "width": 175, "height": 74 },
    { "id": "c2", "label": "2. Cot-1 & Blockers\nMask Alu/LINE repeats &\nadapter cross-linking","x": 220, "y": 40, "width": 185, "height": 74, "style": "fill: #9C27B0; color: #fff;" },
    { "id": "c3", "label": "3. Hybridize Baits\nBiotinylated 80–120 nt\nprobes @ 65°C (4–16h)","x": 435, "y": 40, "width": 185, "height": 74, "style": "fill: #2196F3; color: #fff;" },
    { "id": "c4", "label": "4. Magnetic Pull-Down\nStreptavidin beads grab\nbaits; wash 98.5% away","x": 650, "y": 40, "width": 190, "height": 74, "style": "fill: #FF9800; color: #fff;" },
    { "id": "c5", "label": "5. Elute & PCR\n8–12 cycles amplify\nenriched exome pool",          "x": 870, "y": 40, "width": 175, "height": 74, "style": "fill: #4CAF50; color: #fff;" }
  ],
  "links": [
    { "from": "c1", "to": "c2" },
    { "from": "c2", "to": "c3" },
    { "from": "c3", "to": "c4" },
    { "from": "c4", "to": "c5" }
  ]
}
:::

:::matrix { cols="1fr 1fr" gap="30px" margin-top: 12px; }
[[0,0]]
### Why **Cot-1 DNA** & **Adapter Blockers** Are Essential
- **Daisy-chaining hazard:** Every library fragment carries identical `P5`/`P7` adapters at both ends, and many fragments contain repetitive `Alu`/`LINE` sequences.
- Without excess **adapter blockers** and unlabeled human **Cot-1 repetitive DNA**, off-target intronic fragments anneal to captured exons like a chain — dragging huge amounts of junk onto the beads!

[[0,1]]
### Biotin–Streptavidin Magnetic Affinity
- Commercial exome kits (**Twist**, **IDT xGen**, **Agilent SureSelect**) synthesize hundreds of thousands of **biotin-tagged `80–120 nt` DNA or RNA baits** complementary to `GRCh38` exons.
- Streptavidin binds biotin with near-covalent affinity ($K_d \approx 10^{-14}\text{ M}$), letting a magnet hold bound exons tightly during stringent high-temperature washes while `~98.5%` of intronic DNA is pipetted away!
:::

---

# Hybridization Capture in Clinical Automation

In diagnostic laboratories, 96-well liquid-handling robotics execute magnetic bead washes and stringent temperature incubations reproducibly across clinical cohorts:

:::matrix { cols="1.05fr 1fr" gap="28px" }
[[0,0]]
<div style="text-align:center;">
  <img src="lecture_03_genetic_polymorphism_disease/images/wiki_biomek_robot.jpg" alt="BioMek FX P200 96-channel automated liquid handling robot" style="max-height:360px; width:auto; border-radius:10px; border:1px solid var(--border-color);">
</div>
<p style="font-size:0.72em; color:var(--muted-color, #64748b); margin:4px 0 0 0;"><em>BioMek FX P200 96-channel liquid-handling pipette head automating high-throughput bead washes — NIH NIAID (Public Domain, Wikimedia Commons).</em></p>

[[0,1]]
### Key Capture Kit Design Parameters
- **Bait Tiling Density (`1×` vs. `2×–4×`):** Overlapping adjacent `120 nt` baits boosts uniformity (`Fold-80`) and prevents coverage dips at exon boundaries.
- **RNA vs. DNA Baits:** RNA–DNA heteroduplexes have higher thermal stability ($T_m$) than DNA–DNA duplexes, improving capture of tricky exons (though dsDNA baits like Twist offer ultra-uniform synthesis).
- **The Target `.bed` File:** Every capture vendor ships a **BED coordinate file** listing exact baited intervals (`chrom, start, end`) — passed directly to `freebayes -t targets.bed` and QC tools (`Picard CollectHsMetrics`)!
- **On-Target Rate:** High-performing WES achieves **`70–85%`** of aligned bases inside (or within `±150 bp` of) baited targets.
:::

---
# Hybridization Capture vs. Multiplex Amplicon PCR


:::matrix { cols="0.82fr 1.18fr" gap="5px" }
[[0,0]]
Hybridization capture is not the only way to enrich targeted genes — many fast clinical panels use **multiplex amplicon PCR** (`AmpliSeq`). Their physical differences have dramatic consequences for Part 3!

![](lecture_03_genetic_polymorphism_disease/images/wiki_pcr_cycler.jpg){width=90}
<p style="font-size:0.72em; color:var(--muted-color, #64748b); margin:4px 0 0 0;"><em>Eppendorf Mastercycler Pro S 96-well thermal cyclers — GFJ (CC BY-SA 4.0, Wikimedia Commons).</em></p>

[[0,1]]
:::matrix { .cards cols="1fr" gap="14px" }
[[0,0]]{ .green }
### Solution-Phase Hybridization Capture (in `NA12878` WES)
- **Random sheared breakpoints:** Every independent template molecule starts and ends at a **different genomic coordinate** $\implies$ standard aligners cleanly flag PCR duplicates (`FLAG 0x400`) by identical 5' pair coordinates!
- **Variant tolerance:** `80–120 nt` probes still hybridize across SNPs and small indels (with mild reference bias).
- **Trade-off:** Needs higher input DNA (`50–200 ng`) and longer workflow (`~1 day`).

[[1,0]]{ .orange }
### Multiplex Amplicon PCR (`AmpliSeq` / Hotspot Panels)
- **Ultra-low input & fast:** Amplifies hundreds of target regions directly from **`1–10 ng`** degraded FFPE tumor DNA in a few hours!
- **Two Major Algorithmic Traps:**
  1. **Fixed primer endpoints:** All independent molecules map to the **exact same start/end coordinates** — standard 5' duplicate marking **cannot** distinguish real copies from PCR duplicates (requires **UMIs**!).
  2. **Primer-site allele dropout:** A single SNP under a `20 nt` PCR primer's 3' end blocks polymerase extension, causing silent **`100%` loss of one chromosome** (`0/1` falsely called `0/0`!).
:::
:::

---

# Depth Anatomy: Exon Spikes, Near-Bait Shoulders & Valleys

Look back at Practice 3's `samtools depth` stats on `NA12878_BRCA1.bam`: **median depth `4×`**, **max depth `1,111×`**, and **only `12%` of bases $\ge 15\times$**. Why does an exome BAM look like a mountain range?

:::matrix { cols="1.05fr 1fr" gap="28px" }
[[0,0]]
![Exome Capture Depth Spikes on Exons and Valleys in Introns](lecture_03_genetic_polymorphism_disease/images/wes_exon_spikes_and_valleys.png){width=98 center}

[[0,1]]
### Three Spatial Zones in Every Exome BAM
1. **On-Target Exon Spikes (`100–1,111×`):** Baited exons (like `BRCA1`'s huge 3.4 kb Exon 11) capture massive stacks of reads — well inside Part 3's data-dominated Bayesian zone!
2. **Near-Bait Overhang Shoulders (`±150 bp`):** Because sheared `200–300 bp` inserts overhang the `120 nt` bait ends, coverage tapers smoothly into flanking introns — a lucky bonus that covers **canonical splice sites** (`±2 bp`)!
3. **Off-Target Intronic Valleys (`0–5×`):** The `~15–25%` of unwashed background fragments scatter thinly across introns (`median = 4×` across `BRCA1`'s 126 kb!).
- **Direct link to Practice 3:** `rs12516` (`DP = 2`) sits in a shallow 3'-UTR shoulder where the HWE prior flips the genotype — **exactly why Homework Task 1 requires `DP ≥ 15`**!
:::

---

# GC-Content Dropout & Target Uniformity (`Fold-80`)

Even *inside* baited exons, read depth is never perfectly flat. Two linked physical steps — **hybridization thermodynamics** and **post-capture PCR** — strongly favor balanced `40–60%` GC sequences.

:::matrix { cols="1.05fr 1fr" gap="28px" }
[[0,0]]
![GC-Content Coverage Dropout and Fold-80 Uniformity](lecture_03_genetic_polymorphism_disease/images/gc_bias_and_fold80.png){width=98 center}

[[0,1]]
### Why Extreme-GC Exons Go Dark
- **GC-rich exons (`> 70%` GC):** Form ultra-stable intramolecular hairpins and G-quadruplexes that resist denaturation at `95°C` and stall DNA polymerase during post-capture PCR.
  - **Clinical danger:** Many human **first exons** overlap **CpG islands (`70–85%` GC)** — producing silent `DP = 0` blind spots in otherwise high-depth exomes!
- **AT-rich exons (`< 25%` GC):** Low duplex melting temperature ($T_m$) causes captured fragments to melt off baits during stringent `65°C` washes.
- **Measuring Uniformity — `Fold-80 Base Penalty`:**
  - Extra sequencing multiplier required to lift `80%` of target bases up to the current mean depth (`1.0` = ideal flat; modern Twist/IDT WES achieves **`1.35–1.55`**; older kits `> 2.0`).
:::

---

# Reference Capture Bias & Pseudogene Co-Capture

Two subtle probe-hybridization artifacts directly explain the **two non-binomial biases** highlighted in Lecture 3 Part 3 (`AAF < 0.50` and `MAPQ = 0` multi-mappers):

:::matrix { cols="1.05fr 1fr" gap="28px" }
[[0,0]]
![Reference Capture Bias Pulling Heterozygote AAF Below 50 Percent](lecture_03_genetic_polymorphism_disease/images/reference_capture_bias_tm.png){width=98 center}

[[0,1]]
### 1. Thermodynamic Reference Capture Bias
- Exome baits are synthesized exclusively from the **reference genome (`GRCh38`)**.
- A maternal chromosome carrying an **ALT allele** forms a mismatch bubble against the reference bait, lowering duplex melting temperature ($\Delta T_m < 0$) and capture affinity:
  $$\frac{P_{\text{cap}}(\text{ALT})}{P_{\text{cap}}(\text{REF})} \approx e^{-\Delta\Delta G / RT} < 1$$
- **Result in Practice 3:** Heterozygote SNPs shift systematically from `0.50` down to **`0.46–0.48`** (e.g., `rs3092994`: `21 REF / 19 ALT = 0.475`); larger `6–12 bp` indels can drop below `0.30` and fail `freebayes -F 0.20`!

### 2. Processed Pseudogene Co-Capture (`MAPQ = 0`)
- Near-identical non-functional **pseudogenes** (e.g., `BRCA1P1` near `BRCA1`, `PMS2CL` near `PMS2`) hybridize onto the exact same baits — producing ambiguous **`MAPQ = 0`** reads that `freebayes -m 1` must exclude!
:::

---

# Post-Capture PCR & Library Complexity Saturation

Because magnetic capture washes away `~98.5%` of starting DNA, every exome kit runs **`8–12` post-capture PCR cycles** to generate enough nanomolar library for the sequencer.

:::matrix { cols="1.05fr 1fr" gap="28px" }
[[0,0]]
![Post-Capture PCR Saturation and Duplicate Fraction](lecture_03_genetic_polymorphism_disease/images/library_saturation_duplicates.png){width=98 center}

[[0,1]]
### Finite-Pool Saturation: $U(R) = M(1 - e^{-R/M})$
- Suppose only $M$ distinct original human DNA molecules survive fragmentation and capture at a given exon.
- Drawing $R$ random sequencing reads after PCR recovers only:
  $$U(R) = M\left(1 - e^{-R / M}\right) \quad \text{unique molecules}$$
- **Duplicate fraction:** $D(R) = 1 - \frac{U(R)}{R}$.
  - In Practice 3's `NA12878_BRCA1.bam`: **`11%` duplicates (`4,789 / 43,196` reads)** — a healthy, high-complexity library still in the near-linear zone!
  - In degraded **FFPE tumor biopsies** (tiny $M$): sequencing deeper burns money on `> 80%` **`FLAG 0x400`** duplicates while adding almost zero independent Bayesian evidence!
:::

---

# Interactive Lab — Exome Capture Bias & Library Saturation

<div style="float: right; width: 65%; margin: 4px 0 12px 26px;">
  <iframe src="lecture_03_genetic_polymorphism_disease/demo/exome_capture_physics_lab.html" title="Exome Capture Thermodynamics and Library Saturation Lab" style="width: 100%; height: 520px; border: 1px solid var(--border-color); border-radius: 10px; background: var(--secondary-bg); display: block;"></iframe>
</div>

### Guided Exploration
1. **Tab 1 — Hybridization Reference Capture Bias**:
   - At default **`90 nt` bait / `1 bp SNP`**, note how `ΔT_m ≈ −1.06 °C` shifts expected het AAF from `50%` down to **`~46.7%`** — matching Practice 3's `rs3092994` (`0.475`)!
   - Increase **Variant Size** from `1 bp` to `9 bp` (a 3-codon indel) and shrink **Bait Length** to `65 nt`: watch the blue shifted AAF distribution slide left across the red **`freebayes -F 0.20`** cutoff!
2. **Tab 2 — Post-Capture PCR & Library Saturation**:
   - Start on **High Input (`M = 300, R = 72`)** (`~11%` duplicates, mirroring `NA12878_BRCA1.bam`).
   - Switch to **Low-Input FFPE (`M = 45, R = 220`)**: watch `FLAG 0x400` duplicates surge past **`79%`** while marginal new information per extra read collapses below **`1%`**!

<button class="demo-btn" style="margin-top: 8px; font-size: 1.05rem; padding: 9px 16px;" onclick="showDemo('lecture_03_genetic_polymorphism_disease/demo/exome_capture_physics_lab.html')">⛶ Full-Screen Lab</button>
<div style="clear: both;"></div>

---

# Read-Depth Accumulation: Poisson WGS vs. Overdispersed WES

Why do clinical guidelines prescribe **`30×` mean depth** for PCR-free Whole-Genome Sequencing, yet demand **`100–120×` mean depth** for clinical Whole-Exome Sequencing?

:::matrix { cols="1.05fr 1fr" gap="28px" }
[[0,0]]
![Poisson WGS vs Overdispersed Negative-Binomial WES Depth](lecture_03_genetic_polymorphism_disease/images/overdispersed_exome_depth.png){width=98 center}

[[0,1]]
### Overdispersion Governs Clinical Sensitivity
- **PCR-Free WGS (Poisson):** Read starts land nearly uniformly across the genome ($\operatorname{Var}(DP) \approx \mu$). At **`30×`** mean, **`97.8%`** of bases already clear `DP ≥ 20×`!
- **Targeted WES (Negative Binomial):** Probe-to-probe hybridization affinity and GC bias inflate depth variance far above the mean ($\operatorname{Var}(DP) = \mu + \mu^2 / r \gg \mu$).
  - At **`30×` mean WES** (`Fold-80 = 1.75`): **`35.8%` of targeted exons fall below `20×`**, risking missed heterozygous mutations (`allelic dropout` in Part 3)!
  - Pushing mean WES depth to **`100×`** drags the heavy left tail rightward so **`≥ 95%` of clinical exons** reliably clear `20×`!
- **Planning formula:** Raw Gb needed = $\frac{\text{Target Mb} \times \text{Mean Depth}}{1000 \times \text{On-Target} \times (1 - \text{Dup})}$.
:::

---

# Clinical Depth Regimes: Germline vs. Somatic vs. Liquid Biopsy

Not every variant sits at a neat diploid `50%` or `100%` allele fraction — required sequencing depth scales inversely with the **lowest Variant Allele Frequency (VAF)** you must detect!

:::matrix { .cards cols="1fr 1fr 1fr" gap="22px" margin-top: 14px; }
[[0,0]]{ .blue }
### 1. Germline Constitutional
#### `30×` WGS · `100×` WES
- **Biology:** Every somatic cell carries the same inherited diploid genotype (`VAF ≈ 50%` het or `100%` hom-alt).
- **Practice 3 (`NA12878`):** Diploid HWE priors and `freebayes -F 0.20` cleanly isolate constitutional variants with `DP ≥ 15–20×`.

[[0,1]]{ .orange }
### 2. Solid Tumor Biopsy
#### `500 – 1,000×` Panel
- **Biology:** Tissue samples mix normal stroma with heterogeneous tumor subclones (**tumor purity `20–60%`** + aneuploidy!).
- **Consequence:** Actionable driver mutations often sit at **`VAF = 5–20%`** — violating diploid HWE (`50%`) and requiring paired tumor–normal sequencing!

[[0,2]]{ .purple }
### 3. ctDNA Liquid Biopsy
#### `5,000 – 20,000×` UMI Panel
- **Biology:** Fragmented circulating tumor DNA (**ctDNA**) in blood plasma represents only **`0.1% – 1%`** of cell-free DNA (`VAF ≈ 0.001`).
- **The Wall:** At `VAF = 0.1%`, true mutations are **indistinguishable from `Q30` (`0.1%`) Illumina sequencing errors** — demanding molecular consensus!
:::

---

# Breaking the Error Floor: UMIs & Duplex Sequencing

When true somatic mutations occur at `0.1%` VAF (`1 in 1,000` molecules) — the exact same rate as raw `Q30` Illumina base errors — sequencing deeper alone only accumulates more noise!

:::matrix { cols="1.05fr 1fr" gap="28px" }
[[0,0]]
![UMI and Duplex Consensus Breaking the Q30 Error Floor](lecture_03_genetic_polymorphism_disease/images/umi_duplex_error_floor.png){width=98 center}

[[0,1]]
### Two Levels of Molecular Error Suppression
1. **Single-Strand Consensus (`SSCS` — UMI Barcoding):**
   - Ligate a random `8–12 bp` **Unique Molecular Identifier (UMI)** barcode onto every DNA fragment **before PCR**.
   - Group all PCR copies sharing the same `(5' coordinate + UMI)` into one **UMI family** (`≥ 3` reads) and take a consensus vote $\implies$ eliminates sequencer & late-PCR errors down to **`~10⁻⁵` (`Q50`)**!
   - *Residual limit:* Cannot catch **pre-PCR single-strand DNA damage** (e.g., `8-oxoG` `G→T` or FFPE cytosine deamination `C→T`)!
2. **Duplex Consensus (`DCS` — Both Strands Paired):**
   - Asymmetric Y-adapter UMIs tag both the original **Watson** and **Crick** strands of one dsDNA molecule.
   - Requiring a mutation to appear independently in **both** strand families drops the error floor to **`~10⁻⁷` (`Q70`)** — unlocking `0.1%` VAF liquid biopsies!
:::

---

# Practice 3 Case Study: `NA12878` (GIAB) & `BRCA1` (`17q21.31`)

Every number in Practice 3 comes from one of the most famous benchmark files in genomics: the **1000 Genomes / Genome in a Bottle** exome of **`NA12878`** sliced across **`BRCA1`**.

:::matrix { cols="0.72fr 1.28fr" gap="28px" }
[[0,0]]
<div style="text-align:center;">
  <img src="lecture_03_genetic_polymorphism_disease/images/wiki_brca1_chr17.png" alt="Human Chromosome 17 cytogenetic ideogram highlighting BRCA1 at 17q21" style="max-height:430px; width:auto; border-radius:10px; border:1px solid var(--border-color); background:#ffffff; padding:8px;">
</div>
<p style="font-size:0.70em; color:var(--muted-color, #64748b); margin:4px 0 0 0;"><em>Human Chromosome 17 cytogenetic bands highlighting BRCA1 (17q21.31) — Armin Kübelbeck (CC BY-SA 3.0, Wikimedia Commons).</em></p>

[[0,1]]
### 1. Why `NA12878` (`HG001`) Is the Gold Standard
- Immortalized B-lymphoblastoid cell line from a healthy CEU woman (Coriell / 1000 Genomes Project).
- **NIST Genome in a Bottle (GIAB)** integrated **>10 orthogonal sequencing platforms** (Illumina WGS/WES, PacBio HiFi, ONT, 10x linked reads) plus **parental trio Mendelian checks** (`NA12891` + `NA12892`) to publish a high-confidence **truth VCF + callable `.bed` mask** used worldwide to benchmark variant callers!

### 2. Exact Anatomy of Practice 3's Slice
- **Locus:** `chr17:43,044,295–43,170,245` (`125,951 bp`, `BRCA1` minus strand, 23 coding exons + flanking UTRs).
- **Reads:** `43,196` paired-end `76 bp` Illumina exome reads (`98.99%` mapped, `11%` duplicates, **8 binned quality levels** `Q0, Q1, Q6, Q15, Q22, Q27, Q33, Q37`!).
- **Clinical baseline:** `NA12878` is healthy — all ClinVar-matched `BRCA1` variants (`rs3092994`, `rs8176144`, etc.) resolve cleanly as **`Benign`**!
:::

---

# Orthogonal Clinical Validation & `ClinVar` Provenance

Calling a variant in a VCF file with `QUAL > 500` proves it is **analytically present in DNA** — it does **not** prove it causes disease! How does a variant earn its `CLNSIG` label in **NCBI ClinVar**?

:::matrix { cols="1fr 1fr" gap="28px" }
[[0,0]]
### 1. Orthogonal Wet-Lab Confirmation
- Before reporting a life-altering `BRCA1` pathogenic call to a patient, clinical laboratories confirm tricky variants (low depth, indels, homologous exons, or somatic low-VAF calls) using an **independent physical technology**:
  - **Sanger capillary sequencing** (Lecture 1): classic orthogonal check for germline SNPs/indels (`VAF ≥ 15%`).
  - **Droplet Digital PCR (`ddPCR`)**: partitions DNA into `20,000` nanoliter droplets for ultra-sensitive confirmation of low-VAF somatic hits (`≥ 0.1%`).
  - **MLPA / qPCR:** detects whole-exon deletions/duplications missed by short-read capture!

[[0,1]]
### 2. ACMG/AMP Evidence & `ClinVar` Review Stars
Clinical geneticists combine five structured evidence pillars into a 5-tier scale (**Pathogenic · Likely Pathogenic · VUS · Likely Benign · Benign**):
1. **Population rarity (`gnomAD`):** Common variants (`f > 1%`) are too frequent to cause rare Mendelian disease (`Benign`!).
2. **Functional assays:** Saturation genome editing (`SGE` of `BRCA1` RING/BRCT domains!) measuring real loss of DNA repair.
3. **Family co-segregation** & **case-control enrichment**.
4. **Expert review status:** `★★★` (`ENIGMA` expert panel for `BRCA1/2`) carries far higher clinical authority than single-lab submissions (`★`) — while missing alleles return `CLNSIG = None` in Practice 3!
:::

---

# Interactive Lab — Depth Planner & UMI Error-Floor Lab

<div style="float: right; width: 65%; margin: 4px 0 12px 26px;">
  <iframe src="lecture_03_genetic_polymorphism_disease/demo/depth_accumulation_umi_lab.html" title="Clinical Depth Accumulation and UMI Duplex Error-Floor Lab" style="width: 100%; height: 520px; border: 1px solid var(--border-color); border-radius: 10px; background: var(--secondary-bg); display: block;"></iframe>
</div>

### Guided Exploration
1. **Tab 1 — WGS Poisson vs. WES Overdispersed Coverage**:
   - Click **`30× WGS`** (`97.8%` clear `20×`, needs `~95 Gb`), then switch to **`100× WES`** (`95.5%` clear `20×` from just **`~5.3 Gb`**!).
   - Drag **Mean Depth** down to `30×` at `Fold-80 = 1.75`: see why `30×` WES leaves **`36%` of exons under-covered**!
   - Worsen **Fold-80** from `1.40` to `2.30`: watch the red `< 20×` dropout tail swallow clinical targets unless you buy much more sequencing.
2. **Tab 2 — UMI & Duplex Somatic Detection**:
   - At `VAF = 0.20%` and `2,500×` molecular depth, compare **Raw SBS (`Q30`)** (signal buried in `2.5` false error reads, `SNR = 2×`!) vs. **Single-Strand UMI (`Q50`)** (`SNR = 200×`) vs. **Duplex UMI (`Q70`)** (`SNR = 20,000×`!).

<button class="demo-btn" style="margin-top: 8px; font-size: 1.05rem; padding: 9px 16px;" onclick="showDemo('lecture_03_genetic_polymorphism_disease/demo/depth_accumulation_umi_lab.html')">⛶ Full-Screen Lab</button>
<div style="clear: both;"></div>

---

# Targeted & Whole-Genome Variant Assays Summary Matrix

How the six major clinical polymorphism assays compare across enrichment physics, uniformity, duplicate tracking, and detection limits:

:::matrix { cols="1fr" }
[[0,0]]
| Assay Technology | Target Footprint | Typical Depth | Raw Data / Sample | Duplicate Tracking | Novel Rare Variants? | Error Floor / Min VAF |
| :--- | :---: | :---: | :---: | :--- | :---: | :---: |
| **SNP Microarray** | `~1M` known SNPs | Optical intensity | `< 10 MB` | N/A | **No** | Common germline SNPs |
| **Amplicon PCR Panel** | `0.05 – 2 Mb` | `500 – 2,000×` | `0.1 – 1 Gb` | Needs **UMIs** (fixed ends!) | Yes (risks primer dropout) | `~1–5%` VAF (somatic) |
| **Hybrid-Capture Panel** | `0.2 – 5 Mb` | `300 – 1,000×` | `0.5 – 4 Gb` | 5' shear coords (`FLAG 0x400`) | Yes (tolerant of SNPs) | `~1–5%` VAF |
| **Whole-Exome (WES)** | `~40 Mb` (`1.5%`) | `100 – 150×` | `6 – 10 Gb` | 5' shear coords (`11%` in P3) | Yes (coding exons + splice) | Germline (`50%/100%`) |
| **PCR-Free WGS** | `3.1 Gb` (`100%`) | `30 – 40×` | `95 – 120 Gb` | Minimal optical dups | Yes (uniform + non-coding/SV) | Germline (`50%/100%`) |
| **Duplex UMI ctDNA** | `0.1 – 2 Mb` | `5,000 – 20,000×` | `15 – 40 Gb` | Watson + Crick UMI pairs | Yes (ultra-rare subclones) | **`10⁻⁷` (`0.1%` VAF!)** |
:::

> **Design Rule:** Choose the assay matching both your **genomic target** (coding exons vs. whole genome) and your **lowest expected VAF** (germline `50%` vs. liquid-biopsy `0.1%`).

---
# Artifact-to-Algorithm Traceability Map (Part 2 $\to$ Part 3 & 4)

Every physical assay mechanism covered in Part 2 directly governs an algorithm in Part 3 and a filter/tool parameter in Part 4 & Practice 3:

:::matrix {cols="1fr"}
[[0,0]]
| Wet-Lab / Instrument Mechanism (Part 2) | Observable Signature in `NA12878_BRCA1.bam` | Algorithmic Fix (Part 3) | Practice 3 / Part 4 Tool |
| :--- | :--- | :--- | :--- |
| **Hybridization exon enrichment + spill-over** | `1,111×` exon spikes vs. `4×` intronic valleys (`rs12516 DP=2`) | Binomial dropout $2(1/2)^n$ & prior crossover $n^*$ | `samtools depth -a`, `DP ≥ 15` filter |
| **Post-capture PCR amplification** | `4,789` (`11%`) identical 5' read pairs (`FLAG 0x400`) | Preserve read independence in $\prod_i P(b_i \mid G)$ | `freebayes` default skip & `read.is_duplicate` |
| **Reference-designed exon baits ($\Delta T_m$)** | Het AAF shifted to `0.46–0.48` (`rs3092994 = 0.475`) | Allow normal het spread `[0.34, 0.66]` around `< 0.50` | Homework Task 2 AAF histogram & `-F 0.2` |
| **Processed pseudogene co-capture** | Multi-mapped reads (`BRCA1P1`) with $S_1 = S_2$ | Phred `MAPQ` filtering ($S_1 - S_2$ gap) | `freebayes -m 1` (skip `MAPQ = 0`) |
| **Binned Illumina base qualities** | 8 discrete levels (`Q0, Q1, Q6, ..., Q37`; `67% Q33`) | Continuous log-space likelihood + `Q = 0` clamping | `pysam` (`min_base_quality=0`) + LSE Bayes |
| **Homopolymer slippage / complex alleles** | Multi-column shifted indels (`TAAAAAAAT > TAAAAAAT`) | Haplotype calling + Tan et al. canonical left-alignment | `freebayes` haplotypes + `bcftools norm` |
| **GIAB truth & ACMG clinical evidence** | Verified healthy baseline + `ENIGMA` `ClinVar` stars | Exact `(CHROM, POS, REF, ALT)` Tabix `.tbi` lookup | `cyvcf2` × `clinvar.vcf.gz` (`CLNSIG`) |
:::

---
# Summary & Bridge to Part 3 (Underlying Algorithms)

:::matrix { .summary cols="1fr 1fr 1fr" gap="22px" }
[[0,0]]{ .blue }
### Hybridization Capture
#### Targeting the `1.5%` Exome
- Coding exons (`~40 Mb`) hold `~85%` of Mendelian disease variants
- **Cot-1 DNA + adapter blockers** + `80–120 nt` **biotin baits** + **streptavidin beads** wash away `98.5%` introns
- Beats amplicon PCR on duplicate tracking & SNP tolerance

[[0,1]]{ .orange }
### Depth, Bias & UMIs
#### Signal Accumulation Physics
- Exon spikes (`1,111×`) vs. intronic valleys (`4×`); GC dropout (`Fold-80`); **reference capture bias** (`AAF ≈ 0.47`)
- Overdispersed WES needs **`100×`** mean depth vs. **`30×`** Poisson WGS
- **UMIs (`SSCS`) & Duplex (`DCS`)** drop error floor from `10⁻³` to **`10⁻⁷`**

[[0,2]]{ .green }
### Clinical Ground Truth
#### `NA12878` & `ClinVar`
- **NIST GIAB (`NA12878`)**: multi-platform + parental-trio benchmark genome powering Practice 3's `BRCA1` (`17q21.31`) slice
- **Sanger / ddPCR** confirm clinical hits; **ACMG/AMP** evidence populates `ClinVar` `CLNSIG` tiers
:::

> **Next up (Part 3 — Underlying Algorithms):** Now that we understand *why* exome BAMs contain `1,111×` spikes, `4×` valleys, `11%` PCR duplicates, `MAPQ = 0` pseudogene hits, shifted het AAFs, and binned Phred qualities, we derive the exact **FM-index**, **BGZF/CRAM**, **log-space Bayesian HWE genotyper**, **haplotype calling**, and **canonical indel normalization** algorithms that turn aligned reads into clinical VCF calls.
