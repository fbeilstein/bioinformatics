:::titlepage
[[top]]
Part 2

[[title]]
Instrumental Methods

[[subcaption]]
Deep Mutational Scanning · Selection Assays · Thermodynamic Epistasis · Metagenomic Sequence Mining
:::

---

# Curriculum & Experimental Protein-AI Roadmap

Part 1 established how epistasis and purifying selection sculpt protein fitness landscapes across geological time. **Where do the experimental measurements that train and benchmark Protein Language Models (`ESM-2`, `ESMFold`) physically come from?** Two complementary experimental engines supply both the evolutionary training corpus and the quantitative mutational ground truth:

:::static-diagram { width=96% center }
{
  "nodes": [
    { "id": "lib",  "label": "Mutant DNA Library\nepPCR · NNK\n& Oligo Pools",           "x": 15,   "y": 35, "width": 155, "height": 70 },
    { "id": "bc",   "label": "PacBio HiFi Map\nBarcode ↔ Full ORF\nSubassembly",        "x": 200,  "y": 35, "width": 160, "height": 70, "style": "fill: #2563EB; color: #fff;" },
    { "id": "sel",  "label": "Pooled Selection\nGrowth · FACS-seq\nDisplay · SGE",      "x": 390,  "y": 35, "width": 165, "height": 70, "style": "fill: #7C3AED; color: #fff;" },
    { "id": "ngs",  "label": "Illumina Counting\nEnrichment F_v &\nSort-seq μ̂_v",      "x": 585,  "y": 35, "width": 160, "height": 70, "style": "fill: #0891B2; color: #fff;" },
    { "id": "epi",  "label": "Epistasis & Cliffs\nBoltzmann ΔG &\n3D Contacts (<8 Å)",  "x": 775,  "y": 35, "width": 165, "height": 70, "style": "fill: #D97706; color: #fff;" },
    { "id": "meta", "label": "Metagenomic DBs\nMGnify · UniRef50\n(2.4B Seqs!)",        "x": 970,  "y": 35, "width": 155, "height": 70, "style": "fill: #16A34A; color: #fff;" },
    { "id": "p34",  "label": "Parts 3 & 4:\nESM-2 · Attention\nZero-Shot · ESMFold",    "x": 1155, "y": 35, "width": 165, "height": 70, "style": "fill: #DC2626; color: #fff;" }
  ],
  "links": [
    { "from": "lib",  "to": "bc"   },
    { "from": "bc",   "to": "sel"  },
    { "from": "sel",  "to": "ngs"  },
    { "from": "ngs",  "to": "epi"  },
    { "from": "epi",  "to": "meta" },
    { "from": "meta", "to": "p34"  }
  ]
}
:::

:::matrix { .cards cols="1fr 1fr 1fr" gap="18px" }
[[0,0]]{ .blue }
### 1. Library Synthesis & Barcoding
Why testing `4,522` single mutants one-by-one fails, `epPCR` Poisson loads vs. `NNK` vs. silicon oligo pools, and **PacBio HiFi** barcode subassembly.

[[0,1]]{ .purple }
### 2. Pooled Functional Selection
Coupling genotype to phenotype via **Growth Competition**, **`FACS-seq` (`avGFP`)**, **Phage/Yeast Display**, **`Mega-Scale` proteolysis**, and clinical **`BRCA1` `SGE`**.

[[0,2]]{ .green }
### 3. Epistasis & Metagenomic Scale
Separating global folding cliffs from **specific `< 8 Å` 3D contacts** (`GB1`), plus how **`MGnify`/`UniRef50`** supply `ESM-2`'s evolutionary training corpus!
:::

---

# The Combinatorial Wall: Why One-by-One Mutagenesis Fails

Traditional site-directed mutagenesis clones, expresses, purifies, and assays **one mutant protein at a time**. For even a modest enzyme or fluorescent reporter like **Green Fluorescent Protein (`avGFP`, `L = 238` aa)**, combinatorial sequence space explodes immediately:

:::matrix { cols="0.92fr 1.08fr" gap="28px" }
[[0,0]]
![Bioluminescent Jellyfish Aequorea victoria Source of Wild-Type avGFP](lecture_08_coevolutionary_memory_ai/images/wiki_aequorea_gfp.jpg){ width=94% center }

*Bioluminescent jellyfish *Aequorea victoria*, the marine origin of wild-type `avGFP` (`1EMA`) benchmarked across Lecture 8 Parts 3 & 4. Credit: Mnolf, CC BY-SA 3.0 (Wikimedia Commons).*

[[0,1]]
### Sequence Space Explosion (`L = 238` aa)
- **All Single Substitutions ($19 L$):** `19 × 238 = 4,522` unique single-mutant proteins — at `10` mutants/week, classic biochemistry would take **`~9 years`** for one small protein!
- **All Pairwise Double Mutants ($\binom{L}{2} \cdot 19^2$):** **`10,181,283`** double mutants — impossible in individual test tubes, yet indispensable for measuring **epistasis**!
- **The Deep Mutational Scanning (`DMS`) Paradigm (Fowler & Fields, 2014):**
  1. Synthesize **`10⁴–10⁶` DNA variants simultaneously in one pooled tube**.
  2. Physically link each mutant protein to its encoding DNA/RNA inside a cell, phage, or bead.
  3. Apply a high-throughput **functional selection**, then use **Illumina NGS** to read the fitness of every variant in parallel!
:::

---
# Designing Variant Libraries: `epPCR` Poisson Load vs. Oligo Pools

The first wet-lab decision in a DMS experiment is **how to introduce mutations into the gene** — trading random multi-mutant epistasis against clean single-mutant coverage:

:::matrix { cols=45/55 gap="26px" }
[[0,0]]
![Error-Prone PCR Poisson Mutation Load vs Deterministic Silicon Oligo Pools](lecture_08_coevolutionary_memory_ai/images/dms_library_mutagenesis_scaling.png){ width=98% center }

[[0,1]]
### Error-Prone PCR (`epPCR`) vs. Deterministic Synthesis
- **Error-Prone PCR (`epPCR`):** Adding $\ce{Mn^{2+}}$ (replacing $\ce{Mg^{2+}}$), unbalanced dNTPs, or mutagenic analogs with low-fidelity *Taq* polymerase introduces random point mutations following a **Poisson law**:
$$
P(k; \lambda) = \frac{\lambda^k e^{-\lambda}}{k!}
$$
  - **Single-mutant ceiling ($\lambda = 1.0$):** At most **`36.8%`** of clones are clean singles (while `36.8%` are wasted wild-type and `26.4%` are multi-mutants!), and single-nt hits miss `~65%` of amino-acid substitutions!
  - **Sarkisyan `avGFP` ($\lambda \approx 3.7$):** Intentionally pushes **`88.4%`** into multi-mutants (`54,024` unique genotypes) specifically to map **higher-order epistasis**!
- **Silicon Oligo Pools (`Twist` / `Agilent`):** Inkjet-prints every exact desired mutant codon on silicon microarrays $\implies$ **`~100%` clean single mutants**, covering all `19L` substitutions!
:::

---

# Codon Degeneracy Physics: `NNN` vs. `NNK` vs. Silicon DNA

When performing **site-saturation mutagenesis** at each residue position, the choice of degenerate codon chemistry directly governs **stop-codon waste** and **sequencing cost**:

:::matrix { cols=50/50 gap="26px" }
[[0,0]]
![Site-Saturation Codon Design Skew and Stop-Codon Waste Across NNN, NNK, and Oligo Pools](lecture_08_coevolutionary_memory_ai/images/codon_degeneracy_nnk_vs_oligo.png){ width=98% center }

[[0,1]]
### Eliminating Genetic-Code Skew Before Sequencing
- **`NNN` (`64` codons):** Encodes all 20 amino acids, **but** wastes **`4.7%`** (`3/64`) on premature stop codons (`TAA, TAG, TGA`) and imposes a **`6:1`** abundance skew (`Leu, Ser, Arg` get 6 codons vs. `Met, Trp` getting 1)!
- **`NNK` / `NNS` (`32` codons; `K = G/T`, `S = G/C`):** Halves library size, cuts premature stops to **`3.1%`** (`1/32`, amber `TAG` only), and halves max skew to **`3:1`** — the classic budget standard for PCR nicking mutagenesis!
- **Silicon Oligo Pools & `TRIM` Trinucleotides (`19` exact codons):** Assigns **exactly 1 optimal host codon per mutant amino acid**:
  - **`0.0%`** accidental premature stops (intentional stops added only as clean null controls!).
  - **`1:1` uniform stoichiometry** $\implies$ cuts required downstream Illumina sequencing depth by **`3–6×`**!
:::

---

# Building & Barcoding Libraries: Long-Read Subassembly

An Illumina `2×150 bp` paired-end read cannot span a full-length `714 bp` `avGFP` gene (or `918 bp` `Mpro`) to observe distant double mutations on the same molecule. How does modern DMS read full-gene multi-mutants cheaply across dozens of selection bins?

:::static-diagram { width=94% center }
{
  "nodes": [
    { "id": "mut",  "label": "Full-Length Mutant\nORF Library\n(714 bp avGFP)",       "x": 15,  "y": 35, "width": 165, "height": 68 },
    { "id": "lig",  "label": "Append Random 3'\nDNA Barcode (N₂₀)\n(4²⁰ Tags!)",       "x": 215, "y": 35, "width": 170, "height": 68, "style": "fill: #2563EB; color: #fff;" },
    { "id": "hifi", "label": "One-Time PacBio HiFi\nSubassembly Lookup:\nBC → Full ORF","x": 420, "y": 35, "width": 185, "height": 68, "style": "fill: #7C3AED; color: #fff;" },
    { "id": "sel",  "label": "Run Pooled Selection\nAcross Replicates,\nBins & Timepoints","x": 640, "y": 35, "width": 185, "height": 68, "style": "fill: #D97706; color: #fff;" },
    { "id": "ill",  "label": "Cheap Illumina SE50\nCount 20-nt Barcodes\n(>100× Depth!)", "x": 860, "y": 35, "width": 180, "height": 68, "style": "fill: #16A34A; color: #fff;" }
  ],
  "links": [
    { "from": "mut",  "to": "lig"  },
    { "from": "lig",  "to": "hifi" },
    { "from": "hifi", "to": "sel"  },
    { "from": "sel",  "to": "ill"  }
  ]
}
:::

:::matrix { cols="0.86fr 1.14fr" gap="28px" }
[[0,0]]
![NHGRI Chemical Genomics High-Throughput Liquid Handling Robot](lecture_08_coevolutionary_memory_ai/images/wiki_oligo_automation.jpg){ width=92% center }

*Automated high-throughput robotic screening platform at NHGRI/NIH used for pooled library assembly and assay automation. Credit: Maggie Bartlett, NHGRI (Public Domain, Wikimedia Commons).*

[[0,1]]
### Three Superpowers of Barcode–Variant Subassembly
1. **Phasing distant mutations (Lecture 1 callback!):** A single **PacBio HiFi** (`Q30+` circular consensus) run pairs each `20-nt` barcode to its exact full-length multi-mutant sequence once!
2. **Built-in internal technical replicates:** If **`5–15` independent DNA barcodes** tag the *exact same* amino-acid mutant, their agreement immediately diagnoses PCR jackpotting & barcode noise!
3. **Massive sequencing savings:** Downstream selection replicates sequence only a tiny `~50 bp` amplicon across the barcode — slashing Illumina cost `>10×`!
:::

---

# Assay 1 — Growth Competition & Log-Enrichment Statistics

The simplest functional DMS assay couples protein activity directly to **cellular survival or division rate** (e.g., $\beta$-lactamase degrading ampicillin, or essential yeast enzymes under auxotrophic selection):

:::matrix { cols=50/50 gap="26px" }
[[0,0]]
![DMS Log-Enrichment Standard Error vs Pre-Selection Sequencing Depth](lecture_08_coevolutionary_memory_ai/images/dms_growth_enrichment_noise.png){ width=98% center }

[[0,1]]
### Exact Log-Enrichment Fitness & Poisson Shot Noise
- Sequencing the pooled population before ($t_0$) and after ($t_1$) $\Delta t$ generations of exponential competition measures relative growth fitness (`Enrich2` / `DiMSum`):
$$
F_v = \ln\!\left(\frac{f_{v,\text{post}} / f_{v,\text{pre}}}{f_{\text{wt},\text{post}} / f_{\text{wt},\text{pre}}}\right) = (r_v - r_{\text{wt}})\,\Delta t
$$
- **Poisson counting variance ($\sigma_F$):**
$$
\sigma_F \approx \sqrt{\frac{1}{c_{v,\text{pre}}} + \frac{1}{c_{v,\text{post}}} + \frac{1}{c_{\text{wt,pre}}} + \frac{1}{c_{\text{wt,post}}}}
$$
- **Why shallow libraries fail:** A deleterious mutant ($F_v = -2.0$, `7.4×` depleted) starting at only **`10` reads** drops to `~1.4` post-selection reads ($\sigma_F = \mathbf{0.92}$!) — making `≥ 100` pre-selection reads/variant mandatory for clean ground truth!
:::

---

# Hero DMS Target in 3D: `avGFP` (`1EMA`) & Chromophore Chemistry

Before examining fluorescence sorting (`FACS-seq`), inspect the exact atomic structure behind Lecture 8 Parts 3 & 4 — **Green Fluorescent Protein (`1EMA`, 1.9 Å X-ray, solved via $\ce{Se}$-Met `MAD` from Lecture 7!)**:

:::matrix { cols="0.92fr 1.08fr" gap="28px" }
[[0,0]]
![3dmol](lecture_08_coevolutionary_memory_ai/structures/gfp_1ema.pdb){width=100% height=365px style=cartoon color=spectrum pocket="66:crimson:0.45;96,222:royalblue:0.35" zoomTo=all spin=false bg=#f8fafc border-radius: 10px; border: 1px solid var(--border-color);}

*Interactive 3D: **Green Fluorescent Protein (`1EMA`, 1.9 Å X-ray)** showing the 11-strand $\beta$-barrel protecting the autocatalytic **`Ser65–Tyr66–Gly67` chromophore (`CRO 66`, crimson)** and catalytic residues **`Arg96`/`Glu222` (blue)** (drag to rotate).*

[[0,1]]
### Why `avGFP` Is Both a DMS Benchmark & an `ESMFold` Stress Test
- **Rigid 11-strand $\beta$-barrel ("can"):** Tightly shields the central helix from bulk solvent; mutating almost any inward-facing hydrophobic core residue collapses the barrel and extinguishes green light!
- **Autocatalytic post-translational chromophore maturation:** Without any external cofactor, backbone residues `Ser65–Tyr66–Gly67` undergo spontaneous nucleophilic cyclization, dehydration ($-\ce{H2O}$), and oxidation:
$$
\text{Ser65–Tyr66–Gly67} + \ce{O2} \xrightarrow{\text{Arg96, Glu222}} \text{Chromophore} + \ce{H2O} + \ce{H2O2}
$$
- **Direct link to Part 4:** Because **`1EMA`** starts at residue `2` (cleaved `Met1`) and requires covalent backbone cyclization into `CRO 66`, single-sequence **`ESMFold`** struggles right at the barrel center (Part 4 Slide 20)!
:::

---

# Assay 2 — `FACS-seq` / `Sort-seq` & `VAMP-seq` Stability Profiling

What if a protein's function does **not** alter cell growth rate (like `avGFP` fluorescence or human disease enzyme stability)? **Fluorescence-Activated Cell Sorting coupled to sequencing (`FACS-seq` / `Sort-seq`)** directly quantifies any optical phenotype across `>10⁷` cells/hour:

:::matrix { cols="0.96fr 1.04fr" gap="28px" }
[[0,0]]
![Fluorescent Protein Variants Glowing Across Green to Red Spectrum Under UV Illumination](lecture_08_coevolutionary_memory_ai/images/wiki_gfp_cells_microscopy.jpg){ width=96% center }

*Engineered fluorescent protein variants glowing across the green–yellow–orange–red emission spectrum under UV excitation. Credit: Erin Rod, CC BY-SA 4.0 (Wikimedia Commons).*

[[0,1]]
### How Sarkisyan et al. (*Nature* 2016) Measured `54,024` `avGFP` Mutants
1. Express the barcoded `avGFP` library in *E. coli* (`1` plasmid per cell via low-copy transformation).
2. Flow millions of single cells through a **`488 nm` FACS laser** and sort them simultaneously into **`K = 8` log-fluorescence gates** (from dark `Bin 1` to bright wild-type `Bin 8`).
3. Sequence barcodes in each bin to compute every variant's continuous mean log-fluorescence:
$$
\hat{\mu}\_v = \frac{\sum_{b=1}^{K} w_{v,b}\,\mu_b}{\sum_{b=1}^{K} w_{v,b}}
$$
4. **Generalizing to ANY protein (`VAMP-seq`, Matreyek et al. 2018):** Fuse `EGFP` onto any human protein (`PTEN`, `TPMT`): destabilizing mutants misfold and are degraded by the proteasome $\implies$ lower cellular green fluorescence $\implies$ high-throughput **in-cell stability DMS**!
:::

---

# Interactive Lab — DMS Library Coverage & Growth Shot-Noise Lab

<div style="float: right; width: 65%; margin: 4px 0 12px 26px;">
<iframe src="lecture_08_coevolutionary_memory_ai/demo/dms_library_sequencing_lab.html" title="Interactive DMS Library Mutagenesis, Completeness, and Growth Enrichment Shot-Noise Lab" style="width: 100%; height: 520px; border: 1px solid var(--border-color); border-radius: 10px; background: var(--secondary-bg); display: block;"></iframe>
</div>

### Guided Exploration
- **Tab 1 (Library Mutagenesis & Coverage):**
  - Start on **`avGFP` `epPCR` (`L = 238`, `λ = 3.7`)**: verify `19L = 4,522` singles and **`88.4%` multi-mutants** (ideal for epistasis!), then click **`avGFP` Singles Peak (`λ = 1.0`)** to see `epPCR` hit its **`36.8%` single-mutant ceiling**!
  - Click **`GB1` Oligo Library (`L = 56`, `6,000` clones)** to see `99.6%` variant capture with only `106k` reads for `100×` coverage!
- **Tab 2 (Growth Enrichment & Shot Noise):**
  - Compare **Deleterious (`100` reads, `F = −2.00`, `σ_F = ±0.29`)** against **Shallow Trap (`10` reads)**: `c_post` crashes to **`1.4` reads** and `σ_F` explodes to **`±0.92`** (`95% CI = ±1.80`!), swallowing the true fitness signal!

<button class="demo-btn" onclick="window.open('lecture_08_coevolutionary_memory_ai/demo/dms_library_sequencing_lab.html', '_blank')">Open Fullscreen ↗</button>

<div style="clear: both;"></div>

---

# Assay 3 — Display Panning (`Phage` / `Yeast`) & `Mega-Scale` Folding

Two specialized high-throughput assays push DMS beyond cellular growth and fluorescence to directly measure **binding affinity ($K_d$)** and **absolute folding thermodynamics ($\Delta G_{\text{fold}}$)**:

:::matrix { cols="0.96fr 1.04fr" gap="28px" }
[[0,0]]
![Phage Display Genotype-Phenotype Linkage and Affinity Panning Cycle](lecture_08_coevolutionary_memory_ai/images/wiki_phage_display.png){ width=96% center }

*Phage display panning cycle: each filamentous bacteriophage displays a mutant protein fused to its coat while encapsulating the encoding gene inside (`10¹⁰` library scale). Credit: Thomas Shafee, CC BY 4.0 (Wikimedia Commons).*

[[0,1]]
### Direct Binding Affinity & Proteolytic Stability Scales
1. **Phage Display (`10¹⁰` variants) & Yeast Surface Display (`10⁸`):**
   - Physically tether each mutant to its own phage particle or yeast cell wall; titrate across concentrations of a fluorescent target ligand (e.g., **Starr et al., *Cell* 2020** mapped `ACE2` affinity & antibody escape across all `3,800+` single mutants of **SARS-CoV-2 Spike RBD**!).
2. **`Mega-Scale` cDNA Proteolysis (`Tsuboyama et al., Nature 2023`):**
   - Displays `~900,000` mutant mini-proteins covalently fused to their own cDNA, digests them across graded **trypsin/chymotrypsin concentrations**, and sequences intact survivors!
   - Unfolded mutants get cleaved immediately $\implies$ directly measures quantitative **$\Delta G_{\text{fold}}$ (`kcal/mol`) across `776,298` variants** — an unprecedented thermodynamic benchmark for protein AI!
:::

---

# The Cooperative Folding Cliff & Global Nonlinear Epistasis

Why do experimental DMS datasets like Sarkisyan's `avGFP` exhibit a **sharp bimodal distribution** (most variants either bright `~1.0` or completely dark `~0.0`) — and why did Part 3 warn that **Pearson $r$ penalizes models relative to Spearman $\rho$**?

:::matrix { cols=50/50 gap="26px" }
[[0,0]]
![Two-State Boltzmann Folding Sigmoid Showing Global Nonlinear Epistasis vs 3D Compensatory Rescue](lecture_08_coevolutionary_memory_ai/images/sortseq_facs_binning_cliff.png){ width=98% center }

[[0,1]]
### Two-State Boltzmann Buffering Creates Apparent Epistasis
- At $298\text{ K}$ ($RT = 0.592\text{ kcal/mol}$), the folded fluorescent fraction obeys the cooperative **Boltzmann sigmoid**:
$$
f(\Delta G) = \frac{1}{1 + \exp\!\bigl(\Delta G / RT\bigr)}
$$
- **Global (non-specific) epistasis:** Wild-type proteins carry a stability margin ($\Delta G_{\text{wt}} \approx -2.0\text{ kcal/mol}$, `96.7%` folded).
  - Two **distant, non-contacting** mutations ($\Delta\Delta G_{\text{int}} = 0$) each adding `+1.4 kcal/mol` sit individually on the buffered plateau (`73.4%` folded!).
  - Combined together ($\Delta G_{AB} = +0.8\text{ kcal/mol}$), they plunge over the cliff (`20.6%` folded, observed epistasis $\epsilon_{\text{obs}} = \mathbf{-1.00}$!) — even though residues $A$ and $B$ **never touch in 3D**!
- **Link to Part 3:** Removing this global monotone curve recovers linear $\Delta\Delta G$ additivity AND explains why **Spearman rank $\rho$** is the gold-standard ProteinGym metric!
:::

---

# Clinical `MAVE` Assays: Reclassifying `BRCA1` VUS (`SGE`)

In **Lecture 3**, we saw that clinical exome sequencing discovers thousands of missense **Variants of Uncertain Significance (`VUS`)** in tumor suppressors like **`BRCA1`** that leave patients without actionable diagnoses. **Saturation Genome Editing (`SGE`, Findlay et al. *Nature* 2018)** applies DMS directly inside the native human chromosome:

:::static-diagram { width=96% center }
{
  "nodes": [
    { "id": "crispr", "label": "CRISPR-Cas9 Cut\nin Native BRCA1\nExon (HAP1 Cells)",  "x": 15,  "y": 35, "width": 170, "height": 68 },
    { "id": "hdr",    "label": "Oligo-Pool HDR\nInstall All ~4,000\nSNVs Endogenously","x": 220, "y": 35, "width": 175, "height": 68, "style": "fill: #2563EB; color: #fff;" },
    { "id": "hap",    "label": "Haploid HAP1 Line\n(Only 1 Copy of\nBRCA1 — Essential!)", "x": 430, "y": 35, "width": 175, "height": 68, "style": "fill: #7C3AED; color: #fff;" },
    { "id": "day",    "label": "Day 5 → Day 11\nAmplicon NGS:\nDepletion = LoF!",     "x": 640, "y": 35, "width": 170, "height": 68, "style": "fill: #D97706; color: #fff;" },
    { "id": "clin",   "label": "ClinVar / ACMG\nPS3 Functional Evidence\n96% Concordance!","x": 845, "y": 35, "width": 185, "height": 68, "style": "fill: #16A34A; color: #fff;" }
  ],
  "links": [
    { "from": "crispr", "to": "hdr"  },
    { "from": "hdr",    "to": "hap"  },
    { "from": "hap",    "to": "day"  },
    { "from": "day",    "to": "clin" }
  ]
}
:::

:::matrix { cols="1fr 1fr" gap="28px" }
[[0,0]]
### Why Native-Locus `SGE` Outperforms Plasmid Assays
- Edits **`BRCA1` in its endogenous genomic locus**, capturing **both** protein-folding/RING-domain defects **and** cryptic RNA splicing disruptions (Lecture 4!) simultaneously!
- Because `HAP1` cells are near-haploid and require functional `BRCA1` for DNA repair, every loss-of-function SNV depletes cleanly by Day 11 (`~96%` sensitivity/specificity against known ClinVar pathogenic & benign controls!).

[[0,1]]
### Proactive Variant Atlases (`Atlas of Variant Effects`)
- Instead of waiting decades for families to accumulate clinical segregation evidence, proactive `MAVE` maps score **every possible SNV before the first patient carries it** — AND provide gold-standard clinical validation for zero-shot **`ESM-2` / `AlphaMissense`** predictors!
:::

---

# Double-Mutant Epistasis Recovers 3D Protein Folds

Once we factor out global folding-cliff nonlinearity ($f(\Delta G)$), **when does a double mutant genuinely deviate from additive thermodynamics ($\Delta\Delta G_{AB} \ne \Delta\Delta G_A + \Delta\Delta G_B$)?** Almost exclusively when residues $i$ and $j$ **physically touch in 3D**!

:::matrix { cols=50/50 gap="26px" }
[[0,0]]
![Specific Double-Mutant Epistasis Enrichment Strictly Below 8 Angstrom 3D Contact Distance](lecture_08_coevolutionary_memory_ai/images/dms_epistasis_3d_contact_enrichment.png){ width=98% center }

[[0,1]]
### Experimental Twin of Part 3's Potts $J_{ij}$ & `ESM-2` Attention
- **Specific structural epistasis ($\Delta\Delta G_{\text{int}} \ne 0$):**
  - If two residues pack tightly across a hydrophobic core or salt bridge ($d(C\beta_i, C\beta_j) < 8\text{ Å}$), mutating $i$ reshapes the steric/electrostatic microenvironment felt by $j$!
  - Distant non-contacting residues (`> 10 Å`) contribute purely additively to $\Delta G_{\text{fold}}$ ($\Delta\Delta G_{\text{int}} \approx 0$).
- **3D Fold Reconstruction from DMS Alone (Schmiedel & Lehner; Rollins et al., *Nature Genetics* 2019):**
  - Ranking residue pairs by residual **specific epistasis** extracts an experimental 3D contact map (`< 8 Å`) accurate enough to fold proteins down to **`~2–3 Å` RMSD** using distance geometry — **without a single X-ray crystal, Cryo-EM grid, or evolutionary MSA!**
:::

---

# Epistasis in 3D: Protein G B1 Domain (`1PGA`, `536,944` Mutants)

Inspect the landmark experimental dataset that proved pairwise mutagenesis maps 3D structure directly — **Immunoglobulin-binding B1 domain of Streptococcal Protein G (`1PGA`, 56 residues)**:

:::matrix { cols="0.92fr 1.08fr" gap="28px" }
[[0,0]]
![3dmol](lecture_08_coevolutionary_memory_ai/structures/gb1_1pga.pdb){width=100% height=365px style=cartoon color=spectrum pocket="3,5,30,43,54:crimson:0.45" zoomTo=all spin=false bg=#f8fafc border-radius: 10px; border: 1px solid var(--border-color);}

*Interactive 3D: **Protein G B1 domain (`1PGA`, 56 aa)** highlighting its buried hydrophobic core (**`Tyr3, Leu5, Phe30, Trp43, Val54`**, crimson) where pairwise steric coupling drives strong specific epistasis (drag to rotate).*

[[0,1]]
### Olson et al. (*Current Biology* 2014): Complete Pairwise Fitness Map
- **Complete single + double coverage:** Measured IgG-Fc binding fitness across **`1,045` single mutants** (`98%` of `19 × 55`) and **`536,944` pairwise double mutants** (`94%` of all possible pairs!) via **mRNA display + Illumina NGS**.
- **What the core reveals:**
  - Notice in the 3D viewer how **`Tyr3`, `Leu5`, `Phe30`, `Trp43`, and `Val54`** interlock tightly between the central $\alpha$-helix and the 4-strand $\beta$-sheet!
  - Strong positive compensatory epistasis (`bulk-down + bulk-up` packing swaps) concentrates directly on these `< 8 Å` core contacts — the **exact physical mechanism** that **`ESM-2` attention heads** discover across billions of natural sequences in Parts 3 & 4!
:::

---

# Interactive Lab — `Sort-seq` Binning & Thermodynamic Epistasis

<div style="float: right; width: 65%; margin: 4px 0 12px 26px;">
<iframe src="lecture_08_coevolutionary_memory_ai/demo/sortseq_epistasis_thermodynamics_lab.html" title="Interactive Sort-seq FACS Binning and Global vs Specific Thermodynamic Epistasis Lab" style="width: 100%; height: 520px; border: 1px solid var(--border-color); border-radius: 10px; background: var(--secondary-bg); display: block;"></iframe>
</div>

### Guided Exploration
- **Tab 1 (`FACS-seq` / `Sort-seq` Binning):**
  - Compare **Sarkisyan 8-Bin (`μ = 3.20` $\to$ `μ̂ = 3.19`, bias `−0.01`)** against **Coarse 2-Bin Gate (`μ̂ = 3.00`, bias `−0.20`)** to see why finer FACS gating resolves quantitative fluorescence!
  - Click **Partial Loss (`μ = 2.10`)** and **Dark Mutant (`μ = 0.40`)** to watch read counts shift left into Bins 1–2.
- **Tab 2 (Global Cliff vs. 3D Contact Epistasis):**
  - Start on **Global Cliff (`ΔΔG_int = 0.0`)**: single mutants sit bright (`73.4%`), yet `AB` plunges to **`20.6%` (`ε_obs = −1.00`)** with **zero physical contact**!
  - Click **3D Compensatory Rescue (`ΔΔG_int = −2.2`)** to watch `f(AB)` snap back to **`91.4%` (`ε_obs = +0.50`)**, then test **Hyper-Stable WT (`ΔG_wt = −4.0`)** to see how a deep stability margin buffers almost all epistasis (`ε_obs = −0.10`)!

<button class="demo-btn" onclick="window.open('lecture_08_coevolutionary_memory_ai/demo/sortseq_epistasis_thermodynamics_lab.html', '_blank')">Open Fullscreen ↗</button>

<div style="clear: both;"></div>

---

# Engine 2 — Metagenomic Sequence Mining (`MGnify` & `UniRef50`)

Experimental DMS maps **thousands of mutants of one protein**. How did Meta's `ESM-2` learn universal folding grammar across **every protein family on Earth** without a single DMS label or crystal structure? By mining **environmental metagenomes**!

:::matrix { cols="0.92fr 1.08fr" gap="28px" }
[[0,0]]
![Deep-Sea Hydrothermal Black Smoker Vent Ecosystem Powering Metagenomic Discovery](lecture_08_coevolutionary_memory_ai/images/wiki_metagenomics_ocean.jpg){ width=94% center }

*Deep-sea hydrothermal black smoker vent harboring unculturable extremophile archaea and bacteria — a prime source of novel protein diversity in `MGnify` and the `ESM Metagenomic Atlas`. Credit: MARUM, Universität Bremen, CC BY 4.0 (Wikimedia Commons).*

[[0,1]]
### Harvesting Evolution's 3.8-Billion-Year Experiment
- **`> 99%` of Earth's microbes cannot be cultured in Petri dishes:** Global shotgun metagenomics (**`Tara Oceans`**, soil, deep-sea vents, gut microbiomes) extracts raw environmental DNA directly, assembles contigs, and calls billions of open reading frames (`MGnify` / `BFD`).
- **Why Clade Redundancy Clustering (`UniRef50`) Is Essential:**
  - Raw databases are massively skewed toward *E. coli*, SARS-CoV-2, and human/mouse genomes — naive training would memorize clinical clades!
  - Clustering at **`50%` sequence identity (`UniRef50`, `~65M` clusters)** and sampling uniformly across clusters forces `ESM-2` to learn universal **biophysical constraints** across the entire tree of life!
:::

---

# The `10,000×` Sequence-to-Structure Gap & `ProteinGym`

Comparing the exponential explosion of shotgun metagenomic protein sequences against the painstaking pace of experimental 3D structure determination (Lecture 7) explains **why self-supervised Protein AI became inevitable**:

:::matrix { cols=50/50 gap="26px" }
[[0,0]]
![Exponential Growth of Metagenomic Protein Sequences vs Experimental PDB Structures](lecture_08_coevolutionary_memory_ai/images/metagenomic_sequence_growth_and_clustering.png){ width=98% center }

[[0,1]]
### Bridging Natural Sequences to Experimental Validation
- **The `> 10,000×` Gap:** Public metagenomic & UniProt repositories now hold **`> 2.4 billion` protein sequences**, whereas 50+ years of X-ray, Cryo-EM, and NMR have resolved **`~225,000` PDB structures**!
- **`ESM Metagenomic Atlas`:** Using MSA-free **`ESMFold`** (`~60×` faster than AlphaFold 2, Part 3!), Meta folded **`> 617 million` metagenomic proteins** in two weeks — uncovering thousands of previously unknown folds!
- **`ProteinGym` Benchmark (Notin et al., *NeurIPS* 2023):** Curates **`217` standardized DMS assays (`> 2.5 million` assayed variants)** spanning stability, catalysis, binding, and organismal fitness — the unified yardstick evaluating zero-shot **`ESM-2`**, **`EVE`**, **`Tranception`**, and **`SaProt`**!
:::

---

# Closing the Loop: AI-Guided Design–Build–Test–Learn (`DBTL`)

In modern protein engineering and therapeutics, **Protein Language Models (Parts 3 & 4)** and **High-Throughput DMS (Part 2)** no longer operate separately — they form a rapid, closed-loop discovery engine:

:::matrix { .cards cols="1fr 1fr 1fr" gap="18px" }
[[0,0]]{ .purple }
### 1. Design (Zero-Shot & Generative AI)
Score `10⁶` candidate mutations *in silico* with **`ESM-2` log-odds**, or generate *de novo* backbones/sequences with **`ESM3`** and **`RFdiffusion`** — pruning `> 90%` of dead misfolded variants before touching a pipette!

[[0,1]]{ .blue }
### 2. Build (Silicon DNA & Barcoding)
Order **`10⁴–10⁵` exact AI-designed variants** on a single silicon oligo chip (`1:1` uniform stoichiometry, `0%` stop-codon waste), clone with `N₂₀` barcodes, and verify by **PacBio HiFi** subassembly.

[[0,2]]{ .green }
### 3. Test & Learn (DMS $\to$ Fine-Tune)
Measure true quantitative fitness via **`FACS-seq`**, **Display**, or **Proteolysis** + Illumina NGS; feed measured `ΔΔG` & epistatic labels back to fine-tune supervised predictors (`Active Learning`) for the next round!
:::

> **Why wet-lab DMS will never disappear:** Zero-shot evolutionary models (`ESM-2`) excel at natural stability and conservation, but **cannot see non-natural engineering goals** (e.g., synthetic plastic-degrading catalysis, novel drug binding, or immune-evasive biomanufacturing stability) without experimental DMS feedback!

---
# High-Throughput Functional Assay Modalities Comparison Matrix

Selecting the right experimental DMS or sequence-mining instrument depends on **library scale**, **assayable phenotype**, **gene length**, and **thermodynamic readout**:

:::matrix { cols="1fr" }
[[0,0]]
| Experimental Modality | Typical Scale | Phenotype Measured | Genotype–Phenotype Link | Key Strength | Primary Artifact / Limit |
| :--- | :---: | :--- | :--- | :--- | :--- |
| **Growth Competition (`Enrich2`)** | `10⁴–10⁶` | Survival / enzyme turnover | Intracellular plasmid | Ultra-simple pooled prep | Confounds expression vs. activity; shallow dropout noise |
| **`FACS-seq` / `Sort-seq` (`avGFP`)** | `10⁴–10⁵` | Fluorescence / `VAMP-seq` | Single cell (`1` variant/cell) | Quantitative continuous $\hat{\mu}_v$ | FACS throughput ceiling (`~10⁷` cells/h); coarse-bin bias |
| **Phage / Yeast Display** | **`10⁸–10¹⁰`** | Binding affinity ($K_d$) | Coat fusion / cell wall | Massive combinatorial scale | Expression/display avidity bias; secreted proteins only |
| **`Mega-Scale` Proteolysis** | **`~10⁶`** | **Absolute $\Delta G_{\text{fold}}$** | cDNA display fusion | Direct thermodynamic $\Delta\Delta G$ | Restricted to compact single-domain proteins (`< 80` aa) |
| **Chromosomal `SGE` (`BRCA1`)** | `10³–10⁴` | Endogenous human function | `CRISPR` HDR in `HAP1` | Captures **both** folding & splicing | Limited to essential genes with haploid selection |
| **Metagenomic Mining (`MGnify`)** | **`2.4 × 10⁹`** | 3.8 Gyr natural survival | Environmental DNA assembly | Unsupervised `ESM-2` training fuel | Clade sampling skew $\implies$ requires `UniRef50` clustering |
:::

---
# Artifact-to-Algorithm Traceability Map (Part 2 $\to$ Parts 3 & 4)

Every statistical metric, neural architecture choice, and `ESM-2` / `ESMFold` caveat in Lecture 8 Parts 3 and 4 traces directly back to a physical property of DMS assays or metagenomic sampling from Part 2:

:::matrix { cols="1fr" }
[[0,0]]
| Part 2 Experimental Phenomenon | Observable Signature in Data | Exact Part 3 Algorithm & Part 4 `ESM-2` / `ESMFold` Response |
| :--- | :--- | :--- |
| **Cooperative Boltzmann folding cliff (`avGFP`)** | Bimodal bright/dark plateau; nonlinear curve | **Spearman rank $\rho$** beats linear Pearson $r$ on ProteinGym & DMS |
| **Global vs. specific `< 8 Å` 3D epistasis (`GB1`)** | Double mutants violate additive PSSM sum | **Potts $J_{ij}$ couplings** & **Multi-head Self-Attention** (zero PSSM bias!) |
| **Metagenomic clade redundancy (`MGnify`)** | Over-represented *E. coli* / viral lineages | **`UniRef50` (`50%` clustering)** pretraining + **APC rank-1 denoising** |
| **Post-translational `CRO 66` cyclization (`1EMA`)** | Cleaved `Met1`; covalent ring + $\ce{O2}$ | **`1EMA` residue offset (`2..229`)** & single-sequence **`ESMFold` blind spot** |
| **Shallow pre-selection DMS dropout (`< 20` reads)** | Wide $\sigma_F$ bars & `NaN` / truncated scores | **Drop `NaN`s & filter low-count variants** (`Homework Task 2 & 3`) |
| **Unlabeled `10,000×` sequence-to-structure gap** | `2.4B` sequences vs. only `225k` PDBs | **Self-supervised `MLM` (`15%` masking)** + **Zero-shot log-odds** ($z_{\text{mut}} - z_{\text{wt}}$) |
:::

---

# Summary & Bridge to Part 3 (Underlying Algorithms)

:::matrix { .summary cols="1fr 1fr 1fr" gap="20px" }
[[0,0]]{ .blue }
### Libraries & Barcodes
#### Building `10⁵` Mutants
- `19L` & `10⁷` doubles break 1-by-1 assays
- `epPCR` ($\ce{Mn^{2+}}$): max `36.8%` singles ($\lambda=1$) vs. `88%` multi ($\lambda=3.7$)
- **Silicon oligo pools:** `1:1` skew, `0%` stops
- **PacBio HiFi** maps `N₂₀` barcodes $\to$ full ORF for cheap Illumina counting

[[0,1]]{ .purple }
### Selection & Epistasis
#### Measuring Fitness
- **Growth (`Enrich2`):** $F_v = \Delta r\,\Delta t$ needs `≥100×` reads against shot noise
- **`FACS-seq` (`avGFP` `1EMA`)** & **Display** / **`Mega-Scale`** / **`BRCA1 SGE`**
- **Boltzmann sigmoid** creates global cliff epistasis
- Specific epistasis (`GB1` `1PGA`) maps **`< 8 Å` 3D contacts** directly!

[[0,2]]{ .green }
### Metagenomes & AI
#### Scaling to `2.4B`
- Environmental DNA (`MGnify` / `BFD`) creates a **`> 10,000×`** sequence-to-structure gap
- **`UniRef50`** clustering removes clade bias for `ESM-2` training
- **`ProteinGym` (`217` DMS assays)** benchmarks zero-shot AI
- **AI + Oligo Pools + DMS** closes the **DBTL** engineering loop!
:::

> **Bridge to Part 3 (Underlying Algorithms):** Now that we understand how wet-lab **Deep Mutational Scanning (`avGFP` `1EMA`, `GB1` `1PGA`, `BRCA1 SGE`)** quantifies thermodynamic cliffs and 3D epistatic contacts — and how **global metagenomic sequencing (`UniRef50`)** supplies 3.8 billion years of natural evolutionary survival — **Part 3** derives the exact statistical-physics and deep-learning machinery (**Potts $J_{ij}$ Hamiltonians**, **RoPE relative geometry**, **scaled multi-head Self-Attention**, **`MLM` + `APC` contact extraction**, **zero-shot log-odds $\log Z$ cancellation**, and **MSA-free `ESMFold` $\text{SE}(3)$ IPA**) that unlocks co-evolutionary memory!
