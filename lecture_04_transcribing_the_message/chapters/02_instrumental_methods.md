:::titlepage
[[top]]
Part 2

[[title]]
Instrumental Methods

[[subcaption]]
Bulk RNA-Seq · Poly-A Selection · Reverse Transcription · Stranded cDNA · Experimental Design
:::

---

# Curriculum & Transcriptomic Data-Supply Roadmap

In Lectures 1–3 we sequenced **static genomic DNA** (exact nucleotide coordinates, constant diploid copy number). Bulk RNA-seq measures **dynamic transcriptomes** spanning **5 orders of magnitude** in abundance — supplying the raw cDNA FASTQ reads (`19.1–23.1 M`/sample in yeast `GSE135568`) that feed `kallisto` and `PyDESeq2` in Parts 3 and 4:

:::static-diagram { width=96% center }
{
  "nodes": [
    { "id": "cell", "label": "Live Cultures\n30°C vs. 39°C\n(n = 3+3 flasks)", "x": 15,   "y": 35, "width": 150, "height": 70 },
    { "id": "ext",  "label": "Total RNA +\nBioanalyzer\nRIN QC (1–10)",     "x": 195,  "y": 35, "width": 150, "height": 70, "style": "fill: #2563EB; color: #fff;" },
    { "id": "sel",  "label": "Poly-A Beads or\nrRNA Depletion\n(3% → 93% mRNA)", "x": 375, "y": 35, "width": 165, "height": 70, "style": "fill: #7C3AED; color: #fff;" },
    { "id": "frag", "label": "Mg²⁺ Fragment\n(~200 bp inserts)\n→ eff_length", "x": 570, "y": 35, "width": 160, "height": 70, "style": "fill: #0891B2; color: #fff;" },
    { "id": "rt",   "label": "RT + dUTP/UNG\nStranded cDNA\n+ SPRI & PCR",    "x": 760, "y": 35, "width": 160, "height": 70, "style": "fill: #D97706; color: #fff;" },
    { "id": "seq",  "label": "Illumina SBS\n~20 M cDNA reads\n(fixed budget)", "x": 950, "y": 35, "width": 160, "height": 70, "style": "fill: #16A34A; color: #fff;" },
    { "id": "p3",   "label": "Parts 3 & 4:\nkallisto EM +\nPyDESeq2 NB",      "x": 1140, "y": 35, "width": 160, "height": 70, "style": "fill: #DC2626; color: #fff;" }
  ],
  "links": [
    { "from": "cell", "to": "ext"  },
    { "from": "ext",  "to": "sel"  },
    { "from": "sel",  "to": "frag" },
    { "from": "frag", "to": "rt"   },
    { "from": "rt",   "to": "seq"  },
    { "from": "seq",  "to": "p3"   }
  ]
}
:::

:::matrix { .cards cols="1fr 1fr 1fr" gap="18px" }
[[0,0]]{ .purple }
### 1. RNA Isolation & Fragmentation
Why raw total RNA wastes `>95%` of reads on rRNA, how `RIN` degradation creates **3' coverage bias**, and how $\text{Mg}^{2+}$ fragmentation creates `kallisto`'s `eff_length`.

[[0,1]]{ .orange }
### 2. RT, Strandedness & Duplicates
Random-hexamer priming waves in FastQC, **dUTP/UNG** strand preservation (`--rf-stranded`), and why coordinate deduplication destroys `SSA1` & `HSP104`.

[[0,2]]{ .green }
### 3. Design, Depth & Provenance
Why fixed-budget sequencing causes compositional bias (and when **ERCC spike-ins** rescue it), why **replicates beat depth**, and `GSE135568` yeast provenance.
:::

---
# The Total RNA Bottleneck: Why You Cannot Sequence Raw RNA

Unlike genomic DNA (where every locus is present at ~2 copies/cell), cellular total RNA is overwhelmingly dominated by **translation machinery**, not protein-coding messages:

:::matrix { cols="0.95fr 1.05fr" gap="28px" }
[[0,0]]
![3dmol](lecture_04_transcribing_the_message/structures/rrna_1c2x.pdb){width=100% height=360px style=cartoon color=spectrum spin=false bg=#f8fafc border-radius: 10px; border: 1px solid var(--border-color);}

*Interactive 3D: Folded 120-nt 5S ribosomal RNA (PDB `1C2X`, 5'→3' spectrum; drag to rotate, scroll to zoom).*

[[0,1]]
### Cellular RNA Mass Budget (Homework Task 5, Q2)
- **Ribosomal RNA (`80–85%`):** Eukaryotic `28S`, `18S`, `5.8S`, and `5S` rRNAs (`16S`/`23S`/`5S` in bacteria) dominate total extracted RNA mass.
- **Transfer RNA (`10–15%`):** Compact `~75–90 nt` cloverleaf adaptors.
- **Protein-coding mRNA (`1–5%`):** The dynamic transcriptome we actually want to quantify!
- **Sequencing consequence:** Converting unenriched total RNA directly to cDNA wastes **`>95%` of every Illumina flow cell** on identical rRNA copies — leaving `<1 M` usable mRNA reads out of a `20 M` library!
- **Direct link to Part 4 (`kallisto` QC):** In `run_info.json`, clean poly-A libraries hit **`p_pseudoaligned = 70–90%`**; a sudden drop to **`< 50%`** is the classic alarm for **failed rRNA removal**, wrong organism index, or adapter dimers.
:::

---

# Enrichment Yield: Poly-A Selection vs. rRNA Depletion

Two complementary wet-lab chemistries strip away the `82%` rRNA sea — choosing between them changes the read budget, biological scope, and required sequencing depth:

:::matrix { cols="1.15fr 0.85fr" gap="26px" }
[[0,0]]
![Total RNA Composition vs Poly-A Selection and rRNA Depletion Yield](lecture_04_transcribing_the_message/images/rna_composition_enrichment.png){ width=98% center }

[[0,1]]
### Reading the Enrichment Budget
- **Poly-A Selection (`~27×` mRNA boost):**
  - Captures mature eukaryotic 3'-polyadenylated mRNAs (`~93%` exonic reads, `<2%` rRNA).
  - Lowest sequencing cost per coding gene (`15–25 M` reads suffices — used for yeast `GSE135568`).
- **rRNA Depletion (Total RNA-Seq):**
  - Strips `28S`/`18S`/`5.8S`/`5S` (and mitochondrial rRNAs), leaving **all** remaining transcripts (`~55%` mature exons + `~38%` nascent pre-mRNA introns & non-polyadenylated **lncRNAs**).
  - Requires **`~1.7–2×` more total reads** (`40–60 M`) to match Poly-A exonic depth, but rescues degraded samples and non-polyA biology!
:::

---
# RNA Fragility, RNases & Integrity Quality Control (`RIN`)

Before spending thousands on sequencing, every RNA sample must pass **microfluidic capillary electrophoresis** (`Agilent Bioanalyzer` or `TapeStation`) because RNA is chemically orders of magnitude more fragile than DNA:

:::matrix { cols="50/50" gap="5px" }
[[0,0]]
![RNA Integrity RIN and 3-Prime Coverage Bias Under Poly-A Capture](lecture_04_transcribing_the_message/images/rin_degradation_3prime_bias.png){ width=98% center }

[[0,1]]
### Chemistry of Degradation & 3' Coverage Skew
- **Why RNA self-destructs:** The reactive **2'-OH** group on ribose drives spontaneous transesterification, while heat-stable environmental **RNases** (skin, dust, water) cleave strands within seconds.
- **RNA Integrity Number (`RIN`, 1–10):**
  - **`RIN 8–10` (Intact):** Sharp `28S` and `18S` rRNA peaks (`28S:18S ≈ 2:1`); flat gene-body coverage.
  - **`RIN 5–7` (Partially degraded):** Baseline smear rises between peaks.
  - **`RIN < 4` (FFPE biopsy):** `28S`/`18S` peaks collapse into `<300 nt` fragments.
- **Poisson cleavage physics:** Under Poly-A capture, a segment at position $x \in [0,1]$ stays tethered to the 3' poly-A tail only if zero breaks occur in $[x, 1]$:
$$
C_{\text{polyA}}(x) \propto e^{-\lambda(\text{RIN}) \cdot (1 - x)}
$$
  At `RIN = 3.0`, Poly-A produces a **`19×` 3'/5' skew** — **rRNA depletion** captures internal fragments independently of the tail and restores flat coverage!
:::

---

# Magnetic Oligo(dT) Bead Capture & Wet-Lab Enrichment

Both enrichment strategies rely on sequence-specific **nucleic acid hybridization** followed by solid-phase magnetic separation (`MagRack`) or enzymatic cleavage:

:::matrix { cols="0.82fr 1.18fr" gap="28px" }
[[0,0]]
![Magnetic Rack Holding Microcentrifuge Tube with Paramagnetic Beads](lecture_04_transcribing_the_message/images/wiki_magrack_beads.jpg){ width=84% center }
*Magnetic separation rack pulling brown paramagnetic beads to the tube wall while unbound supernatant is aspirated. Credit: Cirosantilli2, CC BY-SA 4.0 (Wikimedia Commons).*

[[0,1]]
### Two Wet-Lab Enrichment Mechanisms
- **Poly-A Pull-Down (Oligo-dT Paramagnetic Beads):**
  - Beads coated with `dT₂₅` oligonucleotides base-pair with the `~50–250 nt` 3' **poly(A) tail** of mature eukaryotic mRNAs.
  - Magnet immobilizes bead–mRNA complexes on the tube wall; rRNA and tRNA wash away in the supernatant; low-salt heating elutes purified mRNA.
- **rRNA Depletion (`RNase H` or Biotinylated Capture Probes):**
  - **Enzymatic (`RNase H`):** Antisense DNA oligos tile `18S`/`28S`/`5.8S`/`5S` rRNAs $\to$ `RNase H` digests specifically the RNA strand of `RNA:DNA` hybrids $\to$ `DNase I` removes the DNA oligos.
  - **Bead subtraction (`Ribo-Zero`):** Biotinylated anti-rRNA probes pull rRNAs onto streptavidin beads; **supernatant** is kept!
- **When Poly-A Fails Completely:** Prokaryotes (bacteria lack stable 3' poly-A tails), clinical **FFPE** tissue (`RIN 2–4`), replication-dependent **histone mRNAs**, circular RNAs, and nascent intronic pre-mRNAs.
:::

---
# Controlled RNA Fragmentation & `kallisto` Effective Length $\tilde{\ell}_t$

Mature mRNAs span `300 nt` to `>100 kb`, whereas Illumina short-read flow cells cluster efficiently only on **`200–450 bp`** inserts. Fragmenting purified RNA creates the exact geometry modeled by `kallisto`:

:::matrix { cols="1.15fr 0.85fr" gap="26px" }
[[0,0]]
![Fragmentation Geometry and kallisto Effective Length Ratio](lecture_04_transcribing_the_message/images/fragmentation_effective_length.png){ width=98% center }

[[0,1]]
### Physical Origin of `eff_length`
- **Divalent-cation hydrolysis:** Heating enriched RNA at **$94^\circ\text{C}$ for `4–8 min`** with $\text{Mg}^{2+}$ or $\text{Zn}^{2+}$ randomly cleaves phosphodiester bonds into a tight Gaussian insert size ($\bar{L}\_{\text{frag}} \approx 200\text{ bp}$, $\sigma \approx 20\text{ bp}$ — the exact `-l 200 -s 20` flags in Part 4!).
- **Geometric effective length:** A fragment of length $\bar{L}\_{\text{frag}}$ can start only at positions $1, \dots, \ell_t - \bar{L}\_{\text{frag}} + 1$:
$$
\tilde{\ell}\_t = \max\bigl(0,\ \ell_t - \bar{L}\_{\text{frag}} + 1\bigr)
$$
- **Why length correction (`TPM`) exists:** At equal cellular molarity, `HSP104` (`2,727 bp`, $\tilde{\ell} = 2{,}528$) generates **`10×` more sequenced fragments** than `HSP12` (`~450 bp`, $\tilde{\ell} = 251$)!
- **Size-selection blind spot:** Post-prep SPRI clean-up drops fragments `< 200 bp` — **miRNAs (`22 nt`)** and small snRNAs vanish unless a dedicated small-RNA ligation kit is used.
:::

---
# Reverse Transcription (RT) & Random-Hexamer Priming

Illumina SBS DNA polymerases cannot read single-stranded RNA directly — every RNA fragment must first be reverse-transcribed into stable **double-stranded cDNA**:

:::matrix { cols="0.88fr 1.12fr" gap="28px" }
[[0,0]]
![3dmol](lecture_04_transcribing_the_message/structures/rt_4pqu.pdb){width=100% height=370px style=cartoon color=spectrum highlight="703,704,705,706,707,708,709,710,711,712,713,714,715,716,717,718,719,720,721,722,723,805,806,807,808,809,810,811,812,813,814,815,816,817,818,819,820,821,822" hlStyle=stick hlColor=element pocket="443,478,498:crimson:0.45" zoomTo=all spin=false bg=#f8fafc border-radius: 10px; border: 1px solid var(--border-color);}

*Interactive 3D: Reverse Transcriptase (PDB `4PQU`, 2.5 Å) gripping an **RNA:DNA hybrid** (sticks) with its **RNase H pocket** in crimson — mutated out in lab SuperScript IV (drag to rotate, scroll to zoom).*

[[0,1]]
### Enzymatic Chemistry of cDNA Synthesis
- **1st-strand synthesis (RNA $\to$ cDNA):** Engineered **M-MLV Reverse Transcriptase** (e.g., *SuperScript IV*, thermostable to $55^\circ\text{C}$ to melt GC hairpins, **RNase H⁻** mutated so it does not prematurely shred the RNA template) extends primers into a first-strand `RNA:DNA` hybrid.
- **Actinomycin D guard:** Added during 1st-strand RT to **block DNA-dependent DNA polymerase activity** of RT — preventing spurious hairpin fold-back 2nd-strand synthesis that destroys strand specificity!
- **Random Hexamers (`N₆`) vs. Oligo(dT) Priming:**
  - **Random hexamers (`4,096` 6-mer mix):** Anneal along the *entire* fragmented transcript body $\implies$ uniform 5'-to-3' coverage.
  - **Oligo(dT) RT priming:** Starts exclusively at the 3' poly-A tail (used in low-cost 3'-tag methods like QuantSeq and Lecture 5 single-cell 10x Chromium, losing internal splice junctions!).
:::

---

# Reading the 5' Hexamer Bias Wave in RNA-Seq QC

Almost every beginner panics when **FastQC** flags `"Per Base Sequence Content"` **RED (FAIL)** on the first `10–12 bp` of a bulk RNA-seq FASTQ file — yet this wave is a universal physical fingerprint of random-hexamer RT priming:

:::matrix { cols="1.15fr 0.85fr" gap="26px" }
[[0,0]]
![Random Hexamer Priming Per-Base Sequence Content Bias](lecture_04_transcribing_the_message/images/hexamer_priming_bias.png){ width=98% center }

[[0,1]]
### Why Positions 1–12 Oscillate (Hansen et al., 2010)
- **Not truly uniform random:** Although all `4⁶ = 4,096` hexamers are mixed equimolarly, **thermodynamic annealing kinetics ($\Delta G$)** and Reverse Transcriptase active-site contacts strongly favor specific 6-mer motifs (and flanking bases `7–12`).
- **Equilibrium recovery by base 13:** Past position 12, base frequencies lock cleanly onto the organism's true transcriptome GC content (*S. cerevisiae* $\approx 38\\%$ GC $\implies$ `A ≈ T ≈ 31%`, `G ≈ C ≈ 19%`).
- **Bioinformatics rule (do NOT blindly hard-trim!):**
  - These first `12 bp` are **real transcript sequence** (high Phred Q35!), not synthetic adapters.
  - Hard-trimming discards `15–25%` of useful sequence; instead, quantifiers like **`kallisto --bias`** and **`salmon --seqBias`** learn the empirical hexamer weights directly from the reads!
:::

---

# Preserving Transcript Direction: Stranded `dUTP` / `UNG` Library Prep

In yeast and human genomes, **`20–30%` of genes overlap** an antisense transcript or convergent 3'-UTR on the opposite strand. Standard unstranded cDNA erases which strand was originally transcribed — modern bulk RNA-seq preserves direction via **`dUTP` / `UNG` strand marking**:

:::static-diagram { width=96% center }
{
  "nodes": [
    { "id": "rna",  "label": "Fragmented mRNA\n5' ─────── 3'\n(Sense Strand)",  "x": 15,  "y": 35, "width": 165, "height": 68 },
    { "id": "s1",   "label": "1st-Strand cDNA\nRT + N₆ + ActD\n(Antisense dT)",  "x": 215, "y": 35, "width": 165, "height": 68, "style": "fill: #2563EB; color: #fff;" },
    { "id": "s2",   "label": "2nd-Strand cDNA\nRNase H + Pol I +\ndUTP (Sense U)", "x": 415, "y": 35, "width": 175, "height": 68, "style": "fill: #7C3AED; color: #fff;" },
    { "id": "lig",  "label": "End-Repair +\nForked Y-Adapter\nLigation",         "x": 625, "y": 35, "width": 160, "height": 68, "style": "fill: #0891B2; color: #fff;" },
    { "id": "ung",  "label": "UNG / UDG Digest\nDestroys dUTP\n2nd Strand!",     "x": 820, "y": 35, "width": 165, "height": 68, "style": "fill: #DC2626; color: #fff;" },
    { "id": "pcr",  "label": "PCR & Illumina SBS\nR1 = Antisense (RF)\nR2 = Sense", "x": 1020, "y": 35, "width": 175, "height": 68, "style": "fill: #16A34A; color: #fff;" }
  ],
  "links": [
    { "from": "rna", "to": "s1"  },
    { "from": "s1",  "to": "s2"  },
    { "from": "s2",  "to": "lig" },
    { "from": "lig", "to": "ung" },
    { "from": "ung", "to": "pcr" }
  ]
}
:::

:::matrix { cols="1fr 1fr" gap="28px" }
[[0,0]]
### How dUTP Marking Works (Illumina TruSeq Stranded)
1. **1st strand:** Synthesized with normal `dTTP` (antisense copy of mRNA) + Actinomycin D.
2. **2nd strand:** `RNase H` nicks the RNA template; *E. coli* DNA Pol I synthesizes the sense 2nd strand substituting **`dUTP` for `dTTP`**.
3. **Selective destruction:** After asymmetric Y-adapter ligation, **Uracil-DNA Glycosylase (`UNG`/`UDG`)** cleaves uracils, leaving only the 1st strand intact for PCR!

[[0,1]]
### Crucial Downstream Flag (`--rf-stranded`)
- Because **Read 1** primes off the 1st-strand antisense template, **`R1` maps reverse-complement** to the mRNA and **`R2` maps forward** (`RF` / `ISR` — *"Reverse-Forward"*).
- **Silent failure trap:** Passing `--fr-stranded` to `kallisto` on a TruSeq Stranded (`RF`) library discards `~98%` of true sense reads (`p_pseudoaligned` collapses from `85%` to `<3%`!) — always verify strand orientation (`RSeQC infer_experiment.py` or `salmon -l A`).
:::

---

# Post-Ligation PCR, SPRI Clean-Up & the Deduplication Paradox

After adapter ligation, **SPRI bead size selection** removes `~120 bp` adapter dimers (`PEG/NaCl` ratio `0.8×–1.0×`) and `10–15` PCR cycles generate nanomolar library mass — creating the single sharpest analytical contrast between **Lecture 3 WES** and **Lecture 4 Bulk RNA-Seq**:

:::matrix { cols="1.15fr 0.85fr" gap="26px" }
[[0,0]]
![Bulk RNA-Seq Natural Duplicate Collisions on SSA1](lecture_04_transcribing_the_message/images/natural_duplicates_saturation.png){ width=98% center }

[[0,1]]
### Why You Do NOT Run `samtools markdup` on Bulk RNA-Seq!
- **Lecture 3 WES (`100×` genome):** Identical 5' coordinates almost always mean PCR copies (`FLAG 0x400`) $\implies$ **MUST deduplicate**.
- **Lecture 4 Bulk RNA-Seq (`SSA1` = `310,000` reads across `1,730` valid starts):** By occupancy physics,
$$
U_{\text{coord}}(K) = M\left[1 - \left(1 - \frac{1}{M}\right)^K\right]
$$
  even **zero-PCR** libraries saturate at `1,730` single-end starts (`179×` loss!) and `68,416` paired-end slots (`4.5×` loss!).
- **Consequence:** Naive coordinate deduplication truncates `SSA1` & `HSP104` to a flat ceiling, **erasing true heat-shock fold changes**! Only **UMI-tagged RNA-seq** (e.g., Lexogen/10x) can safely deduplicate expression counts.
:::

---

# Interactive Lab — RNA Prep, RIN 3'-Bias & Natural Duplicates

<div style="float: right; width: 65%; margin: 4px 0 12px 26px;">
<iframe src="lecture_04_transcribing_the_message/demo/rna_prep_bias_lab.html" title="Interactive Bulk RNA-Seq Prep, RIN 3-Prime Bias, and Natural Duplicate Paradox Lab" style="width: 100%; height: 520px; border: 1px solid var(--border-color); border-radius: 10px; background: var(--secondary-bg); display: block;"></iframe>
</div>

### Guided Exploration
- **Tab 1 (RIN Degradation & Effective Length):**
  - Click **FFPE (`RIN 3.0`)** under **Poly-A** and watch the `28S`/`18S` Bioanalyzer peaks collapse into a smear while gene-body coverage spikes **`19×`** toward the 3' tail.
  - Toggle **rRNA Depletion** at the same `RIN 3.0` to see flat coverage restored.
  - Drag **Transcript Length** down toward **`350 bp`** (`HSP12`) and increase **Fragment Mean** to `350 bp` to watch `eff_length` approach zero!
- **Tab 2 (Deduplication Paradox):**
  - Compare **`YDR130C` (`320` reads)** (barely affected) against **`SSA1` (`310,000` reads, true `6.0×` induction)**: watch **Single-End `markdup`** collapse the `6.0×` biological surge down to **`1.00×`**, and **Paired-End `markdup`** crush it to **`1.88×`**!

<button class="demo-btn" onclick="window.open('lecture_04_transcribing_the_message/demo/rna_prep_bias_lab.html', '_blank')">Open Fullscreen ↗</button>

<div style="clear: both;"></div>

---

# Sequencing Bulk cDNA: Paired-End vs. Single-End Throughput

Because bulk RNA-seq profiles **thousands of transcripts simultaneously** across multiple replicates, libraries are barcoded with dual indices (preventing Lecture 1 index hopping!) and multiplexed `16–24` per flow cell:

:::matrix { cols="0.88fr 1.12fr" gap="28px" }
[[0,0]]
![Illumina NextSeq 500 Benchtop Sequencing Instrument](lecture_04_transcribing_the_message/images/wiki_nextseq_500.jpg){ width=94% center }
*Illumina NextSeq 500 benchtop sequencer (`~400 M` reads/high-output run $\implies$ 16–20 bulk RNA-seq samples at `20–25 M` reads each). Credit: Konrad Förstner, CC BY 2.0 (Wikimedia Commons).*

[[0,1]]
### Choosing Read Geometry & Depth Per Sample
- **Single-End (`1×50–75 bp`, `15–25 M` reads/sample):**
  - Ideal for **gene-level differential expression** in compact, intron-poor genomes like *S. cerevisiae* (`GSE135568`: `19.1–23.1 M` reads/sample, ~1 transcript/gene).
  - Limitation: `kallisto --single` cannot measure fragment lengths directly — you must supply `-l 200 -s 20` from Bioanalyzer QC!
- **Paired-End (`2×100–150 bp`, `40–100 M` reads/sample):**
  - Essential for **human alternative splicing & isoform EM** (~4 isoforms/gene, bridging distant exons), **gene fusions** in oncology, and *de novo* transcriptome assembly (`Trinity`).
  - Directly estimates empirical $\bar{L}\_{\text{frag}}$ and $\sigma$ inside `kallisto quant` with zero manual flags!
- **Diminishing depth returns:** Beyond `~20–30 M` reads for gene-level DE, `>90%` of expressed genes already sit above the Poisson noise floor (`μ > 1/α`).
:::

---

# Fixed Sequencing Budget, Compositional Sampling & ERCC Spike-Ins

A bulk RNA-seq sequencer does **NOT** count absolute mRNA molecules per cell — it draws a **fixed finite budget** ($N \approx 20\text{ M}$ reads) from an unknown cellular mRNA pool (a **compositional simplex**):

:::matrix { cols="1fr 1fr" gap="28px" }
[[0,0]]
### Why Total-Sum CPM Fails (`GSE135568` `HS_1` Paradox)
- Suppose heat shock blasts chaperone mRNAs (`SSA1 ~ 310k`, `HSP82 ~ 180k`, `HSP104 ~ 100k`, `HSP12 ~ 41k`) while repressing ribosomal protein transcripts:
  - The total pool of sequenced reads stays fixed at `~21 M`!
  - Even unchanged housekeeping genes get a **smaller fraction** of the pie, appearing falsely down-regulated under naive CPM.
- **Computational fix (Part 3):** DESeq2's **Median-of-Ratios** size factor $s_j$ stays immune as long as **`>50%` of genes are genuinely unchanged** — explaining why `HS_1` has fewer raw reads (`21.1 M < WT_2 22.9 M`) yet a **larger** size factor (`1.142 > 0.937`)!

[[0,1]]
### When Computation Fails: Wet-Lab ERCC Spike-Ins
- **Global transcriptional shifts break Median-of-Ratios:** Oncogenic **MYC overexpression** amplifies `>70%` of all cellular mRNAs by `2–3×` per cell, and RNA Pol II inhibitors collapse the entire transcriptome globally.
- Because `>50%` of genes shift together, **no purely computational normalizer can distinguish a global `2.5×` surge from `1.0×`**!
- **Physical anchor (NIST ERCC Mixes):** Adding a calibrated cocktail of **92 synthetic bacterial-like poly-A RNAs** (spanning $10^6$-fold concentration) **proportional to cell count** before lysis creates an invariant ruler (`True FC = 1.0×`) that recovers absolute molecules-per-cell!
:::

---
# Experimental Design: Biological Replicates vs. Sequencing Depth

Practice 4 Homework Task 5 (Q5) asks you to distinguish **technical noise** from **biological variance**. That exact physical decomposition governs where every dollar of a sequencing budget should go:

:::matrix { cols="50/50" gap="26px" }
[[0,0]]
![Biological Replicates Beat Sequencing Depth at Fixed Read Budget](lecture_04_transcribing_the_message/images/replicates_vs_depth_power.png){ width=98% center }

[[0,1]]
### Technical vs. Biological Variance Law
- **Technical replicates** (re-sequencing the same cDNA tube): only shot noise varies ($\operatorname{Var} = \mu$, Poisson).
- **Biological replicates** (independent yeast flasks / mice / patients): promoter bursts, growth phase, and micro-environments add **biological overdispersion $\alpha$** ($\operatorname{Var} = \mu + \alpha\mu^2$, Negative Binomial).
- **Wald standard error of $\log_2\text{FC}$** across $n$ replicates/group:
$$
\operatorname{SE}(\log_2\text{FC}) = \frac{1}{\ln 2}\sqrt{\frac{2}{n}\left(\frac{1}{\mu} + \alpha\right)}
$$
- **Design rule (Liu et al., 2014):** Once $\mu > 1/\alpha$ (`~70` reads in yeast where $\alpha = 0.014$), deeper sequencing hits an **infinite-depth ceiling** (`1/μ → 0`, only `α/n` remains!). Spending the same `240 M` reads on **`n = 6 @ 20 M` (`85%` power)** crushes **`n = 3 @ 40 M` (`58%` power)** — and sharpens Part 3's Cox–Reid dispersion fit!
:::

---

# Batch Effects, Randomization & Avoiding Confounded Designs

Even with `n = 6` biological replicates and `RIN = 9.5`, one wet-lab scheduling mistake can permanently ruin an entire RNA-seq experiment before a single line of Python runs:

:::matrix { cols="1fr 1fr" gap="28px" }
[[0,0]]
### Physical Sources of Technical Batch Effects
- **RNA extraction day & lysis buffers:** Small shifts in extraction efficiency or ambient RNase exposure tilt `RIN` and GC curves.
- **Library prep kit lot & thermal cycler:** Different PCR master-mix lots or cycler block positions alter GC amplification and fragment size $\bar{L}\_{\text{frag}}$.
- **Flow-cell lane & technician:** Multiplexing differences and cluster density affect error profiles and read depth.
- **Deadly Confounded Design:**
  - Preparing all `WT` libraries on **Monday (Batch A)** and all `HeatShock` libraries on **Tuesday (Batch B)** makes `batch` **100% collinear** with `condition` — design matrix $\mathbf{X}$ becomes **rank-deficient**, and *no algorithm on Earth* can separate biology from Tuesday's reagent lot!

[[0,1]]
### Statistical Remedies Built Into Wet-Lab Design
- **Balanced randomization (blocking):** Process **equal numbers of `WT` and `HeatShock` samples together** in every extraction batch, 96-well plate column, and sequencing lane!
- **Multi-factor GLM adjustment (`PyDESeq2`):** With balanced batches, include batch directly as a nuisance covariate:
```python
dds = DeseqDataSet(
    counts=counts_df.T, metadata=meta_df,
    design="~ batch + condition"
)
```
- **Diagnostic PCA audit:** Before trusting any volcano plot, project variance-stabilized counts onto **PC1 vs. PC2** — samples must cluster by **biological condition** (`WT` vs. `HS`), *not* by extraction date or technician!
:::

---

# Beyond Short-Read cDNA: Full-Length Iso-Seq & ONT Direct RNA

Short-read Illumina bulk RNA-seq dominates quantitative differential expression (`~20 M` reads at lowest cost), but **fragmentation + RT + PCR** erase long-range exon connectivity and native RNA chemistry. Two third-generation modalities fill that gap:

:::matrix { .cards cols="1fr 1fr" gap="26px" }
[[0,0]]{ .purple }
### PacBio Iso-Seq (Full-Length HiFi cDNA)
- **Skips fragmentation completely:** Synthesizes full-length cDNA (`1–10 kb`, switching template at the 5' cap) and sequences circular consensus **HiFi reads (`Q30+`)** from 5' cap to 3' poly-A tail in one unbroken molecule.
- **Unique superpower:** Resolves complex distant **alternative splicing combinations** and novel isoforms with **zero `kallisto` EM ambiguity**!
- **Trade-off:** Lower read count per dollar (`~5–10 M` reads/SMRT Cell) $\implies$ ideal for **isoform catalog discovery**, paired with short-read bulk RNA-seq for high-$n$ quantification.

[[0,1]]{ .green }
### Oxford Nanopore Direct RNA-Seq (Zero RT, Zero PCR!)
- **Threads native single-stranded mRNA** directly through a protein nanopore (`3' → 5'`) via a motor helicase — **zero Reverse Transcription and zero PCR amplification**!
- **Unique superpower:** Preserves **native epitranscriptomic base modifications** (`m⁶A`, pseudouridine `Ψ`, inosine) and directly measures **exact poly(A) tail length** on every individual transcript from the raw ionic squiggle!
- **Trade-off:** Requires higher input RNA (`~500 ng` poly-A RNA) and lower raw throughput than Illumina NovaSeq for routine `n = 12` clinical DE screens.
:::

> **Course synergy:** Use **Illumina bulk RNA-seq** (high count depth + high replicate $n$) for differential gene expression (`PyDESeq2`), and **long-read Iso-Seq / Direct RNA** when isoform phase, poly(A) length, or native RNA modifications are the scientific question!

---

# Interactive Lab — RNA-Seq Power Planner & ERCC Spike-In Lab

<div style="float: right; width: 65%; margin: 4px 0 12px 26px;">
<iframe src="lecture_04_transcribing_the_message/demo/rnaseq_design_budget_lab.html" title="Interactive Bulk RNA-Seq Experimental Power Planner and Compositional ERCC Spike-In Lab" style="width: 100%; height: 520px; border: 1px solid var(--border-color); border-radius: 10px; background: var(--secondary-bg); display: block;"></iframe>
</div>

### Guided Exploration
- **Tab 1 (Biological Replicates vs. Depth):**
  - Click **Yeast `GSE135568` (`n=3, 20M`)**, then click **Deep Low-$n$ (`n=3, 80M`, `480 M` reads!)** — notice mid-gene power rises only from `40.5%` to `69.3%` while **biological variance accounts for `82%` of total noise**!
  - Now click **Well-Replicated (`n=8, 20M`, `320 M` reads — 33% *cheaper*!)**: power rockets to **`95.5%`**!
  - Try **Human Clinical (`α = 0.08`)** to see why patient studies require large $n$.
- **Tab 2 (Compositional Pool vs. ERCC Spike-Ins):**
  - Start on **Yeast Heat Shock (`GSE135568`)**: **CPM** suffers **`-0.42 L2FC`** bias, while **DESeq2 Median-of-Ratios** nails `0.00` error!
  - Click **Global *MYC* Amplification (`2.5×` across 75% of genes)**: now **even Median-of-Ratios fails by `-1.32 L2FC`**, and **only wet-lab ERCC spike-ins** recover the true `+1.32` surge!

<button class="demo-btn" onclick="window.open('lecture_04_transcribing_the_message/demo/rnaseq_design_budget_lab.html', '_blank')">Open Fullscreen ↗</button>

<div style="clear: both;"></div>

---
# Practice 4 Case Study: *S. cerevisiae* Heat Shock (`GSE135568`)

Everything in Parts 3 and 4 runs on a real **NCBI GEO bulk RNA-seq dataset (`GSE135568`)** — tracing its physical design explains every number you will observe in the count matrix and `PyDESeq2` output:

:::matrix { cols="0.80fr 1.20fr" gap="28px" }
[[0,0]]
![Budding Yeast Saccharomyces cerevisiae Under DIC Microscopy](lecture_04_transcribing_the_message/images/wiki_yeast_dic.jpg){ width=84% center }

*Saccharomyces cerevisiae budding cells (DIC microscopy). Credit: Masur, Public Domain (Wikimedia Commons).*

[[0,1]]
### Physical Provenance of `GSE135568`
- **Experimental perturbation:** Independent wild-type yeast cultures grown at **30 °C (Control, `WT_1..3`)** vs. acute **39 °C heat shock for 20 min (`HS_1..3`)** — 3 + 3 **biological replicates** (separate flasks, `α ≈ 0.0137` $\implies$ `12%` culture-to-culture CV!).
- **Wet-lab assay:** Poly-A selected stranded Illumina bulk RNA-seq generating **`19.1–23.1 M` reads/sample** across **`7,126` yeast ORFs** (`593` silent/zero across all 6 samples).
- **Why yeast is an ideal benchmark:** Compact intron-poor genome (`~5%` of genes have introns, **`1 transcript ≈ 1 gene`**) $\implies$ clean gene-level quantification without human's `~4 isoforms/gene` `tximport` complexity.
- **Signature stress biology:** Hsf1 & Msn2/4 rapidly repress ribosomal synthesis while blasting heat-shock chaperones (`HSP12` **`560×`**, `SSA4` **`89×`**, `HSP104` **`11×`**, `SSA1` **`6×`** up to **`310k` reads/sample**!) — creating the exact compositional shift and `HS_1` size-factor reversal solved in Part 3!
:::

---
# Bulk RNA-Seq Assay & Library Protocol Comparison Matrix

Choosing the right transcriptomic instrument depends on RNA integrity (`RIN`), organism biology, budget, and whether you need gene counts, splice isoforms, or native RNA modifications:

:::matrix {cols="1fr"}
[[0,0]]
| RNA-Seq Protocol | Input Quality (`RIN`) | Stranded | Splicing & Isoforms | Depth Needed (Gene DE) | Cost / Sample | Best Scientific Use Case |
| :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| **Poly-A Short-Read (TruSeq)** | High (`RIN ≥ 7`) | Yes (`dUTP/UNG`) | Good (with PE `50M+`) | **`15–25 M`** | **Low (`$150–250`)** | Eukaryotic coding-gene DE (`GSE135568`), routine biology |
| **rRNA-Depleted Total RNA** | **Any (`RIN 2–10`)** | Yes (`dUTP/UNG`) | Good + **nascent introns** | `40–60 M` | Medium (`$250–400`) | **FFPE clinical biopsies**, bacteria, lncRNAs, histones |
| **3'-Tag RNA-Seq (QuantSeq)** | Moderate (`RIN ≥ 4`) | Yes (3'-end only) | **None** (3' UTR only) | **`3–5 M`** | **Very Low (`$50–90`)** | High-throughput screening (`100s` of conditions/doses) |
| **UMI Bulk RNA-Seq** | High–Mod | Yes | Good | `15–30 M` | Medium | Ultra-low-input bulk RNA requiring true PCR deduplication |
| **PacBio Iso-Seq (HiFi)** | High (`RIN ≥ 8`) | Yes | **Full-length exact** | `2–5 M` FLNC reads | High | Novel isoform discovery & complex alternative splicing |
| **ONT Direct RNA-Seq** | High (`RIN ≥ 8`) | Native (`3'→5'`) | **Full-length + `m⁶A`** | `1–4 M` reads | High | Native RNA modifications (`m⁶A`/`Ψ`) & exact poly(A) tails |
:::

> **Looking ahead to Lecture 5:** Bulk RNA-seq averages expression across millions of lysed cells — hiding rare cell types and transcriptional heterogeneity until we encapsulate single cells inside **droplet microfluidics (10x Chromium)**!

---
# Artifact-to-Algorithm Traceability Map (Part 2 $\to$ Part 3 & 4)

Every algorithmic formula and QC safeguard you implement in Parts 3 and 4 exists to invert or control a specific wet-lab phenomenon introduced in Part 2:

:::matrix {cols="1fr"}
[[0,0]]{.dense}
| Part 2 Wet-Lab Mechanism | Physical Signature in FASTQ / Counts | Exact Part 3 Algorithm & Part 4 Tool Response |
| :--- | :--- | :--- |
| **`82%` rRNA mass in raw total RNA** | Unenriched reads fail to match cDNA index | **Poly-A / Ribo-depletion** + `kallisto` **`p_pseudoaligned` (`70–90%` vs. `<50%` alarm)** |
| **RNase hydrolysis (`RIN < 6` FFPE)** | Exponential 3' pileup under Poly-A capture | Switch to **rRNA depletion**; audit gene-body coverage & match `RIN` across groups |
| **$\text{Mg}^{2+}$ fragmentation (`~200 bp`)** | Longer mRNAs yield more fragments per copy | **`eff_length`** $\tilde{\ell}\_t = \ell_t - \bar{L}\_{\text{frag}} + 1$ in `kallisto` EM, `--single -l 200 -s 20`, & `TPM` |
| **Random-hexamer (`N₆`) RT priming** | Jagged A/C/G/T wave across read positions `1–12` | **Do NOT hard-trim**; model sequence bias via `kallisto --bias` / `salmon --seqBias` |
| **dUTP / UNG strand marking** | `R1` antisense, `R2` sense (`RF` library) | Pass matching strand flag (`--rf-stranded`); mismatch drops `p_pseudoaligned < 5%` |
| **High-expression start collisions (`SSA1`)** | `310k` reads across `1,730` starts (`160×`/base) | **Never run `samtools markdup`** without UMIs; feed raw `est_counts` into `PyDESeq2` |
| **Fixed `20 M` budget + chaperone surge** | Unchanged genes shrink in CPM (`HS_1` paradox) | **DESeq2 Median-of-Ratios** size factor $s_j$ (or **ERCC spike-ins** for global *MYC* shifts!) |
| **Independent flasks (`WT_1..3`, `HS_1..3`)** | Variance scales quadratically ($\mu + \alpha\mu^2$) | **Gamma–Poisson NB GLM** + **Cox–Reid EB MAP shrinkage** + **`n` biological replicates** |
| **Extraction day / lane batch variation** | Sample clustering by date instead of biology | **Balanced randomization** + **`design="~ batch + condition"`** + Cook's outlier guard |
:::

---

# Summary & Bridge to Part 3 (Underlying Algorithms)

:::matrix { .summary cols="1fr 1fr 1fr" gap="20px" }
[[0,0]]{ .purple }
### Enrichment & Geometry
#### RNA $\to$ Fragments
- Raw RNA is `82%` rRNA, `1–5%` mRNA
- **Poly-A** (`93%` exonic) vs. **Ribo-Dep** (FFPE/lncRNA)
- `RIN < 6` $\implies$ exponential **3' bias**
- $\text{Mg}^{2+}$ fragmentation $\implies \bar{L}\_{\text{frag}} \approx 200\text{ bp}$
- Creates `kallisto` **`eff_length` $\tilde{\ell}\_t$**

[[0,1]]{ .orange }
### cDNA Chemistry & Biases
#### RT, Strand & PCR
- **RT + ActD** converts RNA $\to$ ds-cDNA
- **Random hexamers (`N₆`)** $\implies$ normal `1–12 bp` FastQC wave
- **dUTP / UNG** locks `RF` strandedness
- **Deduplication paradox:** `SSA1` (`310k` reads) collides naturally — **no `markdup`** without UMIs!

[[0,2]]{ .green }
### Design & Provenance
#### Power, Simplex & `GSE135568`
- Fixed `20 M` budget $\implies$ compositional simplex (`HS_1` paradox $\to$ `MoR` / **ERCC**)
- $\text{SE}^2 \propto \frac{1}{n}(1/\mu + \alpha)$ $\implies$ **replicates beat depth**
- Randomize batches (`~ batch + condition`)
- **`GSE135568`:** yeast `30°C` vs. `39°C`, `n = 3+3`, `α ≈ 0.014`
:::

> **Bridge to Part 3 (Underlying Algorithms):** Now that we know exactly how `GSE135568`'s `~20 M` stranded cDNA reads per yeast flask were physically generated — and why their counts carry effective-length scaling, compositional simplex coupling, and biological overdispersion — Part 3 derives the exact statistical engine (**colored transcriptome de Bruijn graphs & EM**, **Median-of-Ratios offsets**, **Negative Binomial GLMs**, **Cox–Reid Empirical Bayes shrinkage**, and **Benjamini–Hochberg FDR**) that turns them into calibrated differential expression calls!
