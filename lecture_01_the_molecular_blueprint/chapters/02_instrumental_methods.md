:::titlepage
[[top]]
Part 2

[[title]]
Instrumental Methods

[[subcaption]]
Sanger · Library Prep · Illumina SBS · Nanopore · PacBio HiFi · Phred & FASTQ
:::

---

# Curriculum & Physical-to-Digital Roadmap

Every algorithm in Part 3 (`fastp`, canonical $k$-mers, Bloom `-m 2`, MinHash) exists to decode — or correct — a **physical instrument mechanism**:

:::static-diagram { width=96% center }
{
  "nodes": [
    { "id": "dna",   "label": "Extracted DNA\n(or Viral RNA → cDNA)",  "x": 20,  "y": 65,  "width": 175, "height": 62 },
    { "id": "lib",   "label": "Library Prep\nShear + Y-Adapters",      "x": 235, "y": 65,  "width": 175, "height": 62, "style": "fill: #9C27B0; color: #fff;" },
    { "id": "phys",  "label": "Sequencing Physics\nSBS · Nanopore · ZMW", "x": 450, "y": 65, "width": 190, "height": 62, "style": "fill: #2196F3; color: #fff;" },
    { "id": "raw",   "label": "Raw Signal Files\nBCL · POD5 · uBAM",   "x": 680, "y": 65,  "width": 175, "height": 62, "style": "fill: #FF9800; color: #fff;" },
    { "id": "call",  "label": "Basecaller + Phred\nQ = −10 log10 P_err","x": 895, "y": 65, "width": 185, "height": 62, "style": "fill: #4CAF50; color: #fff;" },
    { "id": "fastq", "label": "FASTQ / FASTA\nPaired _1 & _2 Reads",   "x": 680, "y": 205, "width": 175, "height": 62, "style": "fill: #2196F3; color: #fff;" },
    { "id": "sra",   "label": "NCBI SRA Spots\nfasterq-dump + SeqIO",  "x": 450, "y": 205, "width": 190, "height": 62, "style": "fill: #9C27B0; color: #fff;" },
    { "id": "p3",    "label": "Part 3 Algorithms\nfastp · k-mers · mash","x": 235, "y": 205,"width": 175, "height": 62, "style": "fill: #4CAF50; color: #fff;" }
  ],
  "links": [
    { "from": "dna",   "to": "lib" },
    { "from": "lib",   "to": "phys" },
    { "from": "phys",  "to": "raw" },
    { "from": "raw",   "to": "call" },
    { "from": "call",  "to": "fastq" },
    { "from": "fastq", "to": "sra" },
    { "from": "sra",   "to": "p3" }
  ]
}
:::

:::matrix { .cards cols="1fr 1fr" gap="28px" margin-top: 10px; }
[[0,0]]{ .blue }
### Second-Generation Short Reads (Illumina SBS)
- Fragmentation + Y-adapters $\to$ paired-end reads (`100–300 bp`), random strand orientation, and $I < L$ adapter read-through.
- Clonal clusters amplify fluorescence $\sim 1{,}000\times$, while **cycle phasing** and **2-color dark `G`** explain 3'-end decay and poly-G tails.

[[0,1]]{ .green }
### Third-Generation Single Molecules & Data Formats
- **Oxford Nanopore** reads native ssDNA/RNA via ionic current squiggles (`POD5`); **PacBio HiFi** uses ZMW multi-pass circular consensus.
- Basecallers turn physical signals into calibrated **Phred+33** `FASTQ` streams archived as **NCBI SRA** spots (`fasterq-dump`).
:::

---
# Historical Anchor: Sanger Chain-Termination Sequencing

Before massively parallel NGS, Frederick Sanger's 1977 **dideoxy chain-termination** method sequenced the first bacterial genomes and the Human Genome Project (`~1990–2003`).

![Sanger Fluorescent Capillary Chromatogram](lecture_01_the_molecular_blueprint/images/wiki_sanger_chromatogram.png){width=77 center}
<p style="font-size: 0.72em; color: var(--muted-color, #64748b); margin-top: 4px;"><em>Image: Sanger sequencing chromatogram — Loris (Public Domain, Wikimedia Commons).</em></p>

:::matrix { cols="1.1fr 1fr" gap="30px" margin-top: 10px; }
[[0,0]]
### Chain-Termination Physics
- DNA polymerase extends a primer in the presence of normal `dNTPs` plus a small fraction of **dye-labeled $2',3'$-dideoxynucleotides (`ddNTPs`)**.
- Missing the $3'\text{-OH}$ group, incorporating a `ddNTP` **permanently halts** strand elongation — creating a ladder of fragments ending at every base position.
- **Capillary electrophoresis** separates fragments by exact 1-nt length; a laser reads the terminal dye color as each peak exits.

[[0,1]]
### Legacy Alive in Lecture 1
- **`.abi` trace files**: raw 4-channel chromatograms remain standard for plasmid verification and are parsed directly by `Bio.SeqIO` (Part 4).
- **Origin of Phred ($Q$)**: Ewing & Green (1998) invented **Phred quality scores** to quantify peak spacing and signal-to-noise ratio (SNR) on Sanger traces (note the noisy yellow 5' primer zone above!).
- **The Throughput Wall**: high accuracy (`~99.99%`) and `~800–1{,}000 bp` reads, but capped at `96` capillaries/run ($\sim 100\text{ kb/hr}$ — $10^6\times$ too slow for population genomics).
:::

---
# Shotgun DNA Library Preparation & Paired-End Geometry


:::matrix { cols="1.12fr 1fr" gap="28px" margin-top: 8px; }
[[0,0]]

Because short-read instruments cannot read intact megabase chromosomes, **shotgun library prep** converts whole genomic DNA into flow-cell-ready fragments of insert length $I$.
![Paired-End Library Construct and Insert Regimes](lecture_01_the_molecular_blueprint/images/library_prep_construct.png){width=69 center}
![Shotgun Insert Size Distribution and Strand/PCR Artifacts](lecture_01_the_molecular_blueprint/images/shotgun_insert_distribution.png){width=69 center}
[[0,1]]
### Four Universal Library Steps
1. **Fragmentation**: acoustic shearing or enzymatic tagmentation cuts DNA into random overlapping inserts ($I \approx 200\text{–}500\text{ bp}$).
2. **End Repair & A-Tailing**: blunt ends receive a $3'\text{-A}$ overhang for TA ligation.
3. **Y-Shaped Adapters**: attach flow-cell anchors (`P5`/`P7`), sample indexes (`i5`/`i7`), and primer sites (`Rd1`/`Rd2`).
4. **Optional PCR**: amplifies low-input DNA (`4–12` cycles) $\implies$ **clonal PCR duplicates**.

### Direct Downstream Consequences
- **50/50 Random Strand Sampling**: symmetric adapter ligation $\implies$ Part 3 **must** use **canonical $k$-mers**.
- **Three Paired-End Regimes** (read length $L$):
  - $I > 2L$: gapped pair; $L < I < 2L$: overlapping center (error-corrects).
  - **$I < L$**: Read 1 & Read 2 punch into opposite adapters $\implies$ stripped de novo by `fastp`!
- **RNA Virus Note**: ssRNA genomes (e.g., *Ebola* in Practice 1 HW) first undergo reverse transcription (`RNA → ds-cDNA`) *(poly-A mRNA-seq in Lecture 4)*.
:::

---

# Illumina Hardware & Clonal Cluster Generation ("Spots")

A single fluorescent dye emits too few photons to image reliably against glass background noise — so Illumina amplifies each library molecule into a localized **clonal cluster**.

:::matrix { cols="1.05fr 1fr" gap="26px" }
[[0,0]]
<div style="display:flex; gap:10px; align-items:center; justify-content:center; margin-bottom:6px;">
  <img src="lecture_01_the_molecular_blueprint/images/wiki_illumina_miseq.jpg" alt="Illumina MiSeq benchtop sequencer" style="height:220px; width:auto; border-radius:8px; border:1px solid var(--border-color);">
  <img src="lecture_01_the_molecular_blueprint/images/wiki_illumina_novaseq_flowcell.jpg" alt="Illumina NovaSeq 6000 S4 patterned flow cell" style="height:220px; width:auto; border-radius:8px; border:1px solid var(--border-color);">
</div>
<p style="font-size:0.72em; color:var(--muted-color, #64748b); margin:0 0 8px 0;"><em>Left: Illumina MiSeq benchtop (4-color; Konrad Förstner, CC0). Right: NovaSeq 6000 S4 4-lane patterned flow cell showing nanowell diffraction (Cirosantilli2, CC BY-SA 4.0, Wikimedia Commons).</em></p>

- **One Cluster = One NCBI SRA "Spot"**: every physical clonal cluster on the flow cell yields one read pair (`_1` and `_2`) stored as one indexed **spot** in the Sequence Read Archive!

[[0,1]]
### Amplifying 1 Molecule $\to$ ~1,000 Copies
1. **Surface Capture**: denatured ssDNA fragments hybridize via `P5`/`P7` tails onto a dense lawn of complementary oligos covalently grafted to the glass flow cell.
2. **Bridge Amplification (MiSeq / Random Lawn)**: bound strands bend over to prime adjacent oligos; repeated isothermal denaturation & extension grow a tight `~1 µm` clonal colony of $\sim 1{,}000$ identical strands (`~1,000×` optical SNR).
3. **Exclusion Amplification — ExAmp (NovaSeq Patterned Flow Cell)**: ordered silicon nanowells (`~300 nm` pitch) seed rapidly so the first molecule excludes competitors, packing billions of non-overlapping clusters per lane.
4. **Physical Artifacts**: adjacent nanowell re-seeding causes **optical/patterned duplicates** and free adapters can trigger **index hopping** across multiplexed samples.
:::

---

# Illumina Sequencing-by-Synthesis (SBS) & Paired-End Readout

Once reverse strands are cleaved away, all $\sim 1{,}000$ forward templates inside every cluster are sequenced **in lockstep, one nucleotide per chemical cycle**:

:::static-diagram { width=94% center }
{
  "nodes": [
    { "id": "s0", "label": "0. Anneal Rd1 Primer\nAll ~1,000 clonal\nstrands synchronized", "x": 15,  "y": 40, "width": 175, "height": 74 },
    { "id": "s1", "label": "1. Incorporate dNTP\n3'-O-azidomethyl block\n+ fluorescent dye",     "x": 225, "y": 40, "width": 185, "height": 74, "style": "fill: #2196F3; color: #fff;" },
    { "id": "s2", "label": "2. Wash & Laser Scan\nCamera captures bright\ncolor of every cluster","x": 445, "y": 40, "width": 190, "height": 74, "style": "fill: #4CAF50; color: #fff;" },
    { "id": "s3", "label": "3. Chemical Cleavage\nTCEP strips dye AND\nrestores free 3'-OH",   "x": 670, "y": 40, "width": 185, "height": 74, "style": "fill: #FF9800; color: #fff;" },
    { "id": "s4", "label": "4. Repeat L Cycles\nRead 1 (5'→3'), then\nturnaround for Read 2",  "x": 890, "y": 40, "width": 185, "height": 74, "style": "fill: #9C27B0; color: #fff;" }
  ],
  "links": [
    { "from": "s0", "to": "s1" },
    { "from": "s1", "to": "s2" },
    { "from": "s2", "to": "s3" },
    { "from": "s3", "to": "s4" }
  ]
}
:::

:::matrix { cols="1fr 1fr" gap="30px" margin-top: 12px; }
[[0,0]]
### Why Reversible Terminators Win
- Unlike Sanger's permanent `ddNTP` block, Illumina uses a chemically **reversible $3'$-O-azidomethyl blocker** (`3'-O-N3`).
- Polymerase adds **strictly one base** per cycle (even across long homopolymers like `AAAAAAA`!), preventing homopolymer run-length errors.
- Adding reducing agent (`TCEP`) cleaves both the fluorophore and the $3'$-block in one step, regenerating a live $3'\text{-OH}$ for cycle $t+1$.

[[0,1]]
### Paired-End Turnaround (`_1` & `_2` Files)
- After $L$ cycles of **Read 1** (plus index reads `i7`/`i5`), the synthesized strand is washed off.
- The cluster performs one **paired-end turnaround** bridge step, cleaving the original `P5`-tethered forward strands and keeping the `P7`-tethered reverse strands.
- **Read 2** sequences $L$ cycles from the opposite end — writing strictly **synchronized mate records** at line index $N$ of `*_1.fastq` and `*_2.fastq`.
- If $I < L$, polymerase reads right across the short insert into the far adapter — the exact artifact stripped by `fastp` overlap detection!
:::

---
# Illumina Optical Physics: Phasing Decay & 2-Color Poly-G Tails

Two subtle imperfections in SBS chemistry and optics directly explain the **two most famous Illumina FASTQ artifacts** cleaned by `fastp`:

:::matrix { cols="40/60" gap="28px" margin-top: 8px; }
[[0,0]]
![Illumina Cycle Phasing and 3'-End Phred Decay](lecture_01_the_molecular_blueprint/images/illumina_phasing_decay.png){width=93 center}
![2-Color SBS Optical Plane and NovaSeq Poly-G Tails](lecture_01_the_molecular_blueprint/images/illumina_2color_polyg.png){width=93 center}

[[0,1]]
### 1. Cycle Phasing & Pre-Phasing $\to$ 3'-End Decay
- **Phasing ($p_{\text{ph}} \approx 0.1\text{–}0.3\\%$/cycle)**: incomplete $3'$-block cleavage leaves a strand **lagging** at position $t-1$.
- **Pre-phasing ($p_{\text{pre}} \approx 0.05\text{–}0.2\\%$/cycle)**: an unblocked `dNTP` lets polymerase jump **ahead** to position $t+1$.
- In-phase cluster signal decays exponentially across cycles:
  $$f_{\text{sync}}(t) \approx \bigl(1 - p_{\text{ph}} - p_{\text{pre}}\bigr)^t$$
- Cumulative crosstalk crushes $3'$ optical SNR $\implies$ `fastp --cut_right` trims the 3' tail!

### 2. 4-Color vs. 2-Color Optics $\to$ NovaSeq Poly-G
- **4-Color SBS (MiSeq / HiSeq)**: 4 distinct dyes (`A, C, T, G`), 4 images/cycle; a dead or past-insert cluster gives `(0,0,0,0)` $\to$ low-Q **`N`**.
- **2-Color SBS (NextSeq / NovaSeq)**: doubles scan speed using only **Red + Green** channels:
  - `A` = Red + Green · `C` = Red · `T` = Green · **`G` = DARK (no dye!)**
- **The Trap**: when a short template ends early or stops extending, zero fluorescence lands on **`G` at `(0,0)`**, emitting fake **high-Q `GGGGGGGG...` tails** $\implies$ stripped by `fastp -y` (`--trim_poly_g`)!
:::

---

# Interactive Lab — Illumina Phasing, 2-Color Optics & Poly-G

<div style="float: right; width: 65%; margin: 4px 0 12px 26px;">
  <iframe src="lecture_01_the_molecular_blueprint/demo/illumina_sbs_optics_lab.html" title="Illumina SBS Phasing and 2-Color Optics Lab" style="width: 100%; height: 510px; border: 1px solid var(--border-color); border-radius: 10px; background: var(--secondary-bg); display: block;"></iframe>
</div>

### Guided Exploration
1. **Tab 1 — Cycle Phasing & Phred Decay**:
   - Drag **Phasing Rate $p_{\text{ph}}$** up from `0.22%` to `0.40%/cyc` and extend **Read Length $L$** to `250 bp`.
   - Watch the in-phase cluster fraction fall below `50%` and notice the exact cycle where `Q(t)` crosses **`Q20`** (`fastp --cut_right` trigger).
2. **Tab 2 — 2-Color vs. 4-Color Optics**:
   - Keep **2-Color SBS (NovaSeq)** active and shrink **Physical Insert Length $I$** from `28 bp` down to `20 bp` (read length `40 bp`).
   - Watch cycles `t > I` collapse onto dark `(0,0)` and emit a **high-Q `GGGGGG...` tail**!
   - Click **4-Color SBS (MiSeq)** — the exact same dark cycles now drop to low-Q **`N`** calls instead.
   - Click anywhere on the optical scatter plane to inspect live Bayesian posterior & Phred $Q$.

<button class="demo-btn" style="margin-top: 8px; font-size: 1.05rem; padding: 9px 16px;" onclick="showDemo('lecture_01_the_molecular_blueprint/demo/illumina_sbs_optics_lab.html')">⛶ Full-Screen Lab</button>
<div style="clear: both;"></div>

---
# Third-Generation Single-Molecule Sequencing: Oxford Nanopore

Instead of cloning DNA into clusters and imaging chemical synthesis cycles, **Oxford Nanopore Technologies (ONT)** reads **native single molecules** directly by electrical sensing.

:::matrix { cols="63/38" gap=10px}
[[0,0]]
:::matrix{cols=70/30}
[[0,0]]
![Oxford Nanopore Ionic Current Diagram](lecture_01_the_molecular_blueprint/images/wiki_nanopore_diagram.png){width=100}
[[0,1]]
![](lecture_01_the_molecular_blueprint/images/wiki_nanopore_minion.jpg){width=100}

:::
- **Biophysical Mechanism**: an engineered protein nanopore (e.g., *MspA* or dual-constriction *CsgG* in R10.4.1) sits in an electrically resistant polymer membrane under a constant bias voltage (`~180 mV`).
- **Motor Enzyme Ratchet**: an ATP-driven helicase unwinds dsDNA and steps ssDNA through the pore at `~400–450 bp/s`; each occupying $k$-mer (`5–9 nt`) sterically blocks the `K+`/`Cl-` ionic current by a sequence-specific **picoampere (pA) drop**.

[[0,1]]
- **No PCR, No Length Ceiling**: read length equals physical DNA length (**`10 kb` to `> 4 Mb`** ultra-long reads), and native base modifications (`5mC`, `6mA`) perturb current directly!

### Pocket Field Genomics (`MinION`)
- USB-powered (`< 100 g`), streaming raw **`POD5`** squiggles to a laptop in **real time** (`2,048` pores across `512` channels).
- Revolutionized rapid viral outbreak surveillance — e.g., **West African Ebola sequencing in field tents** *(connecting straight to our Practice 1 Ebola Homework!)*.
:::

<p style="font-size: 0.72em; color: var(--muted-color, #64748b); margin-top: 2px;"><em>Left: Nanopore DNA sequencing schematic — Nova IC (CC BY 4.0). Right: Oxford Nanopore MinION via USB — Cirosantilli2 (CC BY-SA 4.0, Wikimedia Commons).</em></p>

---

# PacBio SMRT & HiFi Circular Consensus Sequencing

**Pacific Biosciences (PacBio)** takes an orthogonal single-molecule route: **real-time optical observation of one single DNA polymerase** inside a nanophotonic waveguide.

:::matrix { cols="0.92fr 1.18fr" gap="30px" }
[[0,0]]
<div style="text-align:center;">
  <img src="lecture_01_the_molecular_blueprint/images/wiki_pacbio_rsii.jpg" alt="PacBio RS II SMRT sequencing instrument" style="max-height:360px; width:auto; border-radius:10px; border:1px solid var(--border-color);">
</div>
<p style="font-size:0.72em; color:var(--muted-color, #64748b); margin:4px 0 8px 0;"><em>PacBio RS II SMRT sequencer — Konrad Förstner (CC0, Wikimedia Commons). Modern Revio SMRT Cells pack 25 million ZMW wells per chip.</em></p>

- **HiFi Output Sweet Spot**: `15–25 kb` long reads with **Illumina-grade accuracy (`Q30–Q35+`, `≥ 99.9%`)** — the gold standard for telomere-to-telomere genome assembly *(Lecture 2)*.

[[0,1]]
### 1. Zero-Mode Waveguide (ZMW) Optics
- A **ZMW** is a `~70 nm` hole in an aluminum film (`~20 zeptoliters`, $10^{-21}\text{ L}$) — narrower than the laser wavelength!
- Light cannot propagate through the sub-wavelength hole; only an **evanescent field** illuminates the bottom `~30 nm` where a single DNA polymerase is immobilized.
- Nucleotides carry fluorophores attached to their **terminal phosphate** (not the base), so polymerase naturally **cleaves the dye away** upon incorporation — leaving native unmodified DNA!

### 2. Hairpin SMRTbell $\to$ HiFi Consensus
- Ligating hairpin **SMRTbell** adapters to both ends of a `15–20 kb` dsDNA insert turns it into a **topologically circular template**.
- Polymerase races around the circle **`5–15+` times** (`subreads`), reading both forward and reverse strands repeatedly.
- Although a single raw pass (`CLR`) has `~8–12%` random error (`~Q10`), combining passes into a **Circular Consensus Sequence (CCS / HiFi)** crushes random errors past **`Q30`–`Q40`**!
:::

---
# Long-Read Signal: Squiggles, Homopolymers & HiFi Gain

Why do Nanopore and PacBio exhibit totally different error statistics — and how does multi-pass circular consensus erase random noise?

:::matrix { cols="35/65" gap="5px"}
[[0,0]]
![Oxford Nanopore Ionic Squiggle and Homopolymer Plateau](lecture_01_the_molecular_blueprint/images/nanopore_squiggle_homopolymer.png){width=100 center}
![PacBio SMRT HiFi Multi-Pass Consensus Phred Gain](lecture_01_the_molecular_blueprint/images/pacbio_hifi_consensus_gain.png){width=100 center}

[[0,1]]
### ONT Squiggle Physics & Homopolymer Indels
- The pore constriction averages current over **5–9 neighboring bases** simultaneously, so raw `POD5` traces form step-like **squiggles** decoded by deep neural networks (e.g., **Dorado**).
- **Homopolymer Wall**: when `AAAAAA` passes through the pore, the $k$-mer state stays identical — producing a **flat current plateau**.
- Stochastic motor dwell-time jitter makes `5 A's` vs. `6 A's` vs. `7 A's` ambiguous $\implies$ **insertions & deletions (indels)** dominate ONT errors (reduced in dual-reader R10.4.1 pores to `~Q20+`).

### PacBio Multi-Pass Binomial Error Suppression
- Single-pass ZMW errors (missed pulses or dark pauses) occur **independently** across circular passes with rate $p \approx 0.08\text{–}0.12$.
- Majority voting across $n$ passes fails only if $\ge \lceil n/2 \rceil$ passes err simultaneously:
  $$P_{\text{cons}}(n) \approx \sum_{k > n/2}^{n} \binom{n}{k} p^k (1 - p)^{n - k}$$
- For $p = 0.09$: $n=1$ gives `Q10.5`, $n=5$ gives `Q22`, and **$n=9$ passes reaches `Q32.7` (`99.95%` accuracy)** — transforming noisy raw pulses into ultra-clean HiFi reads!
:::

---
# Sequencing Platform Comparison Matrix

How the four major physical technologies compare across read length, accuracy, dominant artifacts, and downstream Lecture 1 ($k$-mer / Mash) behavior:

:::matrix {cols="1fr" margin-top: 6px; margin-bottom: 10px; }
[[0,0]]{ .dense }
| Platform | Physical Sensing Mechanism | Typical Read Length | Throughput / Run | Raw Accuracy (Phred) | Dominant Error Mode | Key Artifact to Handle | 21-mer Survival $(1-e)^{21}$ |
| :--- | :--- | :---: | :---: | :---: | :--- | :--- | :---: |
| **Sanger (ABI)** | `ddNTP` termination + capillary laser | `700–1,000 bp` | `~0.1 Mb` (96 wells) | `~99.99%` (`Q40`) | Low-SNR 5'/3' ends | Noisy primer start/tail | `~99.8%` |
| **Illumina 4-Color** (MiSeq) | Clonal bridge SBS, 4 fluorescent dyes | `2×150 – 2×300 bp` | `1–15 Gb` | `~99.8%` (`Q27–35`) | Substitutions (`3'` tail) | Phasing decay, $I < L$ adapters | `~96%` |
| **Illumina 2-Color** (NovaSeq) | Patterned ExAmp SBS, Red + Green (dark `G`) | `2×100 – 2×150 bp` | `0.5–16 Tb` | `~99.85%` (`Q28–37`) | Substitutions + **`poly-G`** | Dark-cycle `GGGG` tails, hopping | `~97%` |
| **Oxford Nanopore** (R10.4.1) | Single-molecule ionic current (`pA`, `POD5`) | `10 kb – > 4 Mb` | `10–290 Gb` / cell | `~99.0–99.5%` (`Q20–23`) | **Homopolymer indels** | Dwell jitter, low-Q raw passes | `~81–90%` |
| **PacBio SMRT HiFi** | Single-polymerase ZMW + SMRTbell consensus | `15–25 kb` | `90–360 Gb` / run | `~99.9–99.95%` (`Q30–35`) | Rare homopolymer indels | Short-insert vs. pass count | `~98%` |
:::

:::matrix { .cards cols="1fr 1fr" gap="24px" margin-top: 6px; }
[[0,0]]{ .blue }
### Why Lecture 1 Focuses on Illumina (and ONT for Viruses)
- Public microbial SRA benchmarks (like Practice 1's *E. coli* `SRR40792821`) are overwhelmingly **Illumina paired-end** (`~97%` intact 21-mers, ultra-low cost/Gb).
- Portable **ONT MinION** runs supply real-time viral outbreak genomes (Practice 1 Ebola homework), where shorter $k$ (`k=15`) or polished consensus boosts $k$-mer survival.

[[0,1]]{ .purple }
### Clear Boundaries for Upcoming Lectures
- **Lecture 2**: Why long reads (`ONT`, `PacBio HiFi`) untangle megabase repeats during *de novo* genome assembly.
- **Lecture 3**: Targeted hybridization capture (WES) & variant calling.
- **Lectures 4–5**: Poly-A mRNA-seq (`cDNA` quantification) and droplet microfluidics (`10x Genomics` single-cell barcoding).
:::

---
# From Optical & Electrical Signals to Calibrated Phred Scores

Every sequencer produces continuous physical measurements — **never discrete letters**. The instrument's **basecaller** bridges physics and probability before writing a single FASTQ character.

:::matrix { cols="1.1fr 1fr" gap="30px" }
[[0,0]]
### 1. Signal Deconvolution $\to$ Error Probability
- **Illumina Optical Basecalling**:
  1. Correct spectral dye bleed-through (**color crosstalk matrix**) and subtract cycle phasing/pre-phasing smear (**phasing matrix**).
  2. Score the deconvolved intensity vector $\mathbf{y}\_t$ against the 4 base clusters (`A, C, T, G`) to obtain posterior $P_{\text{call}} = \max_b P(b \mid \mathbf{y}\_t)$.
- **Nanopore Neural Basecalling (`Dorado`)**:
  - Recurrent/transformer neural networks decode raw `POD5` current windows into per-base posterior probabilities $P_{\text{call}}$.
- **Empirical Calibration & Phred Compression**:
  - Raw posteriors are calibrated on spiked-in control DNA (e.g., **PhiX174**) so $P_{\text{error}} = 1 - P_{\text{call}}$ matches observed empirical mismatch rates, then mapped logarithmically:
    $$Q = -10\log_{10} P_{\text{error}} \quad \Longleftrightarrow \quad P_{\text{error}} = 10^{-Q / 10}$$

[[0,1]]{.dense}
### 2. Why Printable ASCII Phred+33 Exists
Storing floating-point probabilities (`0.00125`) per base across billions of reads would waste $8\times$ disk space. Instead, FASTQ packs integer $Q \in [0, 93]$ into **one printable ASCII byte** (`chr(Q + 33)`):

| Phred $Q$ | Error Rate $P_{\text{error}}$ | Base Accuracy | ASCII Byte (`+33`) | Meaning |
| :---: | :---: | :---: | :---: | :--- |
| `Q2` | `63%` | `37%` | `#` (35) | Ambiguous / `N` no-call |
| `Q10` | `10%` | `90%` | `+` (43) | 1 in 10 wrong (trim!) |
| **`Q20`** | **`1%`** | **`99%`** | **`5` (53)** | `fastp` default trim cutoff |
| **`Q30`** | **`0.1%`** | **`99.9%`** | **`?` (63)** | High-confidence standard |
| `Q40` | `0.01%` | `99.99%` | `I` (73) | Ultra-high confidence |

- **NovaSeq Quality Binning**: modern patterned flow cells quantize $Q$ into just **4 bins** (`Q2`, `Q12`, `Q23`, `Q37`) to boost `.fastq.gz` compression by `~30–40%` with negligible downstream impact!
:::

---
# Shotgun Coverage Physics & Error Impact on $k$-mers

How deeply must we sequence a genome of length $G$ so that (1) virtually zero bases are missed, and (2) `mash sketch -m 2` cleanly separates true genomic $k$-mers from random sequencing errors?

:::matrix { cols="35/65" gap="5px" margin-top: 8px; }
[[0,0]]

![Lander-Waterman Poisson Depth Distribution](lecture_01_the_molecular_blueprint/images/lander_waterman_coverage.png){width=100 center}
![Error-Free k-mer Survival Rate Across Platforms](lecture_01_the_molecular_blueprint/images/kmer_survival_error_rate.png){width=100 center}

[[0,1]]
### Lander–Waterman Shotgun Depth ($C = NL / G$)
- With $N$ random reads of length $L$ spanning genome size $G$, the number of reads $k$ covering any genomic coordinate follows a **Poisson distribution** with mean depth $C = NL / G$:
  $$P(k) = {e^{-C} C^k}/{k!}, \qquad P(\text{uncovered}) = P(0) = e^{-C}$$
- At $C = 5\times$: $e^{-5} \approx \mathbf{0.67\\%}$ of the genome is completely missing (`~31 kb` of holes in *E. coli*!).
- At **$C = 30\times$**: $e^{-30} \approx 9\times 10^{-14}$ — virtually zero random gaps (Practice 1's *E. coli* `SRR40792821` is `~47×`!).

### Why Error Rate Governs `mash -m 2`
- A single base error anywhere inside a $k$-mer destroys all $k$ overlapping $k$-mers! For per-base error rate $e$, the fraction of **error-free $k$-mers** is:
  $p_{\text{intact}} = (1 - e)^k$
- **Illumina / PacBio HiFi** ($e \approx 0.15\\%$): $(0.9985)^{21} = \mathbf{96.9\\%}$ survive $\implies$ true 21-mers peak near $C \cdot p_{\text{intact}} \approx 29\times$, while rare random errors stay **singletons ($c = 1$)** — effortlessly killed by **`mash -m 2`**!
- **Legacy 5% raw reads**: $(0.95)^{21} = \mathbf{34\\%}$ survive (`66%` corrupted!), explaining why raw high-error long reads require higher depth, shorter $k$ (`k=15`), or HiFi/R10.4 polishing.
:::

---
# Interactive Lab — Nanopore Squiggle, PacBio HiFi & Coverage

<div style="float: right; width: 65%; margin: 4px 0 12px 26px;">
  <iframe src="lecture_01_the_molecular_blueprint/demo/nanopore_pacbio_coverage_lab.html" title="Nanopore Squiggle, PacBio HiFi and Coverage Lab" style="width: 100%; height: 530px; border: 1px solid var(--border-color); border-radius: 10px; background: var(--secondary-bg); display: block;"></iframe>
</div>

### Guided Exploration
1. **Tab 1 — Nanopore Squiggle & PacBio HiFi**:
   - Compare **Homopolymer (`ACGAAAAAAGCT`)** vs. **Balanced (`ACGTGCATGCTA`)** to see why flat ionic current plateaus trigger indel ambiguity.
   - Sweep **PacBio SMRTbell Passes $n$** from `1` up to `15` at `e_raw = 10%`: watch consensus quality jump from **`Q10`** past **`HiFi Q30`** (at $n = 9$) and **`Q40+`** (at $n = 13$), lifting 21-mer survival from `10.9%` to **`99.9%`**!
2. **Tab 2 — Lander–Waterman & 21-mer Budget**:
   - Toggle **Ebola (`19 kb`)**, ***E. coli* (`4.64 Mb`)**, and **Human (`3.0 Gb`)** to compare total sequencing gigabases (`N·L`) needed at `30×`.
   - Slide **Coverage $C$** down to `4×` and raise **Error Rate $e$** to `4%`: watch the red uncovered bar (`k=0`) grow and the true $k$-mer multiplicity collapse toward the **`mash -m 2`** cutoff!

<button class="demo-btn" style="margin-top: 8px; font-size: 1.05rem; padding: 9px 16px;" onclick="showDemo('lecture_01_the_molecular_blueprint/demo/nanopore_pacbio_coverage_lab.html')">⛶ Full-Screen Lab</button>
<div style="clear: both;"></div>

---
# Instrument Output to Public Archives

:::matrix { cols="1.05fr 1fr" gap="28px" }
[[0,0]]
How raw physical instrument runs become the standardized text and archive formats processed in Part 3 & Part 4: 
### `BCL`/`POD5` $\to$ `FASTQ` $\to$ SRA

### 1. From Raw Signals to Sequence Formats
- **Raw Instrument Formats** (archival / re-basecalling):
  - Illumina **`BCL`** (binary per-cycle cluster intensities), ONT **`POD5`** (raw pA current arrays), PacBio **`uBAM`** (subreads + pulse kinetics).
- **FASTQ** (raw reads — 4 lines per read, with Phred+33):
```text
@SRR40792821.1 1 length=150
GCTTAGCTACGATCGATGCTAGCATCG...
+
IIIIIHIIIGIIIIFIIIGIIEE55++...
```
- **FASTA** (2 lines/record — assembled reference genomes, **no quality scores**!):
```text
>NC_000913.3 Escherichia coli str. K-12 substr. MG1655
AGCTTTTCATTCTGACTGCAACGGGCA...
```

[[0,1]]
- **Critical Trap (`-m 2`)**: a FASTA assembly has **1× depth** (every unique 21-mer appears once!). Running `mash sketch -m 2` on a FASTA discards the entire genome — `-m 2` is **exclusively for multi-× FASTQ reads**!

### 2. NCBI SRA & Paired-End Synchronization
- **NCBI Sequence Read Archive (SRA)** stores petabases of public sequencing runs in columnar, heavily compressed `.sra` containers indexed by accession (`SRR...`, `ERR...`).
- Each SRA record is one **spot** (= 1 physical flow-cell cluster or 1 nanopore molecule).
- **Extracting with `fasterq-dump --split-files`** (Part 4):
  - Splits paired-end spots into two **strictly line-synchronized** files: `SRR..._1.fastq` (Read 1) and `SRR..._2.fastq` (Read 2).
  - Record $i$ in `_1` and record $i$ in `_2` originate from the **same physical DNA insert** — sorting or filtering one file alone destroys pairing and breaks `fastp` overlap trimming!
- **Streaming Discipline (`Bio.SeqIO`)**: reads `.fastq`, `.fasta`, and Sanger `.abi` lazily one `SeqRecord` at a time in $O(1)$ RAM.
:::

---
# Artifact-to-Algorithm Traceability Map

Every downstream algorithm in Part 3 and CLI flag in Part 4 traces 1-to-1 back to a **physical mechanism** covered in Part 2:

:::matrix { cols="1fr" }
[[0,0]]{.dense}
| Physical Instrument Mechanism (Part 2) | Observable Signature in Data | Algorithmic Fix (Part 3) | Industrial Tool / Flag (Part 4) |
| :--- | :--- | :--- | :--- |
| **SBS cycle phasing & pre-phasing** | 3'-end Phred drop below `Q20` | $O(L)$ sliding-window mean $\bar{Q}\_i < Q_{\text{thresh}}$ | `fastp --cut_right` (default `W=4, Q=20`) |
| **Short sheared fragments ($I < L$)** | Read 1 & Read 2 punch into far adapters | De novo paired-end shift-overlap detection | `fastp --detect_adapter_for_pe` |
| **2-color SBS dark `(0,0)` = `G`** (NovaSeq) | Spurious high-Q `GGGGGGGG...` 3' tails | Low-complexity & poly-G suffix filter | `fastp -y` (`--trim_poly_g`, auto on NovaSeq) |
| **Symmetric Y-adapter dsDNA ligation** | 50/50 forward vs. reverse-complement reads | Canonical $k$-mers $\min(x, \overline{x}^{\text{rev}})$ | `mash sketch` (automatic canonical hashing) |
| **Random per-base read errors** ($e \sim 0.1\text{–}1\\%$) | Huge flood of singleton (`c=1`) error $k$-mers | Bloom-filter multiplicity gate ($c \ge 2$) | `mash sketch -r -m 2` (reads mode only!) |
| **Pre-sequencing PCR / patterned ExAmp** | Identical cloned read pairs inflating depth | Bounded prefix-hash duplication counter | `fastp` HTML/JSON duplication report |
| **Paired-end flow-cell spot turnaround** | Two mates from one physical fragment | Synchronized dual-stream paired reader | `fasterq-dump --split-files` + `fastp -i -I` |
| **Assembled `1×` FASTA vs. multi-`×` FASTQ** | Unique reference $k$-mers have count `c = 1` | Omit multiplicity gate on reference genomes | `mash sketch ref.fasta` (**no `-r -m 2`**!) |
:::

> **Core Takeaway:** Bioinformatics pipelines are never arbitrary recipes — every flag (`--cut_right`, `-y`, `-m 2`, `--split-files`) encodes a direct mathematical model of the wet-lab chemistry and sensor physics upstream.

---
# Summary & Bridge to Part 3 (Underlying Algorithms)

:::matrix { .summary cols="1fr 1fr 1fr" gap="22px" }
[[0,0]]{ .blue }
### Library Prep & Illumina SBS
#### Short-Read Physics
- Sanger `ddNTP` traces $\to$ `.abi` & Phred SNR
- Shotgun shearing + Y-adapters $\to$ 50/50 strands, $I < L$ read-through, PCR duplicates
- Clonal clusters (`~1,000×` SNR) = SRA spots
- Reversible $3'$-block SBS: phasing $\to$ 3' decay; 2-color dark `G` $\to$ poly-G tails

[[0,1]]{ .green }
### Single-Molecule Long Reads
#### ONT & PacBio HiFi
- **Oxford Nanopore**: motor enzyme + ionic pore squiggles (`POD5`); ultra-long reads & pocket `MinION` field surveillance; homopolymer dwell indels
- **PacBio HiFi**: single polymerase in zeptoliter ZMW + circular SMRTbell passes crush `~Q10` raw error past `Q30+`

[[0,2]]{ .orange }
### Phred, Coverage & Formats
#### Physics $\to$ `FASTQ` / SRA
- Deconvolution / neural posteriors $\to$ calibrated $Q = -10\log_{10} P_{\text{error}}$ (`Phred+33`)
- Lander–Waterman $C = NL/G$, gaps $e^{-C}$, intact 21-mers $(1-e)^{21}$
- `BCL`/`POD5` $\to$ paired `FASTQ` vs. `1×` `FASTA` $\to$ NCBI SRA (`fasterq-dump`)
:::

> **Next up (Part 3 — Underlying Algorithms):** Now that we know *exactly* where 3'-end decay, $I < L$ adapter overhangs, poly-G tails, random strand orientations, and singleton error $k$-mers come from physically, we derive the exact $O(L)$ and $O(s)$ algorithms inside `fastp` and `mash` that turn gigabytes of raw `FASTQ` into species identifications in seconds.
