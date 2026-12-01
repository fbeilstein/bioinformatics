:::titlepage
[[top]]
Part 2

[[title]]
Instrumental Methods

[[subcaption]]
Reference Assembly · Hi-C &amp; Optical Mapping · Re-Sequencing &amp; Polishing · Transcripts · LC-MS/MS · Fossil Dating
:::

---

# Curriculum & Data-Supply Roadmap

Lecture 1 ended with raw unassembled `FASTQ` reads. How do experimental instruments produce the **reference genomes (`NC_`)**, **curated transcripts (`NM_`/`XM_`)**, **verified proteins (`Swiss-Prot`)**, and **fossil ages (`MYA`)** that power Lecture 2's alignments, trees, and molecular clock?

:::static-diagram { width=96% center }
{
  "nodes": [
    { "id": "reads",  "label": "Raw Reads (L1)\nHiFi · UL-ONT · SBS",       "x": 20,  "y": 65,  "width": 175, "height": 62 },
    { "id": "ctg",    "label": "De Novo Contigs\nSpan Repeats (N50)",        "x": 235, "y": 65,  "width": 175, "height": 62, "style": "fill: #2196F3; color: #fff;" },
    { "id": "scaf",   "label": "Hi-C & Optical Map\nT2T Scaffolds (NC_)",    "x": 450, "y": 65,  "width": 185, "height": 62, "style": "fill: #9C27B0; color: #fff;" },
    { "id": "pol",    "label": "Re-Seq Polishing\nQV50 (Zero Frameshift)",   "x": 675, "y": 65,  "width": 185, "height": 62, "style": "fill: #4CAF50; color: #fff;" },
    { "id": "annot",  "label": "Iso-Seq + LC-MS/MS\nNM_ / XM_ & Swiss-Prot", "x": 900, "y": 65,  "width": 195, "height": 62, "style": "fill: #FF9800; color: #fff;" },
    { "id": "foss",   "label": "U–Pb / Ar–Ar Dating\nFossil Bounds (MYA)",   "x": 675, "y": 205, "width": 185, "height": 62, "style": "fill: #009688; color: #fff;" },
    { "id": "p3",     "label": "Part 3 Algorithms\nDP · BLOSUM · NJ · Clock","x": 450, "y": 205, "width": 185, "height": 62, "style": "fill: #4CAF50; color: #fff;" }
  ],
  "links": [
    { "from": "reads", "to": "ctg" },
    { "from": "ctg",   "to": "scaf" },
    { "from": "scaf",  "to": "pol" },
    { "from": "pol",   "to": "annot" },
    { "from": "annot", "to": "p3" },
    { "from": "foss",  "to": "p3" }
  ]
}
:::

:::matrix { .cards cols="1fr 1fr" gap="28px" margin-top: 10px; }
[[0,0]]{ .blue }
### Pillar 1 — Genome Assembly & Re-Sequencing
- Overcoming repetitive DNA (`Alu`, `LINE-1`, segmental duplications) with long reads, **Hi-C proximity ligation**, and **Bionano optical mapping**.
- Reference-guided **high-throughput re-sequencing** and **hybrid polishing** to prevent artificial frameshifts in translated orthologs.

[[0,1]]{ .orange }
### Pillar 2 — Transcripts, Proteomics & Geochronology
- Experimental **full-length cDNA** (`NM_` vs. `XM_` & variable UTRs) and **Edman / LC-MS/MS Orbitrap proteomics** (`Swiss-Prot` vs. `TrEMBL`).
- **Radiometric $\text{U–Pb}$ / $^{40}\text{Ar}/^{39}\text{Ar}$ dating** calibrating the vertebrate fossil `MYA` axis & outgroup rooting.
:::

---

# From Reads to Contigs: The Repeat Barrier

Putting millions of overlapping reads back together into continuous stretches (**contigs**) sounds like a jigsaw puzzle — until identical pieces appear thousands of times across the genome.

:::matrix { cols="1.05fr 1fr" gap="28px" }
[[0,0]]
![Repeat Barrier vs Sequencing Read Length](lecture_02_evolutionary_divergence/images/repeat_collapse_vs_readlen.png){width=98 center}

[[0,1]]
### Why Repeats Shatter Short-Read Assemblies
- **Golden Rule of Assembly:** A repeat of length $R$ can only be uniquely resolved if individual reads (or paired-end spans) **physically bridge across both unique flanks** ($L > R$).
- Over **$50\\%$ of the human genome** consists of repetitive DNA:
  - `Alu` SINEs (`~300 bp`, >1 million copies) already exceed `150 bp` Illumina reads!
  - `LINE-1` (`~6 kb`) and rRNA/ERVs (`~10–15 kb`) collapse short-read graphs into ambiguous tangles.
- **Two Graph Paradigms:**
  - **De Bruijn graphs** (short reads): break reads into $k$-mers; fast, but sever contigs at every repeat longer than $k$.
  - **Overlap–Layout–Consensus / String graphs** (`PacBio HiFi 20 kb` + `UL-ONT 100 kb`): span `Alu`, `LINE-1`, and most segmental duplications in single reads!
:::

---

# Measuring Assembly Quality: `N50`, `QV` & `BUSCO`

Before trusting an assembled genome as a public comparative reference, genomics pipelines score it along three orthogonal axes: **Contiguity**, **Base Accuracy**, and **Gene Completeness**.

:::matrix { cols="1.05fr 1fr" gap="28px" }
[[0,0]]
![Assembly Contiguity Cumulative Staircase N50 and L50](lecture_02_evolutionary_divergence/images/n50_and_assembly_metrics.png){width=98 center}

[[0,1]]
### Three Standard Assembly Benchmarks
1. **Contiguity (`N50` & `L50`):**
   - Sort all contigs from longest to shortest and sum their lengths until reaching **$50\\%$ of total genome size**.
   - **`N50`** = length of that boundary contig (bigger is better: `~90 kb` short-read vs. `>50 Mb` long-read!).
   - **`L50`** = number of contigs needed to reach $50\\%$ (smaller is better: `1` = complete chromosome!).
2. **Base Consensus Accuracy (`QV`):**
   - Phred-scaled consensus error rate measured from orthogonal $k$-mers (`Merqury`):
     $$\text{QV} = -10\log_{10} P_{\text{err}}$$
   - `QV30` = 1 error / 1 kb · `QV50` = 1 error / 100 kb (`99.999%`).
3. **Biological Completeness (`BUSCO`):**
   - Searches the assembly for hundreds of universal **Benchmarking Universal Single-Copy Orthologs** — catching missing, fragmented, or duplicated genes!
:::

---

# From Contigs to T2T Chromosomes: HGP to CHM13

Even ultra-long reads cannot bridge multi-megabase centromeric satellite arrays alone. Assembling complete chromosomes requires a strict **hierarchical physical ladder** (`Reads → Contigs → Scaffolds → Chromosomes`).

:::matrix { .cards cols="1fr 1fr" gap="28px" margin-top: 12px; }
[[0,0]]{ .purple }
### Historical Anchor: BAC-by-BAC Tiling (HGP 2001)
- Because Sanger reads were only `~800 bp`, the original Human Genome Project could not assemble whole chromosomes directly.
- Scientists sheared human DNA into `~150 kb` pieces, cloned them into **Bacterial Artificial Chromosomes (BACs)**, mapped their chromosomal order by fingerprint/FISH markers, and shotgun-sequenced **~20,000 individual BAC clones** one by one!
- **Result:** Groundbreaking `GRCh38` reference, yet **~8% of the human genome** (centromeres, rDNA short arms, complex segmental duplications) remained as `NNN...` gaps for 20 years.

[[0,1]]{ .green }
### Modern Gold Standard: T2T-CHM13 (2022)
- Solved every single remaining human gap — **telomere-to-telomere** — by fusing three complementary physical instruments:
  1. **PacBio HiFi** (`~20 kb`, `>99.9%`): built an ultra-accurate backbone string graph distinguishing near-identical repeats differing by single SNPs.
  2. **Ultra-Long ONT** (`>100 kb` reads): threaded straight through multi-megabase centromere arrays to untangle graph knots.
  3. **Hi-C + Optical Mapping + Illumina**: verified chromosome-scale order and polished base accuracy beyond **`QV70`** (< 1 error per 10 Mb)!
:::

> **Why this matters for Lecture 2:** Modern comparative vertebrate references (`Homo`, `Macaca`, `Mus`, `Bos`, `Gallus`, `Danio` in RefSeq) are increasingly rebuilt with this exact **HiFi + UL-ONT + Hi-C** recipe (Vertebrate Genomes Project).

---

# Long-Range Scaffolding I: Hi-C Proximity Ligation

How do we join separate megabase contigs into full **chromosome-length scaffolds** — and determine which end attaches to which — without sequencing megabase-long DNA strands?

:::static-diagram { width=95% center }
{
  "nodes": [
    { "id": "h1", "label": "1. Crosslink Nuclei\nFormaldehyde locks\n3D chromatin contacts", "x": 15,  "y": 40, "width": 175, "height": 74 },
    { "id": "h2", "label": "2. Digest DNA\nRestriction enzyme\ncuts crosslinked loops",     "x": 220, "y": 40, "width": 175, "height": 74, "style": "fill: #2196F3; color: #fff;" },
    { "id": "h3", "label": "3. Biotin Fill-In\nMarks sticky ends\nwith biotinylated dNTP","x": 425, "y": 40, "width": 180, "height": 74, "style": "fill: #9C27B0; color: #fff;" },
    { "id": "h4", "label": "4. Proximity Ligate\nDilute T4 ligase joins\nnearby 3D ends", "x": 635, "y": 40, "width": 180, "height": 74, "style": "fill: #FF9800; color: #fff;" },
    { "id": "h5", "label": "5. Pull-Down & Seq\nStreptavidin capture\n+ paired-end SBS",  "x": 845, "y": 40, "width": 185, "height": 74, "style": "fill: #4CAF50; color: #fff;" }
  ],
  "links": [
    { "from": "h1", "to": "h2" },
    { "from": "h2", "to": "h3" },
    { "from": "h3", "to": "h4" },
    { "from": "h4", "to": "h5" }
  ]
}
:::

:::matrix { cols="1fr 1fr" gap="30px" margin-top: 12px; }
[[0,0]]
### Polymer Contact Physics ($P(s) \propto s^{-1}$)
- Inside an intact cell nucleus, chromosomes occupy distinct **chromosome territories** and fold as fractal-globule polymers.
- Two loci separated by genomic distance $s$ along the **same chromosome** collide far more often than loci on different chromosomes:
  $$P_{\text{contact}}(s) \propto s^{-1}$$
- Each chimeric Hi-C read pair spans **kilobases to tens of megabases** — linking contigs across unbridgeable centromere or repeat gaps!

[[0,1]]
### Ordering, Orienting & Phasing
- **Chromosome clustering:** Contigs sharing dense Hi-C links belong to the **same chromosome**.
- **Linear ordering & strand orientation:** Comparing contact density between contig ends (`5'` vs. `3'`) pins both adjacency and polarity (`+` vs. `−`).
- **Haplotype phasing:** Because homologous maternal and paternal chromosomes stay spatially separate in the nucleus, Hi-C links also separate diploid alleles across full chromosomes!
:::

---

# Long-Range Scaffolding II: Reading Hi-C Contact Maps

Plotting all paired-end Hi-C contacts as a 2D genomic bin matrix turns hidden assembly mistakes into unmistakable geometric patterns:

:::matrix { cols="1.02fr 1fr" gap="28px" }
[[0,0]]
![Hi-C Contact Map Exposing Swapped and Inverted Contigs](lecture_02_evolutionary_divergence/images/hic_contact_map_scaffolding.png){width=96 center}

[[0,1]]
### Visual Diagnostics on a Hi-C Heatmap
- **Healthy scaffold:** Intense red signal hugs the **main diagonal** smoothly across every contig junction, fading monotonically as $P(s) \propto s^{-1}$ away from the diagonal.
- **Mis-ordered / translocated contig:** Bright off-diagonal hot corner reveals two contigs that physically touch in the genome (`Ctg 1` right end $\leftrightarrow$ `Ctg 2` left end) despite being placed far apart.
- **Inverted contig ("Butterfly" signature):** Flipping a contig (`Ctg 3 (−)`) reverses its end-to-end contact gradient, creating bright **anti-diagonal corner wings** where its wrong end meets `Ctg 4`!
- **Scaffold gaps (`NNN`):** Hi-C orders and orients contigs across repeat gaps, inserting placeholder `N` runs (`scaffold`) without filling the missing sequence itself.
:::

---

# Long-Range Scaffolding III: Optical Genome Mapping (Bionano)

To independently verify Hi-C scaffolds and measure **true physical kilobase distances** across massive repeats, cytogeneticists image single intact megabase DNA molecules directly — **with zero sequencing or PCR**.

:::matrix { cols="1.05fr 1fr" gap="28px" }
[[0,0]]
### Physical Nanochannel Barcoding
1. **Ultra-High-Molecular-Weight (UHMW) Extraction:** Gentle agarose-plug lysis preserves native dsDNA molecules `150 kb – > 2 Mb` long.
2. **Direct Label & Stain (`DLS`):** Enzyme `DLE-1` covalently attaches green fluorophores to a specific 6-bp recognition motif (`CTTAAG`, occurring every `~6–10 kb`) while blue dye stains the entire DNA backbone.
3. **Silicon Nanochannel Linearization:** Electrophoresis threads individual stained molecules straight through **`~45 nm` wide nanochannels** (narrower than DNA's `~50 nm` persistence length!), stretching each molecule uniformly like a ruler.
4. **High-Speed Fluorescence Imaging:** A microscope snaps optical "barcodes" of label spacing along every megabase molecule and aligns them into whole-chromosome physical consensus maps!

[[0,1]]
:::matrix { .cards cols="1fr" gap="16px" }
[[0,0]]{ .blue }
### What Optical Maps Catch That Sequencing Misses
- **Exact gap sizing:** Measures exact physical length of `NNN` gaps between contigs to `~500 bp` precision.
- **Chimeric join detection:** Immediately flags false contig merges created by collapsed repeats or erroneous Hi-C joins.
- **Large structural variants (`> 500 bp`):** Directly visualizes megabase inversions, balanced translocations, and tandem repeat expansions.

[[1,0]]{ .orange }
### Trade-Off: Resolution vs. Span
- Optical mapping provides **no single-base letters** (`A, C, G, T`) — only `~5–10 kb` motif landmarks.
- Its power lies in **orthogonal physical validation** paired alongside `HiFi + UL-ONT + Hi-C`.
:::
:::

---

# High-Throughput Reference-Guided Re-Sequencing

Once a species has a finished, scaffolded **reference genome (`NC_`)**, we no longer perform expensive *de novo* assembly for every new individual or population sample.

:::matrix { cols="0.88fr 1.12fr" gap="28px" }
[[0,0]]
<div style="text-align:center;">
  <img src="lecture_02_evolutionary_divergence/images/wiki_novaseq_6000.jpg" alt="Illumina NovaSeq 6000 high-throughput sequencers" style="max-height:430px; width:auto; border-radius:10px; border:1px solid var(--border-color);">
</div>
<p style="font-size:0.72em; color:var(--muted-color, #64748b); margin:4px 0 0 0;"><em>Illumina NovaSeq 6000 production sequencers — Magnus Manske (CC BY-SA 4.0, Wikimedia Commons).</em></p>

[[0,1]]
### Reference-Guided Re-Sequencing Workflow
1. **High-Throughput Short-Read WGS:** Sequence cohorts at `30×` depth on production platforms (`NovaSeq 6000 / NovaSeq X`, up to `16 Tb` per run, `< \$200` per human genome).
2. **Read Mapping (Not *De Novo* Assembly):** Align `2×150 bp` paired-end reads directly onto the finished reference coordinates (`NC_`) using fast indexers (`BWA-MEM`, `minimap2`) — taking minutes instead of days!
3. **Two Major Uses of Re-Sequencing:**
   - **Consensus Polishing (Lecture 2):** Correcting residual single-base and homopolymer indel errors on *de novo* long-read reference assemblies.
   - **Population & Clinical Variation (Lecture 3):** Calling SNPs and small indels across thousands of individuals — *covered in depth in Lecture 3 (Targeted Exome Capture & Variant Calling)*.

> **Reference Bias Caveat:** Mapping reads onto a single linear reference misses novel insertions or divergent structural alleles absent from that reference — motivating modern **pangenome graphs**.
:::

---

# Hybrid Consensus Polishing & The Frameshift Trap

Why do genome assembly projects polish long-read draft contigs with `PacBio HiFi` or `Illumina` short reads before releasing gene annotations to NCBI RefSeq and UniProt?

:::matrix { cols="1.05fr 1fr" gap="28px" }
[[0,0]]
![Consensus Quality QV vs Frameshift-Free Coding Genes](lecture_02_evolutionary_divergence/images/polishing_frameshift_rate.png){width=98 center}

[[0,1]]
### One Indel Destroys an Entire Protein Ortholog
- Remember from Lecture 1: raw long reads are dominated by **homopolymer indels** (`e_indel ≈ 0.6 · 10^{-QV/10}`).
- Inside a coding sequence of length $L$ bp, **even a single 1-bp insertion or deletion shifts the triplet reading frame**, scrambling every downstream amino acid and triggering a premature `STOP` codon!
- The probability a gene of length $L$ remains completely frameshift-free is:
  $$P_{\text{intact}}(L, \text{QV}) = \bigl(1 - e_{\text{indel}}\bigr)^L$$
- **At `QV22` (unpolished ONT):** `98%` of 1,000-bp genes contain $\ge 1$ fake frameshift — making automated translation unusable for BLOSUM alignment or molecular clocks!
- **At `QV50` (hybrid-polished / HiFi reference):** **`99.4%` of coding genes** translate cleanly end-to-end into trustworthy `XM_` and `UniProt` orthologs.
:::

---

# Interactive Lab — Repeat N50, Polishing & Hi-C Scaffolder

<div style="float: right; width: 65%; margin: 4px 0 12px 26px;">
  <iframe src="lecture_02_evolutionary_divergence/demo/assembly_hic_scaffolding_lab.html" title="Repeat-Spanning Assembly, Polishing and Hi-C Scaffolder Lab" style="width: 100%; height: 520px; border: 1px solid var(--border-color); border-radius: 10px; background: var(--secondary-bg); display: block;"></iframe>
</div>

### Guided Exploration
1. **Tab 1 — Repeat N50 & Polishing Survival**:
   - Click **Illumina (`150 bp, QV50`)**: `99.4%` of ORFs stay intact, yet **5 of 6 repeat classes** break the assembly (`N50 ~56 kb`).
   - Click **Raw ONT (`100 kb, QV22`)**: read length spans `Alu`, `LINE-1`, and `SegDups` (`N50 ~68 Mb`), but frameshift indels wreck **`98%` of 1 kb genes**!
   - Slide **Consensus Quality `QV`** from `22` up to `48–50` to watch hybrid polishing rescue intact ORFs past `99%`.
2. **Tab 2 — Interactive Hi-C Scaffolder**:
   - Inspect the initial scrambled map: spot the **off-diagonal link** (`C1+ ↔ C2+`) and the **inversion butterfly** on `C3−`.
   - Click **Swap 2↔3** and **Flip #3** to restore **`1+ 2+ 3+ 4+`** and watch all three junction bars jump to **`100%`** along a clean diagonal!

<button class="demo-btn" style="margin-top: 8px; font-size: 1.05rem; padding: 9px 16px;" onclick="showDemo('lecture_02_evolutionary_divergence/demo/assembly_hic_scaffolding_lab.html')">⛶ Full-Screen Lab</button>
<div style="clear: both;"></div>

---

# From Assembled Chromosomes (`NC_`) to Gene Models (`NM_` vs. `XM_`)

An assembled chromosome (`NC_`) is just a gigabase string of `A, C, G, T`. How do NCBI annotators extract the spliced **`NM_`** and **`XM_`** mRNA records you download via `Bio.Entrez` in Practice 2?

:::matrix { cols="1fr 1fr" gap="28px" }
[[0,0]]
### Experimental Full-Length Transcript Capture
- **Spliced Evidence:** Reverse-transcribing mature poly-A mRNA into **full-length cDNA** — historically via Sanger **ESTs / cDNA clones**, today via **PacBio Iso-Seq** and **ONT full-length cDNA** — sequences complete transcripts from $5'$ cap to $3'$ poly-A tail in **single reads**.
- Mapping full-length cDNAs back onto the assembled `NC_` genome proves:
  1. Exact **exon–intron splice junctions** (`GT–AG` boundaries);
  2. Alternative splicing isoforms;
  3. True transcription start (`5' UTR`) and cleavage (`3' UTR`) sites!
- *(Quantitative gene expression counting by bulk poly-A RNA-seq is covered in Lecture 4.)*

[[0,1]]
:::matrix { .cards cols="1fr" gap="14px" }
[[0,0]]{ .green }
### `NM_` (Curated) vs. `XM_` (Predicted) in Practice 2
- **`NM_000558.5` (Human `HBA1`):** Backed by direct cDNA/Iso-Seq transcript evidence and manual RefSeq review.
- **`XM_003585575.4` (Cow `HBA1`) & `XM_028845949.2` (Macaque `CYCS`):** Predicted computationally (`Gnomon`) from the assembled genome + homology when full-length native cDNA is scarce.

[[1,0]]{ .orange }
### Direct Bridge to Practice 2 Alignment Mode
- Experimental cDNA captures **variable-length, poorly conserved `5'` and `3' UTRs`** flanking the conserved protein-coding `CDS`.
- That physical transcript structure is **exactly why Practice 2 uses Local Smith–Waterman (`mode="local"`)** on mRNA instead of global alignment!
:::
:::

---

# Direct Protein Evidence I: Edman Degradation & Orbitrap MS

Even with a polished genome and spliced cDNA, translating triplets in silico only *predicts* a protein. How do we physically measure real amino-acid sequences — and populate reviewed **UniProt Swiss-Prot**?

:::matrix { cols="0.98fr 1.02fr" gap="28px" }
[[0,0]]
<div style="display:flex; gap:10px; align-items:center; justify-content:center; margin-bottom:6px;">
  <img src="lecture_02_evolutionary_divergence/images/wiki_orbitrap_ms.jpg" alt="Thermo LTQ Orbitrap XL tandem mass spectrometer" style="height:225px; width:auto; border-radius:8px; border:1px solid var(--border-color);">
  <img src="lecture_02_evolutionary_divergence/images/wiki_orbitrap_analyzer.jpg" alt="Orbitrap electrostatic ion-trap mass analyzers with coins for scale" style="height:225px; width:auto; border-radius:8px; border:1px solid var(--border-color);">
</div>
<p style="font-size:0.72em; color:var(--muted-color, #64748b); margin:0;"><em>Left: LTQ Orbitrap XL LC-MS/MS system (Nadina Wiórkiewicz, CC BY-SA 3.0). Right: Two Orbitrap mass analyzers with €1 coin &amp; US nickel for scale (Thermo Fisher Scientific, CC BY-SA 3.0, Wikimedia Commons).</em></p>

[[0,1]]
### 1. Historical Anchor: Edman Degradation (1950s–70s)
- Pehr Edman's chemical reagent (`PITC`) selectively labels and cleaves **one amino acid at a time** from a purified protein's N-terminus, identifying each cycle by chromatography (`~30–50` residues/run).
- **Birth of the Molecular Clock:** Zuckerkandl & Pauling (1962/1965) compared the very first Edman-sequenced **$\alpha$-globin (`HBA1`), cytochrome c (`CYCS`), and fibrinopeptide (`FGA`)** orthologs — the exact three proteins in Practice 2 Homework!

### 2. Modern Scale: Bottom-Up LC-MS/MS (Orbitrap)
- Digest purified proteins with **trypsin** (cuts cleanly after `K`/`R`) $\to$ separate peptides by nano-LC $\to$ **electrospray ionization (ESI)** into gas-phase `[M+H]+` ions.
- Inside the spindle-shaped **Orbitrap**, ions oscillate harmonically at axial frequency $\omega = \sqrt{k / (m/z)}$; Fourier transforming the image current measures peptide mass to **`< 2 ppm` accuracy**!
:::

---

# Direct Protein Evidence II: MS/MS Peptide Ladders & Swiss-Prot

Weighing an intact peptide (`MS1`) gives its total mass — but isolating one peptide ion and shattering it by **tandem mass spectrometry (`MS2`)** reads its exact amino-acid order directly.

:::matrix { cols="1.05fr 1fr" gap="28px" }
[[0,0]]
![Orbitrap MS2 b and y Ion Fragmentation Spectrum of Human HBA1](lecture_02_evolutionary_divergence/images/lcms_peptide_ladder.png){width=98 center}

[[0,1]]
### Reading Sequence from $\Delta(m/z)$ Steps
- **Collision-Induced Dissociation (CID / HCD):** Inert gas collisions break the peptide amide backbone cleanly at random bonds, generating two complementary ion ladders:
  - **`b`-ions** (blue): N-terminal prefix fragments (`b_1, b_2, ...`).
  - **`y`-ions** (red): C-terminal suffix fragments (`y_1, y_2, ...`).
- **Exact Residue Readout:** The mass gap between consecutive peaks (`y_4 − y_3 = 97.05 Da` $\to$ `Pro`, `y_5 − y_4 = 147.07 Da` $\to$ `Phe`) uniquely identifies each residue (except isobaric `Leu`/`Ile` at `113.08 Da`!).
- **Why Swiss-Prot Beats TrEMBL:**
  - **Swiss-Prot (`P69905`, `P99999`):** Physically confirmed by MS/MS or Edman evidence, capturing real post-translational cleavages (like `FGA`'s cleaved fibrinopeptide!).
  - **TrEMBL (`A0A...`):** Automatic conceptual translation of genomic `XM_` models — vulnerable to upstream assembly frameshifts or mis-spliced exons!
:::

---

# Orthology, Paralogy & Curated Comparative Archives

High-accuracy sequencing and MS/MS validation alone do **not** guarantee a valid species tree or molecular clock — you must also compare **true orthologs**, never duplicated **paralogs**.

:::matrix { cols="1fr 1fr" gap="26px" }
[[0,0]]
### Orthologs vs. Paralogs (Fitch, 1970)
- **Orthologs** diverge through a **speciation event** (e.g., Human `HBA1` vs. Mouse `Hba-a1`, split `~87 MYA`) $\implies$ their sequence divergence faithfully tracks **species divergence time**!
- **Paralogs** diverge through an ancient **gene duplication** inside one genome (e.g., Human $\alpha$-globin `HBA1` vs. Human $\beta$-globin `HBB`, duplicated `~450 MYA`!).
- **The Comparative Trap:** Accidentally pulling Mouse `HBB` instead of Mouse `HBA1` injects a `450 MYA` duplication distance onto an `87 MYA` fossil branch — destroying both the NJ tree topology and the molecular clock!

[[0,1]]
### How Curated Archives Guard Practice 2
:::matrix { .smaller-table cols="1fr" margin-top: 2px; margin-bottom: 6px; }
[[0,0]]{ .dense }
| Database | Level | Curation & Role in Lecture 2 |
| :--- | :--- | :--- |
| **GenBank** | Raw archive | Unfiltered submissions (e.g., lamprey `U03460`) |
| **RefSeq** | Curated `NC_`/`NM_`/`XM_` | Non-redundant species reference + pinned `.5` versions |
| **UniProt Swiss-Prot** | Reviewed protein | Expert-curated, MS/Edman-verified (`P69905`, `P99999`) |
| **UniProt TrEMBL** | Unreviewed protein | Auto-translated genome models (`A0A...`) |
| **Ensembl Compara** | Gene trees | Distinguishes 1-to-1 orthologs from paralogs |
:::
- **Versioning rule (`NM_000558.5`):** As references are re-polished (`T2T`), gene coordinates update — pinning `.version` keeps comparative results reproducible!
:::

---

# Radiometric Geochronology: Measuring `MYA` Physically

Practice 2's Molecular Clock plots protein distance ($y$-axis) against vertebrate divergence time in **Millions of Years Ago (`MYA`)** ($x$-axis). Where do those geological numbers physically come from?

:::matrix { cols="1.05fr 1fr" gap="28px" }
[[0,0]]
![Radiometric U-Pb and K-Ar Decay Curves Bracketing Practice 2 Fossils](lecture_02_evolutionary_divergence/images/radiometric_fossil_calibration.png){width=98 center}

[[0,1]]
### Mass Spectrometry of Radioactive Isotopes
- Fossils sit inside sedimentary rock, which cannot be dated directly — instead, geochronologists date **volcanic ash beds (tuffs)** sandwiched immediately above and below the fossil layer!
- When molten magma cools into **zircon ($\text{ZrSiO}_4$) crystals**, zircon locks in radioactive Uranium ($^{238}\text{U}$) while chemically rejecting initial Lead ($^{206}\text{Pb} = 0$).
- Over time $t$, parent atoms $P$ decay exponentially into daughter atoms $D$ at known nuclear constant $\lambda = \ln 2 / t_{1/2}$:
  $$\frac{D}{P} = e^{\lambda t} - 1 \quad \Longleftrightarrow \quad t = \frac{1}{\lambda}\ln\left(1 + \frac{D}{P}\right)$$
- **TIMS / ICP-MS isotope mass spectrometers** measure $D/P$ to `< 0.1%` precision — pinning `U–Pb` (`t_{1/2} = 4.47 Gyr`) and `K–Ar / Ar–Ar` (`1.25 Gyr`) strata across `1–4,500 MYA`!
:::

---

# Fossil Calibration & Outgroups (*Tiktaalik* & *Petromyzon*)

Radiometric clocks date the **rock layer** with `< 0.5%` precision — yet biological **divergence times (`MYA`)** still carry wide asymmetric uncertainty that directly impacts Part 3's regression!

:::matrix { cols="1fr 1fr" gap="28px" }
[[0,0]]
<div style="text-align:center;">
  <img src="lecture_02_evolutionary_divergence/images/wiki_tiktaalik_nsf.jpg" alt="Tiktaalik roseae Devonian transitional tetrapod reconstruction" style="max-height:230px; width:auto; border-radius:8px; border:1px solid var(--border-color);">
</div>
<p style="font-size:0.70em; color:var(--muted-color, #64748b); margin:3px 0 8px 0;"><em>Tiktaalik roseae (~375 MYA Devonian lobe-finned transitional fossil) — Zina Deretsky, NSF (Public Domain).</em></p>

### Why Fossils Give Only Hard Minimum Bounds
- Fossilization is extraordinarily rare: the oldest discovered fossil of a lineage must be **younger** than the true genetic speciation split (`ghost lineage` lag).
- Thus a dated fossil sets a **hard minimum bound** (e.g., tetrapod–fish split $\ge 375\text{ MYA}$) plus a wide **soft older uncertainty tail**!
- **Bridge to Part 3:** Error in the $x$-regressor $t_i$ causes **OLS attenuation bias** — systematically flattening the estimated clock slope $\hat{\beta}\_1$!

[[0,1]]
<div style="text-align:center;">
  <img src="lecture_02_evolutionary_divergence/images/wiki_sea_lamprey.jpg" alt="Sea lamprey Petromyzon marinus jawless vertebrate outgroup" style="max-height:230px; width:auto; border-radius:8px; border:1px solid var(--border-color);">
</div>
<p style="font-size:0.70em; color:var(--muted-color, #64748b); margin:3px 0 8px 0;"><em>Sea lamprey (Petromyzon marinus, jawless vertebrate outgroup) — Emery Lee, USFWS (Public Domain).</em></p>

### Fossil-Anchored Outgroup Rooting (`Petromyzon`)
- Remember from Part 3: Neighbor-Joining builds an **unrooted** tree — distance math alone cannot tell which branch is ancestral.
- Paleontology establishes that jawless vertebrates (**agnathans**, represented by sea lamprey *Petromyzon marinus*) diverged **before all jawed vertebrates** (`~563–600 MYA`).
- Including `U03460` (lamprey globin) in Practice 2 supplies the physical **outgroup root** without assuming a strict molecular clock!
:::

---
# MS/MS Peptide Decoder & Fossil Clock Calibration

<div style="float: right; width: 65%; margin: 4px 0 12px 26px;">
  <iframe src="lecture_02_evolutionary_divergence/demo/proteomics_and_fossil_clock_lab.html" title="Orbitrap MS/MS Peptide Decoder and Radiometric Fossil Clock Lab" style="width: 100%; height: 520px; border: 1px solid var(--border-color); border-radius: 10px; background: var(--secondary-bg); display: block;"></iframe>
</div>

### Guided Exploration
1. **Tab 1 — Orbitrap MS/MS `b`/`y`-Ion Decoder**:
   - Start on **HBA1 WT (`MFLSFPTTK`)** and click peaks across the spectrum (or drag **Cleavage Site `k`**) to see exact complementary `b_k` + `y_(n−k)` pairs verify the amino-acid sequence.
   - Switch to **HBA1 Ortholog `F5→V` (`MFLSVPTTK`)**: watch the precursor drop by **`−48.00 Da`** while `b_1..b_4` stay fixed and `b_5..b_8` all shift together — physically pinpointing the exact substituted residue!
2. **Tab 2 — Radiometric Dating & Attenuation Bias**:
   - Set **$^{238}\text{U}\to^{206}\text{Pb}$** to `D/P = 6.0%` (`~375 MYA`, *Tiktaalik* Devonian stratum), then toggle to **$^{40}\text{K}\to^{40}\text{Ar}$** to see how a shorter half-life yields a much younger age at the same `D/P`.
   - Ramp **Fossil Age Uncertainty $\sigma_t$** from `0%` to `30%`: watch the red OLS line flatten relative to the dashed green true slope (**attenuation bias**)!

<button class="demo-btn" style="margin-top: 8px; font-size: 1.05rem; padding: 9px 16px;" onclick="showDemo('lecture_02_evolutionary_divergence/demo/proteomics_and_fossil_clock_lab.html')">⛶ Full-Screen Lab</button>
<div style="clear: both;"></div>

---

# Comparative Genomics Technologies Summary Matrix

How the physical instruments of Lecture 2 complement each other across spatial scale, signal type, and biological deliverables:

:::matrix { cols="1fr" }
[[0,0]]{ .dense }
| Instrument / Method | Physical Observable | Typical Span / Scale | Primary Data Output | Key Limitation / Artifact |
| :--- | :--- | :---: | :--- | :--- |
| **Long-Read Contigs** (`HiFi` / `UL-ONT`) | ZMW pulses / ionic squiggles (`L1`) | `15 kb – >100 kb` | Megabase contigs (`N50 > 20 Mb`) | Unpolished ONT homopolymer frameshifts |
| **Hi-C Proximity Ligation** | Crosslinked 3D chromatin contacts | `10 kb – 250 Mb` | Chromosome-scale scaffolds (`NC_`) | Leaves `NNN` sequence gaps; repeat misjoins |
| **Optical Mapping** (Bionano) | Fluorescent 6-bp motifs in nanochannels | `150 kb – >2 Mb` | Physical scaffold validation maps | No base-level sequence (`A, C, G, T`) |
| **Short-Read Re-Sequencing** (`NovaSeq`) | Clonal 2-color SBS mapped to `NC_` | `2×150 bp`, `30×` WGS | Polished consensus (`QV50`) & cohorts | Reference bias; misses novel large insertions |
| **Full-Length cDNA / `Iso-Seq`** | Spliced poly-A transcripts (`5'`→`3'`) | `0.5 – 15 kb` | Curated `NM_` exons & variable UTRs | Misses unexpressed / tissue-specific genes |
| **Edman & LC-MS/MS** (`Orbitrap`) | Monoisotopic `b`/`y` fragment $m/z$ | `7 – 30 aa` tryptic peptides | Verified **Swiss-Prot** proteins & cleavages | Isobaric `Leu`/`Ile` (`113.08 Da`); low abundance |
| **Radiometric MS** (`U–Pb` / `Ar–Ar`) | Daughter/parent nuclear isotope $D/P$ | `0.1 – 4,500 MYA` | Calibrated volcanic strata & fossil bounds | Hard minimum age only (`ghost lineage` lag) |
:::

> **Systems Principle:** No single instrument delivers a finished comparative genomics dataset — T2T references, verified proteomes, and calibrated evolutionary timelines emerge only by **fusing orthogonal physical measurements**.

---
# Data-Supply & Artifact Traceability Map (Part 2 $\to$ Part 3 & 4)

Every algorithmic choice in Part 3 and every API/parameter in Part 4 traces 1-to-1 back to the physical instruments introduced in Part 2:

:::matrix {cols="1fr" }
[[0,0]]
| Physical / Instrumental Origin (Part 2) | Observable Signature in Data | Algorithmic Solution (Part 3) | Practice 2 / Part 4 Tool |
| :--- | :--- | :--- | :--- |
| **Full-length cDNA captures variable UTRs** | Conserved `CDS` flanked by divergent `5'`/`3'` UTRs | Local Smith–Waterman (zero clamp, free flanks) | `PairwiseAligner(mode="local")` |
| **Unpolished long-read homopolymer indels** | Fake `1–2 bp` frameshifts breaking ORFs | Consensus polishing (`QV50`) + affine Gotoh gaps | Curated RefSeq / Swiss-Prot + `open=-10, ext=-1` |
| **Edman & LC-MS/MS verified proteins** | 20-letter sequences + cleaved fibrinopeptide (`FGA`) | Log-odds `BLOSUM62` + Poisson $d = -\ln(1-p)$ | `UniProt REST` (`Swiss-Prot` `P69905`, `P99999`) |
| **Genome assembly updates & gene models** | `NM_` (cDNA-backed) vs. `XM_` (predicted) + `.ver` | Reproducible ortholog selection (avoid paralogs!) | `Bio.Entrez.efetch` with pinned `NM_000558.5` |
| **Ancient DNA saturation vs. protein stability** | DNA hits $p \to 0.75$ JC69 wall past `~100 MYA` | Protein Poisson clock stays linear past `400+ MYA` | Homework: `CYCS`, `HBA1`, `FGA` protein clocks |
| **Paleontological jawless outgroup split** | *Petromyzon marinus* diverged `~563–600 MYA` | Root unrooted Neighbor-Joining tree without clock | `nj_tree.root_with_outgroup("Petromyzon...")` |
| **Radiometric fossils = hard minimum bounds** | Uncertain $x$-axis `MYA` regressor ($t_i$) | OLS slope attenuation bias & relaxed-clock caveat | `scipy.stats.linregress` diagnostic caveats |
:::

---

# Summary & Bridge to Part 3 (Underlying Algorithms)

:::matrix { .summary cols="1fr 1fr 1fr" gap="22px" }
[[0,0]]{ .blue }
### Reference Assembly
#### Contigs $\to$ T2T Scaffolds
- Repeats (`Alu`, `LINE-1`, SegDups) shatter short reads $\to$ long reads (`HiFi` + `UL-ONT`) jump `N50` to `>50 Mb`
- **Hi-C** ($P(s) \propto s^{-1}$) orders & orients contigs; **Optical Mapping** validates physical distances
- Benchmarks: `N50`/`L50`, `QV`, `BUSCO`

[[0,1]]{ .green }
### Re-Seq, cDNA & MS/MS
#### Curated Orthologs
- **Re-sequencing** (`NovaSeq`) maps cohorts to `NC_` & polishes `QV50` to eliminate fake frameshifts
- **Full-length cDNA** proves `NM_` splices & variable UTRs (vs. predicted `XM_`)
- **Edman & Orbitrap LC-MS/MS** `b`/`y` ladders verify **Swiss-Prot** proteins & cleavages

[[0,2]]{ .orange }
### Orthology & Fossils
#### Calibrating Evolution
- Strictly separate **orthologs** (speciation) from **paralogs** (`HBA1` vs. `HBB` duplication)
- **$\text{U–Pb}$ / $^{40}\text{Ar}/^{39}\text{Ar}$** volcanic strata date fossils as **hard minimum ages** (`MYA`)
- Jawless **sea lamprey** (*Petromyzon*) anchors Practice 2's outgroup root
:::

> **Next up (Part 3 — Underlying Algorithms):** Armed with polished, MS-verified orthologous sequences (`NM_`/`Swiss-Prot`) and radiometrically calibrated vertebrate divergence bounds (`MYA`), we derive the exact **Dynamic Programming**, **Gotoh affine gap**, **BLOSUM62 log-odds**, **Poisson / JC69**, **Neighbor-Joining**, and **Molecular Clock** algorithms that measure evolutionary divergence quantitatively.
