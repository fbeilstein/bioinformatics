:::titlepage
[[top]]
Part 2

[[title]]
Instrumental Methods

[[subcaption]]
Droplet Microfluidics · 10x Chromium · Barcoded Hydrogel Beads · UMIs · Single-Cell Physics
:::

---

# Curriculum & Single-Cell Data-Supply Roadmap

In Lecture 4 we measured **tissue-wide bulk averages** across millions of lysed cells. Single-cell droplet microfluidics partitions individual live cells into nanoliter oil emulsions (**GEMs**) — physically generating the raw `737,280 × 32,738` sparse `PBMC3k` `.mtx` count matrix analyzed in Parts 3 and 4:

:::static-diagram { width=96% center }
{
  "nodes": [
    { "id": "prep", "label": "Ficoll PBMCs /\nDissociated Cells\n(>85% Viable)",    "x": 15,   "y": 35, "width": 155, "height": 70 },
    { "id": "chip", "label": "Flow-Focusing\nOil Chip (GEMs)\nPacked Beads",        "x": 200,  "y": 35, "width": 155, "height": 70, "style": "fill: #2563EB; color: #fff;" },
    { "id": "gem",  "label": "1-nL Reactor:\nLysis + DTT +\nRT & TSO (q≈12%)",     "x": 385,  "y": 35, "width": 160, "height": 70, "style": "fill: #7C3AED; color: #fff;" },
    { "id": "pcr",  "label": "Break Emulsion\nPooled Bulk PCR\n& Fragment",         "x": 575,  "y": 35, "width": 155, "height": 70, "style": "fill: #0891B2; color: #fff;" },
    { "id": "seq",  "label": "Asymmetric SBS\nR1 = CB+UMI\nR2 = 3' cDNA",          "x": 760,  "y": 35, "width": 155, "height": 70, "style": "fill: #D97706; color: #fff;" },
    { "id": "cr",   "label": "Cell Ranger\nWhitelist + UMI\nmatrix.mtx (CSC)",     "x": 945,  "y": 35, "width": 155, "height": 70, "style": "fill: #16A34A; color: #fff;" },
    { "id": "p3",   "label": "Parts 3 & 4:\nKnee · MAD QC\nScrublet · CP10k",      "x": 1130, "y": 35, "width": 160, "height": 70, "style": "fill: #DC2626; color: #fff;" }
  ],
  "links": [
    { "from": "prep", "to": "chip" },
    { "from": "chip", "to": "gem"  },
    { "from": "gem",  "to": "pcr"  },
    { "from": "pcr",  "to": "seq"  },
    { "from": "seq",  "to": "cr"   },
    { "from": "cr",   "to": "p3"   }
  ]
}
:::

:::matrix { .cards cols="1fr 1fr 1fr" gap="18px" }
[[0,0]]{ .purple }
### 1. Microfluidic Encapsulation
Why bulk averages hide cellular heterogeneity, laminar flow (`Re ≪ 1`), and how **close-packed hydrogel beads** break the `36.8%` Poisson recovery ceiling.

[[0,1]]{ .orange }
### 2. In-Droplet Chemistry & Reads
Barcoded bead oligo architecture, `TSO` template switching, why `q ≈ 10–20%` creates **`97%` sparsity**, and asymmetric `R1`/`R2` sequencing geometry.

[[0,2]]{ .green }
### 3. QC Physics & Multiplexing
How membrane rupture drives `MT%` spikes (`2% → 50%`) and ambient soup, **Cell Hashing super-loading**, **CITE-seq / Multiome**, and `PBMC3k` provenance.
:::

---

# Why Single-Cell? The "Fruit Smoothie" Bulk Paradox

Bulk RNA-seq (Lecture 4) blends millions of cells into a single lysate, measuring only the population average $\bar{y}_g = \sum_c \pi_c \mu_{c,g}$ — erasing cellular individuality completely:

:::matrix { cols="1.15fr 0.85fr" gap="26px" }
[[0,0]]
![Bulk Fruit Smoothie Paradox vs Single-Cell Subpopulations](lecture_05_cellular_individuality/images/bulk_vs_single_cell_simpson.png){ width=98% center }

[[0,1]]
### What Bulk Tissue Averages Hide
- **Simpson's paradox in biology:** A `50/50` mix of low-expressing T cells and high-expressing Monocytes yields the **exact same bulk average (`μ = 5.0`)** as a homogeneous intermediate tissue!
- **Rare cell blindness:** A **`2%` drug-resistant tumor subclone** up-regulating a resistance gene `10×` shifts the bulk tissue average by only **`+18%`** — buried beneath biological variance!
- **Three eras of single-cell scaling:**
  1. **FACS Plates (`Smart-seq2`, 2013):** `96–384` cells, full-length transcripts, `~$30–50`/cell.
  2. **Droplet Microfluidics (`10x Chromium`, 2016+):** `1,000–20,000` cells/lane, `~$0.05–0.15`/cell!
  3. **Combinatorial Split-Pool (`Parse` / `SPLiT-seq`):** `100k–1M` fixed cells without microfluidic chips.
:::

---

# Pre-Encapsulation Biology: Ficoll PBMCs, Dissociation & Viability QC

Garbage in, garbage out: most single-cell quality failures (`MT-` ghosts, ambient RNA soup, physical clumps) happen **at the wet bench** before a single cell enters the microfluidic chip:

:::matrix { cols="0.48fr 1.52fr" gap="28px" }
[[0,0]]
<img src="lecture_05_cellular_individuality/images/wiki_ficoll_gradient.png" alt="Ficoll-Paque density gradient tube isolating the PBMC buffy coat" style="max-height:385px; width:auto; display:block; margin:0 auto; border-radius:8px; border:1px solid var(--border-color); background:#ffffff; padding:8px;">

*Ficoll-Paque density gradient (Plasma → **PBMC buffy coat** → Ficoll → dense RBC pellet). Credit: NIH/NIAID BioArt (Ryan Kissinger), Public Domain.*

[[0,1]]
### Preparing Clean Single-Cell Suspensions
- **Blood (`PBMC3k` provenance):** Layering whole blood over **Ficoll-Paque** (`1.077 g/mL`) and centrifuging floats **Peripheral Blood Mononuclear Cells** (T, B, NK, Monocytes) into a sharp buffy-coat band while dense erythrocytes and granulocytes pellet to the bottom.
- **Solid tissues (harder!):** Require mechanical mincing + **enzymatic digestion** (collagenase/trypsin at $37^\circ\text{C}$) — which can shear fragile cells and induce artificial stress genes (`FOS`, `JUN`, `HSP`); **cold-active protease** ($4^\circ\text{C}$) minimizes stress induction.
- **When whole cells fail (`snRNA-seq`):** Frozen biobank tumors, adult brain neurons, and giant cardiomyocytes shatter during dissociation $\implies$ isolate intact **single nuclei** instead (captures unspliced pre-mRNA introns, loses mature cytoplasmic mRNAs & `MT-`!).
- **Mandatory pre-chip QC gates:**
  - **Viability (`>85–90%` live)** via Trypan Blue or AO/PI fluorescence (dead cells leak ambient RNA!).
  - **`40 μm` cell strainer** to strip sticky aggregates (physical doublets before encapsulation!) and precise concentration (`~700–1,200` cells/μL).
:::

---
# Plate-Based FACS (`Smart-seq2`) vs. Droplet Microfluidics (`10x Chromium`)

Before microfluidics dominated single-cell atlases, biologists physically sorted individual cells into 96- or 384-well plates using **Fluorescence-Activated Cell Sorting (FACS)**:

:::matrix { cols="0.92fr 1.08fr" gap="28px" }
[[0,0]]
![Benchtop FACS Flow Cytometer Instrument](lecture_05_cellular_individuality/images/wiki_facs_cytometer.jpg){ width=94% center }

*Benchtop FACS flow cytometer sorting fluorescently labeled single cells by surface markers. Credit: Biol, Public Domain (Wikimedia Commons).*

[[0,1]]
### Two Complementary Single-Cell Architectures
- **FACS Plate-Based (`Smart-seq2` / `Smart-seq3`):**
  - Lasers gate on fluorescent antibodies and deflect **1 cell per microliter well** (`96–384` wells/plate).
  - **Strengths:** Highest sensitivity (`q ≈ 35–45%`, `4,000–8,000` genes/cell), **full-length transcript coverage** (resolves isoforms, SNPs, allele-specific expression), ideal for **rare FACS-purified populations** (`<500` cells).
  - **Limitation:** Microliter reagent volumes per well cost **`$20–50`/cell** — prohibitive for `10,000`-cell atlases.
- **Droplet Microfluidics (`10x Chromium`):**
  - Shrinks each reaction vessel **$1{,}000\times$** from `1 μL` wells down to **`~1 nL` oil droplets** (`1,000–20,000` cells/lane in 15 minutes!).
  - **Trade-off:** Slashes cost **`>100×`** (`~$0.05–0.15`/cell) with built-in **UMIs**, but sequences only the **3' (or 5') transcript tag** at `q ≈ 10–20%`.
:::

---
# Microfluidic Chip Physics: Laminar Flow (`Re ≪ 1`) & Flow-Focusing GEMs

How does a palm-sized plastic microfluidic cartridge partition `10,000` fragile living cells into uniform nanoliter reaction droplets without turbulence or cell shear?

:::matrix { cols="0.96fr 1.04fr" gap="28px" }
[[0,0]]
![NIST PDMS Microfluidic Lab-on-a-Chip Device with Fluidic Inlets](lecture_05_cellular_individuality/images/wiki_nist_chip.jpg){ width=94% center }

*PDMS microfluidic lab-on-a-chip with fluidic inlets converging onto a central microchannel junction. Credit: NIST, Public Domain (Wikimedia Commons).*

[[0,1]]
### Fluid Mechanics at the `50 μm` Scale
- **Laminar flow regime:** In a microchannel of width $D \approx 50\ \mu\text{m}$ with water ($\rho = 10^3\ \text{kg/m}^3$, $\eta \approx 10^{-3}\ \text{Pa}\cdot\text{s}$, speed $v \sim 2\ \text{mm/s}$), the **Reynolds number** is tiny:
$$
\operatorname{Re} = \frac{\rho v D}{\eta} \approx 0.1 \ll 1
$$
  Zero eddies, zero turbulence — cells and beads travel along razor-smooth deterministic streamlines!
- **Flow-focusing emulsification:** Two aqueous streams (**Cells + RT Master Mix** and **Barcoded Gel Beads**) meet immediately before crossing perpendicular **fluorinated oil + biocompatible surfactant** channels.
- **Capillary pinch-off (`Ca ~ 10⁻²`):** Interfacial tension $\gamma$ pinches the aqueous thread into monodisperse **`~50–70 μm` (`~0.1–1 nL`) water-in-oil droplets ("GEMs")** at **`1,000–3,000` droplets/second**, while surfactant prevents droplet coalescence during heating!
:::

---

# Breaking the Double-Poisson Barrier: Close-Packed Hydrogel Beads

If both cells *and* barcoded beads arrived independently as random Poisson processes, single-cell microfluidics would lose **`>63%` of every cell sample** to bead-free droplets!

:::matrix { cols="1.15fr 0.85fr" gap="26px" }
[[0,0]]
![Sub-Poisson Close-Packed Hydrogel Beads vs Random Poisson Rigid Beads](lecture_05_cellular_individuality/images/bead_subpoisson_vs_poisson.png){ width=98% center }

[[0,1]]
### The Hydrogel Close-Packing Breakthrough (10x / inDrop)
- **Random Poisson beads (`Drop-seq` rigid resin):** Even at optimal $\lambda_{\text{bead}} = 1.0$, single-bead occupancy maxes out at $P(1) = e^{-1} = \mathbf{36.8\\%}$ (wasting `36.8%` of cells in 0-bead droplets and `26.4%` in multi-bead collisions!).
- **Close-packed deformable hydrogel beads (`10x Chromium`):** Soft polyacrylamide beads (`~50 μm`) pack tightly wall-to-wall (`~85%` volume fraction) and enter the oil junction like a metronome — achieving **sub-Poisson occupancy (`~82%` exactly 1 bead)**!
- **Diluted cells ($\lambda \approx 0.05$, Poisson):** Keeps conditional multiplets low (`P(≥2 | ≥1) ≈ 2.5%`) while boosting clean singlet recovery to:
$$
R_{\text{cell}} = e^{-\lambda} \cdot P(1\text{ bead}) \approx 0.95 \times 0.82 \approx \mathbf{78\\%} \quad (\text{vs. } 35\\%\text{ Poisson!})
$$
- **Explains `PBMC3k`'s `737k` raw barcodes:** `~95%` of bead-bearing droplets intentionally contain **0 cells** (ambient soup only)!
:::

---

# Anatomy of a Barcoded Gel Bead & Combinatorial Whitelists

Each dissolvable hydrogel bead carries **millions of identical barcoded DNA capture oligos** tethered via cleavable disulfide (`-S-S-`) bonds — giving every droplet its own permanent molecular zip code:

:::static-diagram { width=96% center }
{
  "nodes": [
    { "id": "bead", "label": "Hydrogel\nGel Bead\n(~50 μm)",       "x": 15,   "y": 35, "width": 135, "height": 68 },
    { "id": "ss",   "label": "-S-S-\nDTT-Cleavable\nLinker",        "x": 180,  "y": 35, "width": 145, "height": 68, "style": "fill: #64748B; color: #fff;" },
    { "id": "r1",   "label": "TruSeq Read 1\nPrimer Handle\n(22 nt)","x": 355,  "y": 35, "width": 165, "height": 68, "style": "fill: #0891B2; color: #fff;" },
    { "id": "cb",   "label": "Cell Barcode (CB)\n16 nt (Identical\non 1 Bead)", "x": 550, "y": 35, "width": 180, "height": 68, "style": "fill: #2563EB; color: #fff;" },
    { "id": "umi",  "label": "Random UMI\n10 nt (v2) / 12 nt (v3)\n(Unique / Oligo)", "x": 760, "y": 35, "width": 205, "height": 68, "style": "fill: #7C3AED; color: #fff;" },
    { "id": "dt",   "label": "Poly(dT)₃₀VN\nCaptures 3'\nPoly-A mRNA", "x": 995, "y": 35, "width": 165, "height": 68, "style": "fill: #16A34A; color: #fff;" }
  ],
  "links": [
    { "from": "bead", "to": "ss"  },
    { "from": "ss",   "to": "r1"  },
    { "from": "r1",   "to": "cb"  },
    { "from": "cb",   "to": "umi" },
    { "from": "umi",  "to": "dt"  }
  ]
}
:::

:::matrix { cols="1fr 1fr" gap="28px" }
[[0,0]]
### Combinatorial Bead Whitelists (`737,280` $\to$ `3.68 M`)
- **Cell Barcode (`CB`, identical across one bead):** Synthesized via **split-and-pool** ligation across 96-well plates, guaranteeing every valid bead belongs to a known **error-correctable whitelist** (`737,280` barcodes in `v2` / `PBMC3k`; `3.68 M` in `v3`).
- Any 1-bp sequencing error in `CB` within Hamming distance `1` of a single whitelist entry is automatically rescued by `Cell Ranger`!

[[0,1]]
### Unique Molecular Identifier (`UMI`, unique per oligo!)
- **Every individual oligo** on the same bead receives a **different random degenerate UMI** (`N₁₀` in v2/PBMC3k $\to$ $4^{10} = 1{,}048{,}576$ tags; upgraded to `N₁₂` in v3 $\to$ $4^{12} = 16{,}777{,}216$ tags, **$16\times$** capacity!).
- **Anchored `VN` tail (`V = A/C/G`):** Locks primer annealing squarely at the start of the mRNA 3' poly(A) junction rather than sliding downstream along the homopolymer tail.
:::

---

# Inside the 1-Nanoleter Reactor: Lysis, Bead Dissolution & `TSO`

Once a single cell and a single gel bead are sealed inside a `1 nL` oil GEM droplet, **four chemical reactions execute sequentially** without opening the droplet:

:::static-diagram { width=96% center }
{
  "nodes": [
    { "id": "g1", "label": "1. Sealed GEM\n1 Live Cell +\n1 Gel Bead",          "x": 15,  "y": 35, "width": 165, "height": 68 },
    { "id": "g2", "label": "2. Detergent Lysis\n& DTT Dissolves\nHydrogel Bead", "x": 215, "y": 35, "width": 180, "height": 68, "style": "fill: #2563EB; color: #fff;" },
    { "id": "g3", "label": "3. Poly(dT) + RT\n1st-Strand cDNA\n+ 3' CCC Tail",   "x": 430, "y": 35, "width": 185, "height": 68, "style": "fill: #7C3AED; color: #fff;" },
    { "id": "g4", "label": "4. Template Switch\nrGrGrG TSO Appends\n5' PCR Handle","x": 650, "y": 35, "width": 195, "height": 68, "style": "fill: #D97706; color: #fff;" },
    { "id": "g5", "label": "5. Barcoded cDNA\n[R1][CB][UMI]–cDNA\n–[TSO Handle]","x": 880, "y": 35, "width": 195, "height": 68, "style": "fill: #16A34A; color: #fff;" }
  ],
  "links": [
    { "from": "g1", "to": "g2" },
    { "from": "g2", "to": "g3" },
    { "from": "g3", "to": "g4" },
    { "from": "g4", "to": "g5" }
  ]
}
:::

:::matrix { cols="1fr 1fr" gap="28px" }
[[0,0]]
### Instant Lysis & Primer Flood
- **Detergent (`NP-40`/`Triton`)** immediately dissolves the cell plasma membrane inside the droplet, releasing `~100,000–300,000` poly-A mRNA molecules into the `1 nL` aqueous compartment.
- Simultaneously, **`DTT` (dithiothreitol)** reduces the bead's disulfide (`-S-S-`) crosslinks, **dissolving the entire hydrogel matrix** so millions of barcoded `Poly(dT)` primers diffuse freely in solution!

[[0,1]]
### M-MLV Template Switching (`TSO`)
- At $53^\circ\text{C}$, engineered **M-MLV Reverse Transcriptase** synthesizes 1st-strand cDNA carrying `[CB + UMI]` at its 5' end.
- Upon reaching the mRNA 5' cap, RT exhibits terminal transferase activity, adding **3 untemplated cytosines (`CCC`)**.
- A **Template-Switching Oligo (`TSO`)** ending in three riboguanines (`rGrGrG`) hybridizes to `CCC`, letting RT switch templates and append a universal 5' PCR primer handle to every completed cDNA!
:::

---

# In-Droplet RT Capture Efficiency ($q$) & Technical Sparsity

Even inside an intact single cell containing `~100,000` mRNA molecules, `PBMC3k` recovers only `~2,300` median UMIs (`~800` detected genes out of `32,738` $\implies$ **`97%` exact zeros**). Why?

:::matrix { cols="1.15fr 0.85fr" gap="26px" }
[[0,0]]
![In-Droplet RT Capture Efficiency and Transcript Detection Probability](lecture_05_cellular_individuality/images/capture_efficiency_and_gene_detection.png){ width=98% center }

[[0,1]]
### Binomial Thinning Inside a `1 nL` Droplet
- Incomplete hybridization, RNA secondary structure, RT pausing, and template-switching inefficiency convert only **`q ≈ 10–20%`** of cellular mRNAs into amplifiable barcoded cDNA (`~12%` in `10x v2`, `~22%` in `10x v3`, `~40%` in `Smart-seq2`).
- For a transcript present at $m$ true copies in a cell, the probability of observing **at least one UMI** is:
$$
P(X \ge 1) = 1 - (1 - q)^m \approx 1 - e^{-q m}
$$
- **Low-copy transcription factors (`m = 5` copies):** Under `10x v2` (`q = 12%`), **`53%` of expressing cells read out as exact `0`** — pure technical Poisson thinning, directly matching Part 3's $e^{-\mu}$ zero baseline!
- **Abundant markers (`m ≥ 30` copies, e.g., `CD3D`, `MS4A1`, `LYZ`):** Detected in **`>97%` of cells**, powering Lecture 6's clustering!
:::

---

# Emulsion Breaking, Bulk PCR & Asymmetric `R1`/`R2` Sequencing

Once reverse transcription finishes inside the GEMs, **every cDNA molecule permanently carries its droplet's `[CB + UMI]` address** — eliminating any further need for oil droplets:

:::matrix { cols="1fr 1fr" gap="28px" }
[[0,0]]
### From Emulsion to Indexed Library
1. **Break emulsion:** Recovery agent destabilizes the fluorinated oil interface, pooling all thousands of cells' barcoded cDNAs into **one standard tube**!
2. **Bulk cDNA PCR (`12–14` cycles):** Amplifies picograms of barcoded single-cell cDNA into nanograms (PCR bias is safely reversed later by collapsing UMIs!).
3. **Enzymatic fragmentation & 3'-end selection:** Chops full-length cDNAs down to `~350–450 bp` fragments, ligating Illumina Read 2 (`P7`) adapters — keeping **only the 3'-terminal fragment** still attached to `[R1][CB][UMI]`!

[[0,1]]
### Asymmetric Paired-End Read Anatomy
| Read | Length | Physical Content Sequenced |
| :--- | :---: | :--- |
| **Read 1 (`R1`)** | **`26–28 bp`** | **`[16-bp Cell Barcode] + [10/12-bp UMI]` ONLY!** |
| **Read 2 (`R2`)** | **`90–98 bp`** | **3'-end transcript cDNA** (aligned to genome!) |
| **`i7` / `i5` Index** | `8–10 bp` | Sample / lane index (`-1`, `-2` suffix in `barcodes.tsv`) |

- **Critical blind spot of 3' droplet RNA-seq:** Because `R2` only covers `~300 bp` upstream of the poly(A) tail, **3' chemistry cannot read 5' mutations, distant splice exons, or TCR/BCR `V(D)J` receptors** (which require **10x 5' chemistry**, putting `[CB + UMI]` on the `TSO` instead of `Poly(dT)`!).
:::

---
# Droplet Encapsulation, Bead Packing & Capture Saturation

<div style="float: right; width: 65%; margin: 4px 0 12px 26px;">
<iframe src="lecture_05_cellular_individuality/demo/microfluidic_droplet_lab.html" title="Interactive Microfluidic Droplet Encapsulation, Bead Packing, and Capture Saturation Lab" style="width: 100%; height: 525px; border: 1px solid var(--border-color); border-radius: 10px; background: var(--secondary-bg); display: block;"></iframe>
</div>

### Guided Exploration
- **Tab 1 (Sub-Poisson Beads × Poisson Cells):**
  - Start on **Close-Packed Hydrogel (`82%` 1-bead)** at `λ = 0.05` (`78.0%` cell recovery, `2.5%` conditional multiplets, `84%` bead-only ambient-soup droplets — matching `PBMC3k`!).
  - Toggle **Random Poisson Beads (`36.8%`)**: watch cell capture recovery plummet from **`78.0%` down to `35.0%`** while `Cell Lost (0B)` jumps above `1.8%` of all droplets!
  - Click **Super-Load (`λ = 0.25`)**: watch recovered singlets jump $4\times$ while conditional multiplets spike to **`12.0%`**.
- **Tab 2 (RT Capture $q$ & Saturation):**
  - Click across **Drop-seq (`5%`) $\to$ 10x v2 (`12%`) $\to$ 10x v3 (`22%`) $\to$ Smart-seq2 (`40%`)** at `m = 5` copies to watch technical zeros plunge from `77.4%` to `7.8%`, and drag `R` past `50k` reads/cell to see diminishing UMI returns!

<button class="demo-btn" onclick="window.open('lecture_05_cellular_individuality/demo/microfluidic_droplet_lab.html', '_blank')">Open Fullscreen ↗</button>

<div style="clear: both;"></div>

---

# Sequencing Saturation & Optimal Read Depth per Cell

Because each cell's droplet captured only a **finite pool** $M = q \cdot m_{\text{total}}$ of barcoded cDNA molecules before bulk PCR (`~4,000` in a resting T cell; `~16,000` in a large monocyte), sequencing deeper obeys exact finite-pool saturation:

:::matrix { cols="1.15fr 0.85fr" gap="26px" }
[[0,0]]
![Single-Cell PCR Duplicate Sequencing Saturation Curve](lecture_05_cellular_individuality/images/sequencing_saturation_curve.png){ width=98% center }

[[0,1]]
### `Cell Ranger` Sequencing Saturation Metric
- Given $R$ mapped reads per cell drawing from $M$ unique barcoded cDNA molecules, expected distinct UMIs and **Sequencing Saturation** are:
$$
U(R) = M\left(1 - e^{-R / M}\right), \qquad \text{Sat}(R) = 1 - \frac{U(R)}{R}
$$
- **Practical depth rule (`20k–50k` reads/cell):**
  - At `~30,000` raw reads/cell, resting lymphocytes already reach **`~87%` saturation** (`87%` of additional reads are PCR duplicates of already-seen UMIs!).
  - `PBMC3k` was sequenced deeply (`~69,000` reads/cell $\implies$ `94%` saturation on lymphocytes, `77%` on large monocytes).
- **Budget lesson:** Beyond `~50k` reads/cell, spending extra sequencing dollars discovers almost zero new UMIs — **profile more cells or more biological donors instead**!
:::

---
# Physical Origin of the `MT-` Apoptosis Signal & Ambient RNA Soup

Practice 5 Homework Task 5 (Q3) asks: *"What biological event causes a cell to have `50%` mitochondrial RNA in a droplet microfluidics experiment?"* The answer lies in **organelle size vs. soluble mRNA diffusion**:

:::matrix { cols="0.90fr 1.10fr" gap="28px" }
[[0,0]]
![Transmission Electron Micrograph of Mammalian Mitochondria](lecture_05_cellular_individuality/images/wiki_mitochondria_tem.jpg){ width=92% center }

*Transmission electron micrograph of double-membrane mitochondria (~0.5–1 μm diameter with dense cristae). Credit: Louisa Howard, Public Domain (Wikimedia Commons).*

[[0,1]]
### Asymmetric Cytoplasmic Leakage During Apoptosis
1. **Intact cell (`~2% MT-`):** Nuclear-encoded cytoplasmic mRNAs outnumber the **13 mitochondrial-encoded (`MT-`) mRNAs** by `~50:1` inside a healthy PBMC.
2. **Membrane rupture (dissociation shear or apoptosis):** Perforation of the plasma membrane lets tiny, soluble **cytoplasmic mRNA molecules (`~10–30 nm`)** diffuse rapidly out into the suspension buffer!
3. **Mitochondrial retention:** Bulky, double-membrane **`~0.5–1 μm` mitochondria** remain physically trapped inside the ruptured cell's collapsed actin/tubulin cytoskeleton!
4. **Two simultaneous artifacts in `PBMC3k`:**
   - The dying cell's droplet loses cytoplasmic UMIs while retaining its `MT-` pool $\implies$ **`pct_counts_mt` explodes (`2% → 50%`)**!
   - All the leaked cytoplasmic + ruptured-organelle RNA floods the suspension buffer, turning empty `1 nL` droplets into **ambient RNA soup** (`6.62% MT-`, $3\times$ higher than intact cells!).
:::

---

# Quantitative Leakage Curve: From Intact Cell (`2%`) to Husk (`50%`)

Modeling cytoplasmic loss with a simple two-compartment mass balance reproduces the exact `PBMC3k` QC numbers observed in Parts 3 and 4:

:::matrix { cols="45/55" gap="5px" }
[[0,0]]
![Apoptotic Cytoplasmic Leakage Driving Non-Linear MT Percentage Spike](lecture_05_cellular_individuality/images/ambient_soup_and_mt_leakage.png){ width=98% center }

[[0,1]]
### Two-Compartment Dilution Physics
- Let intact baseline mitochondrial share be $p_0$ (`2.0%` in PBMCs). When fraction $f_{\text{leak}}$ of soluble cytoplasmic mRNA escapes while trapped mitochondria stay intact:
$$
\text{MT}\\%(f_{\text{leak}}) = \frac{p_0}{p_0 + (1 - p_0)(1 - f_{\text{leak}})} \times 100\\%
$$
- **Exact physical calibration on `PBMC3k`:**
  - `f_leak = 0%` $\implies$ **`2.0% MT`** (intact healthy lymphocyte)
  - `f_leak = 56%` $\implies$ **`4.43% MT`** (exact `PBMC3k` 3-MAD threshold — matching Part 3's observed `-45.6%` median UMI drop in flagged cells!)
  - `f_leak = 98%` $\implies$ **`50.5% MT`** (ruptured apoptotic husk — Homework Q3!)
- **Tissue-specific warning:** Metabolically active **cardiomyocytes or renal tubule cells** have high healthy baselines (`p₀ = 8–15%`) — explaining why **dynamic per-dataset MAD** beats hard-coded `MT > 5%` cutoffs!
:::

---
# Super-Loading, Cell Hashing (HTOs) & Genetic Multiplexing (`demuxlet`)

A single `10x Chromium` lane costs `~$2,000–2,500` in microfluidic reagents alone. Under standard unhashed loading (`5k–10k` cells), loading `25,000` cells would poison **`20%`** of all droplets with doublets. **Sample multiplexing breaks that economic wall:**

:::matrix { cols="50/50" gap="5px" }
[[0,0]]
![Super-Loading Economics with Cell Hashing HTO and Donor Multiplexing](lecture_05_cellular_individuality/images/superloading_hashing_economics.png){ width=98% center }

[[0,1]]
### How Physical Multiplexing Resolves Doublets
- **Cell Hashing (`HTOs`):** Before pooling $S$ samples, stain each sample with a distinct **poly-A DNA-barcoded antibody** targeting ubiquitous surface proteins (`β2M`/`CD298`) or lipid membrane tags (`CellPlex`).
- **Genetic Demultiplexing (`demuxlet` / `souporcell`):** Pool $S$ **genetically distinct human donors** into one lane — naturally occurring SNPs inside `R2` reads identify each cell's donor with zero extra wet-lab reagents!
- **Exact doublet-catching math:** Among $S$ equal-share samples, fraction $\frac{S - 1}{S}$ of all physical doublets carry **two distinct sample tags/genotypes** and are cleanly discarded!
  - At `25,000` cells (`20%` raw doublets) with **`S = 8` samples**: `87.5%` of doublets are caught physically, yielding **`20,000` clean singlets** with only **`3.0%` hidden intra-sample doublets** — slashing lane reagent cost **$8\times$** (`$275/sample`) while eliminating lane batch effects!
:::

---

# Multimodal Droplets: `CITE-seq` Surface Proteins & `10x Multiome`

Because every gel bead captures poly-A sequences inside each `1 nL` compartment, modern single-cell assays measure **multiple molecular layers simultaneously** from the exact same cell:

:::matrix { cols="0.92fr 1.08fr" gap="28px" }
[[0,0]]
![3dmol](lecture_05_cellular_individuality/structures/tn5_1muh.pdb){width=100% height=365px style=cartoon color=spectrum pocket="97,188,326:crimson:0.45" zoomTo=all spin=false bg=#f8fafc border-radius: 10px; border: 1px solid var(--border-color);}

*Interactive 3D: Dimeric **Tn5 Transposase** gripping cleaved transposon-end DNA (PDB `1MUH`, DDE catalytic pocket `97/188/326` in crimson) — the molecular motor of `10x Multiome` `scATAC-seq` (drag to rotate, scroll to zoom).*

[[0,1]]
### Measuring Two Modalities Inside One Droplet
- **`CITE-seq` (Surface Proteins + mRNA):**
  - Stain live PBMCs with a cocktail of `50–200` monoclonal antibodies (`CD4`, `CD8`, `CD19`, `CD14`), each conjugated to a **unique Antibody-Derived Tag (`ADT`) ending in a poly-A tail**.
  - Inside the droplet, the same `Poly(dT)` gel-bead oligos capture **both cellular mRNAs and surface ADTs** — resolving immune subtypes even when low-copy receptor mRNAs suffer `80%` technical dropout!
- **`10x Multiome` (`scATAC-seq` + `scRNA-seq`):**
  - Intact isolated **nuclei** are first incubated in bulk with hyperactive **Tn5 transposase** loaded with sequencing adapters, which cuts and tags **open accessible chromatin** (promoters & enhancers).
  - Transposed nuclei are then partitioned on a Chromium chip whose gel beads carry **dual capture oligos** (`Poly(dT)` for nuclear mRNA + `Spacer` for transposed ATAC fragments) — directly linking cis-regulatory enhancers to target gene transcription in the exact same cell!
:::

---
# Mitochondrial Leakage & Super-Loading Hashing Lab

<div style="float: right; width: 65%; margin: 4px 0 12px 26px;">
<iframe src="lecture_05_cellular_individuality/demo/apoptosis_leakage_hashing_lab.html" title="Interactive Mitochondrial Apoptotic Leakage and Cell Hashing Super-Loading Lab" style="width: 100%; height: 525px; border: 1px solid var(--border-color); border-radius: 10px; background: var(--secondary-bg); display: block;"></iframe>
</div>

### Guided Exploration
- **Tab 1 (Apoptotic Cytoplasmic Leakage):**
  - Click **PBMC3k 3-MAD Border (`f_leak = 56%`)**: see why losing just over half of cytoplasmic mRNA pushes `pct_counts_mt` right to **`4.43%`** while dropping retained UMIs by half!
  - Click **Apoptotic Husk (`f_leak = 98%`)**: watch `MT%` spike to **`50.5%`** (Homework Task 5 Q3) as the cytoplasm drains out while mitochondria remain trapped.
  - Click **Cardiomyocyte (`MT₀ = 12%`)**: notice an intact, `0%`-leaked heart cell would be wiped out by a naive hard-coded `5%` cutoff!
- **Tab 2 (Cell Hashing Super-Loading Optimizer):**
  - Compare **Unhashed Super-Load (`25k`, `S=1`)** (`20.0%` hidden doublets, `$2,200/sample`) against **8-Plex HTO (`25k`, `S=8`)**: **`4,375` inter-sample doublets** are physically caught, hidden doublets plunge to **`3.0%`**, and reagent cost drops to **`$275/sample`**!

<button class="demo-btn" onclick="window.open('lecture_05_cellular_individuality/demo/apoptosis_leakage_hashing_lab.html', '_blank')">Open Fullscreen ↗</button>

<div style="clear: both;"></div>

---
# Case Study: 10x Genomics Human `PBMC3k` Provenance

:::matrix { cols="39/60" gap="5px" }
[[0,0]]
![Scanning Electron Micrograph of Human Blood Cells Including Leukocytes and Erythrocytes](lecture_05_cellular_individuality/images/wiki_blood_cells_sem.jpg){ width=84% center }

*Scanning electron micrograph of human peripheral blood showing spherical microvilli-covered leukocytes (PBMCs), discoid erythrocytes, and platelets. Credit: Bruce Wetzel & Harry Schaefer (NCI/NIH), Public Domain.*

[[0,1]]
Everything in Parts 3 and 4 runs on the landmark **10x Genomics Human `PBMC3k`** raw dataset (`pbmc3k_raw_gene_bc_matrices.tar.gz`) — tracing its exact physical instrument settings explains every number in your `AnnData` object:

### Exact Physical Fingerprint of `PBMC3k`
- **Sample & Isolation:** Peripheral Blood Mononuclear Cells from one healthy human donor purified via **Ficoll-Paque** density gradient (removing RBCs & granulocytes; retaining T cells, B cells, NK cells, Monocytes, and residual platelets).
- **Instrument & Chemistry:** `10x Genomics Chromium` 3' single-cell assay (`hg19` reference, `32,738` genes, **`737,280` bead barcode whitelist**, **`10-nt` UMI** — the exact `L = 10` in Practice 5 Homework Task 4!).
- **Sequencing & Yield:** Multiplexed Illumina NextSeq (`~69,000` raw reads/cell, `>85%` saturation), yielding **`2,700` called cells** (`2,708` at `>500` UMIs), **`~2,300` median UMIs/cell**, **`~800` median genes/cell**, and **`2.03%` median `MT-`** (`99.988%` raw sparsity; `97%` cell sparsity).
- **Direct link to Lecture 6:** After Part 3/4 removes empty droplets, `95` high-`MT-` apoptotic cells (`>4.43%`), and `33` `Scrublet` doublets, these `~2,600` clean PBMCs become the exact immune atlas clustered via PCA, UMAP, and Leiden in Lecture 6!
:::

---
# Single-Cell Transcriptomics Platforms Comparison Matrix

Choosing the right single-cell instrument balances **cell throughput**, **transcript length**, **capture efficiency ($q$)**, **sample state (fresh vs. frozen)**, and **budget per cell**:

:::matrix {cols="1fr"}
[[0,0]]
| Single-Cell Platform | Partitioning Physics | Cells / Run | Coverage | Capture $q$ | UMIs | Cost / Cell | Best Scientific Use Case |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| **10x Chromium 3' (v3)** | Close-packed hydrogel GEMs | `1k–20k` / lane | 3' tag (`~300 bp`) | `~20–25%` | **12-nt** | **`$0.10–0.25`** | Tissue atlases, immune profiling (`PBMC3k`), cell-type DE |
| **10x Chromium 5' + V(D)J** | Close-packed hydrogel GEMs | `1k–20k` / lane | 5' tag + full TCR/BCR | `~18–22%` | **10-nt** | `$0.15–0.30` | Clonal **T/B-cell receptor** repertoires & 5' TSS mapping |
| **Single-Nucleus (`snRNA-seq`)** | Isolated nuclei in GEMs | `1k–20k` / lane | 3' exons + **introns** | `~10–15%` | **12-nt** | `$0.15–0.30` | **Frozen biobank tissues**, adult brain, heart muscle |
| **Smart-seq2 / Smart-seq3** | **FACS** 1 cell / plate well | `96–384` / plate | **Full-length** | **`~35–45%`** | Yes (v3) | `$15–45` | Rare FACS-sorted cells, **alternative splicing**, SNPs |
| **Split-Pool (`Parse`/`SPLiT-seq`)** | Fixed cells as own micro-reactors | **`100k–1M`** | 3' / whole-body | `~10–15%` | Yes | **`$0.01–0.05`** | Massive multi-donor/perturbation screens (no chip!) |
| **10x Multiome (`RNA+ATAC`)** | **Tn5**-tagmented nuclei in GEMs | `1k–10k` / lane | Nuclear mRNA + ATAC | `~12–18%` | **12-nt** | `$0.40–0.80` | Linking **open chromatin enhancers** to gene expression |
:::

> **Looking ahead to Lecture 6:** Once droplet microfluidics and Part 3 QC deliver a clean, log-normalized `2,600 × 2,000` HVG expression matrix, Lecture 6 unlocks its biological geometry via **PCA, k-NN neighborhood graphs, Leiden community detection, UMAP, and pseudotime trajectories**!

---
# Artifact-to-Algorithm Traceability Map (Part 2 $\to$ Part 3 & 4)

Every data structure, statistical threshold, and homework exercise in Parts 3 and 4 directly compensates for a specific physical mechanism of droplet microfluidics:

:::matrix {cols="1fr"}
[[0,0]]
| Part 2 Physical / Wet-Lab Mechanism | Observable Signature in `PBMC3k` | Exact Part 3 Algorithm & Part 4 `Scanpy` Step |
| :--- | :--- | :--- |
| **`737,280` bead whitelist (`95%` cell-free)** | `99.988%` raw matrix zeros (`89.9 GB` dense) | **`scipy.sparse` CSC/CSR** (`22.3 MB` RAM, `4,034×` savings) |
| **`100×` cell-packet vs. ambient-soup gap** | Sharp cliff on barcode rank plot (`1,775 → 89`) | **Knee plot ($m/10$)** & **`EmptyDrops`** Dirichlet–Multinomial test |
| **Dissociation membrane rupture + `1 μm` MT** | Cytoplasm leaks (`-46%` UMIs); `MT%` spikes (`2→50%`) | **One-sided `3 × 1.4826 × MAD`** (`4.43%` cutoff, `50%` breakdown) |
| **Diluted Poisson cell loading ($\lambda \approx 0.05$)** | `~2.5%` co-encapsulated multiplets (`2×` UMIs/genes) | **Two-sided log-5-MAD**, **`Scrublet` $k$-NN**, or **Cell Hashing (HTO)** |
| **In-droplet RT efficiency (`q ≈ 10–20%`)** | `97%` cell-matrix zeros (`m=5` $\implies$ `53%` dropout) | **Poisson $e^{-\mu}$** technical baseline vs. **NB** excess-zero biology |
| **Pre-PCR `10/12-nt` UMI + bulk PCR** | `~69k` reads/cell collapse to `~2.3k` unique UMIs | **UMI deduplication**, directional Hamming-1 merge, & occupancy $\hat{k}$ |
| **$30\times$ cell-to-cell capture depth variance** | Raw cell totals span `506` to `15,844` UMIs | **In-place `CP10k` + `log1p`** (preserving exact `0 → 0` sparsity!) |
:::

---

# Summary & Bridge to Part 3 (Underlying Algorithms)

:::matrix { .summary cols="1fr 1fr 1fr" gap="20px" }
[[0,0]]{ .purple }
### Microfluidic Physics
#### Chips & Hydrogel Beads
- Bulk averages mask cellular subtypes
- Laminar flow ($\text{Re} \sim 0.1$) pinches `~1 nL` oil **GEMs**
- **Close-packed hydrogel beads (`82%` 1-bead)** beat `36.8%` Poisson cap
- Diluted cells ($\lambda \approx 0.05$) $\implies$ `95%` empty droplets (`737k` raw!)

[[0,1]]{ .orange }
### In-Droplet Chemistry
#### Barcodes, RT & Reads
- Oligo: `[R1]–[16-nt CB]–[10/12-nt UMI]–[Poly(dT)]`
- Lysis + `DTT` bead melt + M-MLV `TSO`
- `q ≈ 10–20%` RT capture $\implies$ **`97%` zeros**
- Asymmetric SBS: **`R1` = `CB+UMI`**, **`R2` = 3' cDNA**
- Sweet spot: **`20k–50k` reads/cell**

[[0,2]]{ .green }
### QC & Extensions
#### Leakage, HTOs & `PBMC3k`
- Membrane shear leaks cytoplasm $\implies$ trapped `~1 μm` MT spikes **`2% → 50%`** + ambient soup
- **Cell Hashing / `demuxlet`** unlocks `25k` super-loading (`3%` hidden doublets)
- **`CITE-seq`** & **`10x Multiome` (Tn5)**
- **`PBMC3k`:** Ficoll PBMCs, `2,700` cells, `10-nt` UMI
:::

> **Bridge to Part 3 (Underlying Algorithms):** Now that we understand the exact microfluidic physics that turned a tube of Ficoll-isolated human PBMCs into `737,280` sparse bead barcodes containing intact cells, ambient soup, ruptured `MT-` ghosts, and Poisson doublets, Part 3 derives the quantitative algorithms (**CSC/CSR sparse indexing**, **`EmptyDrops`**, **robust `1.4826` MAD filtering**, **`Scrublet` $k$-NN doublet scoring**, **UMI occupancy inversion**, and **sparsity-preserving `CP10k + log1p`**) that purify `PBMC3k` for manifold learning!
