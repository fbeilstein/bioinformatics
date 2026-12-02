:::titlepage
[[top]]
Part 2

[[title]]
Instrumental Methods

[[subcaption]]
Whole-Tissue Profiling · Combinatorial Indexing · Spatial Transcriptomics · Lineage & Perturb-seq
:::

---

# Curriculum & Whole-Tissue State-Space Roadmap

Lecture 5 zoomed into **how one single cell is barcoded inside a 1-nL droplet**. Mapping a complex **whole-organ state space** (Waddington's epigenetic landscape) requires scaling across cell abundance, dissociation integrity, physical time, native spatial coordinates, and causal genetics:

:::static-diagram { width=96% center }
{
  "nodes": [
    { "id": "org",  "label": "Intact Solid Organ\n(ECM, Niches,\n50+ Cell Types)",     "x": 15,   "y": 35, "width": 155, "height": 70 },
    { "id": "diss", "label": "Dissociation vs.\nsnRNA-Seq & Flex\n(Zero Stress!)",      "x": 200,  "y": 35, "width": 155, "height": 70, "style": "fill: #2563EB; color: #fff;" },
    { "id": "spl",  "label": "Split-Pool Atlases\nWᴿ Barcodes\n(10⁵–10⁶ Cells)",       "x": 385,  "y": 35, "width": 160, "height": 70, "style": "fill: #7C3AED; color: #fff;" },
    { "id": "time", "label": "Physical Time:\nRNA Velocity, 4sU\n& CRISPR Scars",       "x": 575,  "y": 35, "width": 160, "height": 70, "style": "fill: #0891B2; color: #fff;" },
    { "id": "sp",   "label": "Spatial Mapping:\nVisium HD, MERFISH\n& Xenium FFPE",     "x": 765,  "y": 35, "width": 165, "height": 70, "style": "fill: #D97706; color: #fff;" },
    { "id": "pert", "label": "Causal GRNs:\nPerturb-seq (MOI)\n& Organ Harmoniz.",      "x": 960,  "y": 35, "width": 160, "height": 70, "style": "fill: #16A34A; color: #fff;" },
    { "id": "p3",   "label": "Parts 3 & 4:\nHVGs · PCA · Leiden\nUMAP · PAGA · DPT",    "x": 1150, "y": 35, "width": 160, "height": 70, "style": "fill: #DC2626; color: #fff;" }
  ],
  "links": [
    { "from": "org",  "to": "diss" },
    { "from": "diss", "to": "spl"  },
    { "from": "spl",  "to": "time" },
    { "from": "time", "to": "sp"   },
    { "from": "sp",   "to": "pert" },
    { "from": "pert", "to": "p3"   }
  ]
}
:::

:::matrix { .cards cols="1fr 1fr 1fr" gap="18px" }
[[0,0]]{ .purple }
### 1. Whole-Organ Scale & Integrity
Why catching `<0.1%` rare stem cells demands $10^5$–$10^6$-cell atlases (`Split-Pool` / `Flex`) and why warm digestion breaks solid-organ stoichiometry.

[[0,1]]{ .orange }
### 2. Physical Time & Tissue Space
Why static snapshots need **RNA velocity**, **`4sU` pulse labeling**, and **Spatial Transcriptomics (`Visium HD`, `MERFISH`, `Xenium`)** to restore time & `(x, y)` niches.

[[0,2]]{ .green }
### 3. Causal Perturbations & Atlases
Testing Waddington barriers directly with **CRISPR lineage scars** & pooled **`Perturb-seq`**, plus harmonizing multi-donor *Human Cell Atlas* cohorts.
:::

---
# From Blood Tubes to Solid Organs: The Whole-Tissue Challenge

Peripheral blood (`PBMC3k`, Lecture 5) is uniquely forgiving because leukocytes already float freely in plasma. Profiling an **intact solid organ** introduces three formidable physical barriers:

:::matrix { cols="0.86fr 1.14fr" gap="28px" }
[[0,0]]
![Confocal Fluorescence Microscopy of Whole Zebrafish Brain](lecture_06_cellular_state_spaces/images/wiki_zebrafish_brain_confocal.jpg){ width=88% center }

*Longitudinal confocal fluorescence scan of an intact vertebrate brain showing structured anatomical niches and neural tracts. Credit: Micro.Cosmonauta, CC BY-SA 4.0 (Wikimedia Commons).*

[[0,1]]
### Three Physical Barriers of Solid-Organ Atlases
1. **Extracellular Matrix (ECM) & Fragility:** Neurons extend meter-long axons; cardiomyocytes are `>100 μm` multinucleated cylinders; adipocytes float and burst — harsh enzymatic digestion selectively destroys the very parenchymal cells defining the organ!
2. **Extreme Rare-Cell Dynamic Range:** An adult organ spans **`50–200+` cell states** where critical adult stem cells, tissue-resident dendritic cells, or drug-resistant tumor clones represent **`0.02%–0.5%`** of total cells.
3. **Lost Space & Lost Time:** Turning an organ into a droplet suspension erases **native `(x, y, z)` cell–cell neighborhoods** AND freezes development into a **single static snapshot** with no directional time arrow!
:::

---
# Rare-Cell Sampling Math: Why Organ Atlases Need $10^5$–$10^6$ Cells

Practice 6 Homework Task 5 investigates the **smallest ("mystery") Leiden cluster** in `PBMC3k` (megakaryocytes/platelets & dendritic cells at `<1%` abundance). How many total cells $N$ must an atlas profile to reliably discover a rare state at frequency $p$?

:::matrix { cols="50/50" gap="26px" }
[[0,0]]
![Whole-Organ Rare-Cell Binomial Sampling Power Curve](lecture_06_cellular_state_spaces/images/rare_cell_atlas_sampling.png){ width=98% center }

[[0,1]]
### Exact Binomial Atlas Power Calculation
- Drawing $N$ cells independently from a tissue containing a rare subtype at fraction $p$, the probability of capturing **at least $m$ cells** is:
$$
P(X \ge m) = 1 - \sum_{k=0}^{m-1} \binom{N}{k} p^k (1 - p)^{N - k} \ge 0.95
$$
- **Real biological regimes (`95%` confidence):**
  - **`PBMC3k` (`2,608` cells):** Barely captures `≥10` cells of a `0.6%` subtype (`Megakaryocytes` / `DCs`, Homework Task 5) — completely blind below `0.2%`!
  - **1× `10x` Lane (`10,000` cells):** Reliably clusters `≥25` cells down to `~0.35%`.
  - **Bone Marrow HSCs (`p = 0.05%`):** Needs **`67,500` cells** for `25` HSCs (`~169k` for `0.02%` ultra-rare niches!) — driving the leap to **Split-Pool** and **`10x Flex`** mega-atlases!
:::

---

# Solid-Tissue Dissociation Bias vs. `snRNA-seq` & `10x Flex`

Before running HVG selection and Leiden clustering (Part 3), remember that **enzymatic tissue dissociation at $37^\circ\text{C}$** actively rewrites both tissue composition and cellular gene expression:

:::matrix { cols="1.15fr 0.85fr" gap="26px" }
[[0,0]]
![Solid-Tissue Warm Dissociation Bias vs Flash-Frozen snRNA-Seq and Flex](lecture_06_cellular_state_spaces/images/dissociation_bias_vs_snrna.png){ width=98% center }

[[0,1]]
### Two Artifacts of Warm (`37°C`) Enzymatic Digestion
- **1. Compositional distortion:** Fragile parenchymal cells (cortical neurons, hepatocytes, adipocytes) shatter during collagenase/trypsin digestion (`52% → 11%`!), artificially inflating resilient fibroblasts & immune cells `3–5×`!
- **2. Immediate-Early Stress Genes (`IEGs`):** Sitting `30–60 min` at $37^\circ\text{C}$ activates **`FOS`, `JUN`, `EGR1`, `HSPA1A`** inside stressed cells — fabricating **fake stress Leiden clusters**!
- **Three wet-lab rescues:**
  - **Cold-active protease ($4^\circ\text{C}$):** Halts mammalian transcription during digestion.
  - **Flash-frozen `snRNA-seq`:** Mechanical Dounce lysis recovers **unbiased intact nuclei** from frozen biobank brains/hearts (rich in unspliced introns!).
  - **Fixed Probe Hybridization (`10x Flex`):** Paraformaldehyde (PFA/FFPE) freezes native mRNA *immediately* at collection before dissociation!
:::

---

# Scaling Beyond Droplets: Combinatorial Split-Pool Math ($W^R$)

Running `20` separate `10x Chromium` lanes to reach `200,000` cells costs **`~$45,000`** in microfluidic chips alone. **Combinatorial Split-Pool Indexing (`sci-RNA-seq3`, `Parse Evercode`)** scales to **`1,000,000+` cells** using standard 96-well plastic plates — **zero microfluidics!**

:::matrix { cols="1.15fr 0.85fr" gap="26px" }
[[0,0]]
![Combinatorial Split-Pool Indexing W-to-the-R Barcode Collision Scaling](lecture_06_cellular_state_spaces/images/combinatorial_splitpool_scaling.png){ width=98% center }

[[0,1]]
### Exponential Barcode Space Without Chips
- Passing fixed cells sequentially through $R$ rounds of splitting into $W$-well plates (ligation/RT of round-specific barcodes) assigns every cell a **combinatorial barcode path** out of $B = W^R$ possibilities:
  - `R = 2` (`96²`): `9,216` paths $\implies$ saturates immediately (`66%` collisions at `10k` cells!).
  - `R = 3` (`96³`): **`884,736`** paths $\implies$ `<5.5%` collisions up to `50,000` cells!
  - `R = 4` (`96⁴`): **`84.9 million`** paths $\implies$ even **`1,000,000` cells** experience only **`1.17%`** barcode collisions!
- **Exact collision law:**
$$
P_{\text{coll}}(N, B) = 1 - \left(1 - \frac{1}{B}\right)^{N - 1} \approx 1 - e^{-N / B}
$$
:::

---

# Inside Combinatorial Indexing: Fixed Cells as Own Micro-Reactors

How can millions of fixed cells receive distinct barcodes inside ordinary tubes without cross-contaminating each other's RNA? **Each formaldehyde-fixed, permeabilized cell acts as its own physical reaction compartment!**

:::static-diagram { width=96% center }
{
  "nodes": [
    { "id": "fix", "label": "Fixed Permeabilized\nCells / Nuclei\n(Own Micro-Reactor!)", "x": 15,  "y": 35, "width": 175, "height": 68 },
    { "id": "r1",  "label": "Round 1 (96 wells)\nIn-Cell RT + UMI\nAdds Barcode BC1",  "x": 225, "y": 35, "width": 175, "height": 68, "style": "fill: #2563EB; color: #fff;" },
    { "id": "p1",  "label": "Pool & Mix\nRandomize Cells",                              "x": 435, "y": 42, "width": 135, "height": 54, "style": "fill: #64748B; color: #fff;" },
    { "id": "r2",  "label": "Round 2 (96 wells)\nIn-Cell Ligation\nAdds Barcode BC2",  "x": 605, "y": 35, "width": 175, "height": 68, "style": "fill: #7C3AED; color: #fff;" },
    { "id": "p2",  "label": "Pool & Mix\nRandomize Cells",                              "x": 815, "y": 42, "width": 135, "height": 54, "style": "fill: #64748B; color: #fff;" },
    { "id": "r3",  "label": "Round 3+4 (PCR)\nAdds BC3 + Sublib.\n→ 85M Barcodes!",    "x": 985, "y": 35, "width": 180, "height": 68, "style": "fill: #16A34A; color: #fff;" }
  ],
  "links": [
    { "from": "fix", "to": "r1" },
    { "from": "r1",  "to": "p1" },
    { "from": "p1",  "to": "r2" },
    { "from": "r2",  "to": "p2" },
    { "from": "p2",  "to": "r3" }
  ]
}
:::

:::matrix { cols="1fr 1fr" gap="28px" }
[[0,0]]
### Why Split-Pool Revolutionized Whole-Organ Atlases
- **Built-in Sample Multiplexing:** Round 1 (`BC1`) naturally encodes **which donor, timepoint, or tissue biopsy** went into each well (`48–96` biological samples pooled in one prep with zero HTO antibodies!).
- **Cost & Stability:** Fixed cells can be stored frozen for months and batched together — slashing reagent cost down to **`$0.01–0.05`/cell** (`sci-RNA-seq3` profiled `2 million` mouse organogenesis cells in a single study!).

[[0,1]]
### Practical Trade-Offs vs. `10x Chromium`
- **Cell loss during wash/centrifugation cycles:** Repeated pooling and washing loses `~40–60%` of starting cells $\implies$ requires ample input tissue (not ideal for tiny `500`-cell FACS biopsies).
- **Sensitivity ($q$):** Historically slightly lower capture ($q \approx 10\text{–}15\%$) than fresh `10x v3`, though **random hexamer + poly(dT) priming** in `Parse Evercode` boosts full-body transcript coverage and reduces 3' bias!
:::

---
# The Snapshot Limitation: Why Pseudotime Needs Physical Time & Roots

In Parts 3 and 4, **Diffusion Pseudotime (DPT)** orders `PBMC3k` monocytes smoothly along `CD14⁺ → FCGR3A⁺`. Yet a **single-timepoint snapshot** faces a fundamental physical ambiguity on Waddington's landscape:

:::matrix { cols=50/50 gap="28px" }
[[0,0]]
![Human Hematopoiesis Lineage Differentiation Tree](lecture_06_cellular_state_spaces/images/wiki_hematopoiesis_tree.png){ width=96% center }

*Human hematopoietic lineage tree (HSC → Common Myeloid & Lymphoid Progenitors → mature blood lineages profiled in PBMC3k). Credit: Mikael Häggström, CC BY-SA 3.0 (Wikimedia Commons).*

[[0,1]]
### What One Static Snapshot Can — and Cannot — Prove
- **Only asynchronous ongoing transitions appear as bridges:** In adult peripheral blood (`PBMC3k`), `CD14⁺ → FCGR3A⁺` monocytes actively mature in circulation $\implies$ continuous PAGA/DPT arc! Meanwhile, B cells and T cells diverged earlier in bone marrow/thymus and sit as **disconnected basins**.
- **Time-reversal symmetry:** An undirected $k$-NN manifold graph has **zero physical arrow of time** — without supplying a known biological **root cell** (e.g., `CD14++` or `HSC`), DPT cannot distinguish differentiation (`A → B`) from dedifferentiation (`B → A`)!
- **Physical remedies:**
  1. **Serial developmental time-courses** (e.g., mouse `E6.5 → E8.5` gastrulation; `0h / 6h / 24h` immune stimulation).
  2. **Spliced vs. unspliced RNA kinetics** (`RNA Velocity`) & **`4sU` metabolic RNA labeling**.
  3. **Heritable CRISPR lineage scars** proving true clonal ancestry!
:::

---
# Measuring Physical Direction: Spliced/Unspliced Velocity & `4sU`

How can a single snapshot measure **which direction a cell is moving in time right now**? By comparing newly transcribed **unspliced pre-mRNA ($u$, intronic reads)** against mature **spliced mRNA ($s$, exonic reads)**:

:::matrix { cols="50/50" gap="26px" }
[[0,0]]
![Spliced and Unspliced RNA Velocity ODE Phase Portrait](lecture_06_cellular_state_spaces/images/splicing_velocity_phase_portrait.png){ width=98% center }

[[0,1]]
### Two Physical Clocks Inside Single-Cell Reads
- **1. Intronic capture (`RNA Velocity`, La Manno et al. 2018):** Even in 3' poly-A scRNA-seq, **`15–25%` of reads map to introns** because oligo(dT) primes internally on A-rich intronic tracts (and `snRNA-seq` captures `>50%` intronic!).
- **Two-state splicing ODE:**
$$
\frac{du}{dt} = \alpha(t) - \beta u, \qquad \frac{ds}{dt} = \beta u - \gamma s
$$
  Excess unspliced $u > (\gamma/\beta)s$ proves active **up-regulation** ($\frac{ds}{dt} > 0$); deficit $u < (\gamma/\beta)s$ proves **repression** ($\frac{ds}{dt} < 0$) — assigning directed arrows across Waddington's landscape!
- **2. Metabolic Pulse Labeling (`4sU` / `scNT-seq` / `SLAM-seq`):** Feeding cells **4-thiouridine (`4sU`)** for `15–60 min` incorporates into nascent RNA; chemical alkylation (`IAA`) converts `4sU → C` during RT, creating **`T→C` substitutions** that timestamp *exact* newly synthesized transcripts!
:::

---
# Cryosectioning & Preserving Tissue Architecture (`(x, y, z)`)

Even a million-cell dissociated atlas throws away **where every cell physically lived** — erasing tumor–immune invasion margins, brain cortical layers, and short-range paracrine signaling. **Spatial Transcriptomics** starts by preserving intact tissue geometry on glass slides:

:::matrix { cols="0.92fr 1.08fr" gap="28px" }
[[0,0]]
![Cryostat Microtome Chamber for Histological Tissue Sectioning](lecture_06_cellular_state_spaces/images/wiki_cryostat_sectioning.jpg){ width=94% center }

*Inside a cryostat microtome (`-19°C`) used to slice `10 μm` thin frozen tissue sections directly onto spatially barcoded slides. Credit: Karbohut, CC BY-SA 4.0 (Wikimedia Commons).*

[[0,1]]
### Preparing Intact Organs for Spatial Profiling
- **Fresh-frozen OCT cryosectioning:** Flash-freezing tissue in Optimal Cutting Temperature (`OCT`) compound and slicing **`10 μm` (`~1 cell thick`)** sections inside a `-20°C` cryostat preserves intact RNA (`RIN ≥ 7`) and native morphology simultaneously.
- **Archived clinical FFPE blocks:** Modern probe-ligation platforms (`Visium CytAssist`, `10x Xenium`, `CosMx`) hybridize short `~25–50 nt` paired probes directly to fragmented formalin-fixed paraffin-embedded (`FFPE`) clinical biopsies — unlocking **decades of hospital pathology archives**!
- **Matched Histology Registration:** Every section is stained with **H&E** or **immunofluorescence (`DAPI` nuclei + membrane markers)** and imaged under high-resolution microscopy *before* RNA decoding, co-registering gene expression to exact `(x, y)` pathology!
:::

---

# Sequencing-Based Spatial Arrays: `Visium`, `Slide-seqV2` & `Visium HD`

The first major family of spatial transcriptomics turns a microscope slide into a **2D grid of spatially barcoded capture primers** — capturing the entire unbiased transcriptome (`~20,000` genes) and reading `(x, y)` addresses on an Illumina sequencer:

:::static-diagram { width=96% center }
{
  "nodes": [
    { "id": "sec", "label": "10 μm Section\n+ H&E Histology\nImage",               "x": 15,  "y": 35, "width": 165, "height": 68 },
    { "id": "arr", "label": "Barcoded Glass Array\nEach Spot = Unique\nSpatial (x,y) BC","x": 215, "y": 35, "width": 185, "height": 68, "style": "fill: #2563EB; color: #fff;" },
    { "id": "cap", "label": "Permeabilization\nmRNA Diffuses Down\nOnto Poly(dT) Spots","x": 435, "y": 35, "width": 185, "height": 68, "style": "fill: #7C3AED; color: #fff;" },
    { "id": "rt",  "label": "On-Slide RT & PCR\n[R1][Spatial BC][UMI]\n[R2 = 3' mRNA]",  "x": 655, "y": 35, "width": 185, "height": 68, "style": "fill: #D97706; color: #fff;" },
    { "id": "map", "label": "Illumina SBS +\nMap Leiden Clusters\nOnto (x, y) Tissue",  "x": 875, "y": 35, "width": 185, "height": 68, "style": "fill: #16A34A; color: #fff;" }
  ],
  "links": [
    { "from": "sec", "to": "arr" },
    { "from": "arr", "to": "cap" },
    { "from": "cap", "to": "rt"  },
    { "from": "rt",  "to": "map" }
  ]
}
:::

:::matrix { cols="1fr 1fr" gap="28px" }
[[0,0]]
### Evolution of Spatial Capture Resolution
- **`10x Visium` (`55 μm` spots, `100 μm` pitch):** Each spot averages **`~5–10` cells** — requiring computational **cell-type deconvolution** (`cell2location`, `RCTD`) anchored by a matched single-cell reference!
- **`Slide-seqV2` (`10 μm` DNA-barcoded beads):** Near-single-cell spatial resolution via densely packed randomly deposited beads decoded optically prior to tissue placement.
- **`10x Visium HD` (`2 μm` continuous squares) & `Stereo-seq` (`0.5 μm` DNB nanoballs):** Subcellular capture grids binned into single-cell polygons via nuclear DAPI segmentation!

[[0,1]]
### The Physical Resolution Limit: Lateral mRNA Diffusion
- During enzymatic permeabilization, free mRNAs diffuse laterally by $\sigma_{\text{diff}} \approx 5\text{–}15\ \mu\text{m}$ before hybridizing to the slide:
$$
\sigma_{\text{eff}} = \sqrt{\sigma_{\text{diff}}^2 + \frac{\text{pitch}^2}{12}}
$$
- Even on a `2 μm` capture grid, aggressive over-permeabilization smears transcripts across neighboring cell boundaries — making permeabilization time the critical wet-lab tuning knob!
:::

---
# Interactive Lab — Rare-Cell Atlas Planner & RNA Velocity Kinetics

<div style="float: right; width: 65%; margin: 4px 0 12px 26px;">
<iframe src="lecture_06_cellular_state_spaces/demo/atlas_sampling_velocity_lab.html" title="Interactive Rare-Cell Atlas Sampling, Split-Pool Collisions, and RNA Velocity ODE Lab" style="width: 100%; height: 525px; border: 1px solid var(--border-color); border-radius: 10px; background: var(--secondary-bg); display: block;"></iframe>
</div>

### Guided Exploration
- **Tab 1 (Rare-Cell Atlas Sampling & Split-Pool Collisions):**
  - Start on **`PBMC3k` DCs (`0.6%`, `2,608` cells)**: see why capturing `≥15` cells sits right near `60%` power (`N₉₅ = 3,644`)!
  - Click **Bone Marrow HSC (`0.05%`)**: `N₉₅` jumps to **`67,500` cells**, where **`R = 2` split-pool rounds** hit **`99.9%` barcode collisions** while **`R = 3`** drops to **`7.3%`** and **`R = 4`** stays at **`0.08%`**!
- **Tab 2 (RNA Velocity ODE Phase Portrait):**
  - Observe how **unspliced $u(t)$ rises and falls BEFORE spliced $s(t)$**, tracing a clockwise loop around the steady-state line $u = (\gamma/\beta)s$.
  - Click **Long-Lived mRNA (`γ = 0.25`)** vs. **Fast Splicing (`β = 1.8`)** to watch the steady-state slope $\gamma/\beta$ tilt and the loop widen!

<button class="demo-btn" onclick="window.open('lecture_06_cellular_state_spaces/demo/atlas_sampling_velocity_lab.html', '_blank')">Open Fullscreen ↗</button>

<div style="clear: both;"></div>

---
# Imaging-Based In Situ Transcriptomics: `MERFISH` & `seqFISH+`


:::matrix { cols="40/60" gap="28px" }
[[0,0]]
![Published seqFISH Spatial Transcriptomics Imaging of Mouse Embryo](lecture_06_cellular_state_spaces/images/wiki_seqfish_embryo.jpg){ width=90% center }

*Real `seqFISH` in situ spatial transcriptomics microscopy of a mouse embryo showing individual diffraction-limited fluorescent mRNA puncta inside single cells. Credit: Lohoff et al., IDR `idr0138`, CC BY 4.0 (Wikimedia Commons).*

[[0,1]]
Instead of letting mRNA diffuse down onto a capture slide, **imaging-based spatial transcriptomics** fixes every mRNA molecule **permanently in place inside its cell** and reads out genes optically using high-NA fluorescence microscopy:

### Combinatorial Optical Barcoding (`MHD4` Error Correction)
- **Why standard smFISH fails at scale:** Spectral overlap limits fluorescence microscopes to `~4–5` color channels at once.
- **Multiplexed Error-Robust FISH (`MERFISH`, Chen et al. 2015):**
  - Assign each gene a unique **$N$-bit binary codeword** (e.g., `16` rounds of hybridization, imaging, and chemical fluorophore cleavage).
  - Restrict codewords to **Modified Hamming Distance 4 (`MHD4`)** with constant weight $w = 4$ ("on" in 4 rounds, "off" in 12): any two genes differ by **at least 4 bit flips**!
- **Built-in 1-bit optical error correction:** With $p_e = 5\%$ per-round optical dropout across $N = 16$ rounds, uncoded `HD=1` loses **`56%`** of transcripts (`44.0%` decoded), whereas **`MHD4` automatically corrects every single-bit error**, rescuing **`81.1%`** of transcripts at **`~100 nm`** subcellular precision!
:::

---
# In Situ Rolling-Circle Amplification (`10x Xenium` & `CosMx`)

Direct single-molecule hybridization (`MERFISH`) struggles against high tissue autofluorescence in archived clinical **FFPE pathology blocks**. **Padlock-probe Rolling-Circle Amplification (`RCA`)** overcomes optical noise by making every mRNA molecule glow **`100×` brighter**:

:::matrix { cols="0.96fr 1.04fr" gap="28px" }
[[0,0]]
![Fluorescence Spatial Tissue Section Microscopy from IDR](lecture_06_cellular_state_spaces/images/wiki_spatial_idr.jpg){ width=94% center }

*Multiplexed fluorescence spatial tissue section (`500 μm` scale bar) resolving sharp anatomical tissue boundaries. Credit: Queen et al., IDR `idr0154`, CC BY 4.0 (Wikimedia Commons).*

[[0,1]]
### Padlock Ligation + `Phi29` DNA Nanoballs (`Xenium` / `ISS`)
1. **Specific Padlock Hybridization:** Short `~40 nt` linear DNA probes bind directly to target mRNAs (working cleanly even on fragmented `FFPE` RNA!) so their 5' and 3' arms juxtapose tightly.
2. **Stringent Ligation:** DNA ligase circularizes *only* perfectly base-paired padlock probes (single-base mismatch specificity!).
3. **Rolling-Circle Amplification (`Phi29` Polymerase):** Copies the circularized padlock hundreds of times into a localized **`~300 nm` clonal DNA nanoball ("rolony")** containing hundreds of copies of a gene-specific barcode.
4. **Cyclic Fluorescent Decoding (`10x Xenium`, `CosMx`):** Bright, high-SNR optical cycles decode **`500–6,000` genes** across centimeter-scale clinical biopsy sections!
:::

---

# The Spatial Transcriptomics Trade-Off: Resolution vs. Gene Plexity

Every spatial platform occupies a distinct point on the trade-off surface between **spatial spot resolution ($\mu\text{m}$)** and **transcriptome breadth (number of measured genes)**:

:::matrix { cols="1.15fr 0.85fr" gap="26px" }
[[0,0]]
![Spatial Transcriptomics Frontier Resolution vs Gene Plexity](lecture_06_cellular_state_spaces/images/spatial_resolution_vs_genes.png){ width=98% center }

[[0,1]]
### Choosing the Right Spatial Modality
- **Sequencing Capture Arrays (`Visium`, `Visium HD`, `Stereo-seq`):**
  - **Strength:** Unbiased **whole transcriptome (`~20,000` genes)** — ideal for *discovery* when you do not know which signaling pathways are active!
  - **Limitation:** Lower per-gene capture sensitivity per `μm²` and lateral mRNA diffusion blur.
- **In Situ Optical Imaging (`MERFISH`, `Xenium`, `CosMx`):**
  - **Strength:** Subcellular **`0.1–0.3 μm`** localization and **high sensitivity (`~50–80%` transcript capture!)** directly on FFPE clinical tissues.
  - **Limitation:** Pre-selected gene panel (`300–6,000` genes), optical crowding at ultra-high expression, and **cell segmentation** errors in tightly packed tissues (assigning border transcripts to the wrong neighbor cell!).
:::

---

# Probing Causality & Clonal Ancestry: `Perturb-seq` & CRISPR Scars

Observational whole-tissue atlases map **correlations** (which genes mark which basin). Coupling **CRISPR-Cas9** directly into single-cell transcriptomics unlocks both **true clonal ancestry** and **causal perturbation of Waddington's landscape**:

:::matrix { cols="0.92fr 1.08fr" gap="28px" }
[[0,0]]
![3dmol](lecture_06_cellular_state_spaces/structures/cas9_4un3.pdb){width=100% height=365px style=cartoon color=spectrum pocket="839,840,841:crimson:0.45" zoomTo=all spin=false bg=#f8fafc border-radius: 10px; border: 1px solid var(--border-color);}

*Interactive 3D: **SpCas9** bound to **sgRNA + PAM target DNA** (PDB `4UN3`, 2.59 Å) with the HNH nuclease site (`H840A`, silenced in CRISPRi `dCas9`) in crimson (drag to rotate, scroll to zoom).*

[[0,1]]
### Two CRISPR Engines Inside Single-Cell State Spaces
- **1. Molecular Lineage Recording (`GESTALT`, `LINNAEUS`, `LARRY`):**
  - Express active `Cas9` + transcribed synthetic target arrays: every cell division accumulates irreversible, **heritable indel "scars"** read directly inside scRNA-seq!
  - Reconstructs exact **phylogenetic mother–daughter trees**, distinguishing convergent state similarity from true developmental lineage!
- **2. Pooled Single-Cell Perturbation (`Perturb-seq` / `CROP-seq`):**
  - Transduce a pooled lentiviral library of **`100–10,000` CRISPRi (`dCas9-KRAB`) or CRISPRa guides** into cells; capture **both the cell's `sgRNA` identity and its full transcriptome** inside each droplet.
  - Directly measures which transcription factor knockdowns **shift cells across Waddington ridges** into new Leiden clusters!
:::

---
# Design of Pooled `Perturb-seq`: Lentiviral `MOI` Physics



:::matrix { cols=50/50 gap="26px" }
[[0,0]]
In a pooled `Perturb-seq` screen, lentiviral particles enter cells independently as a **Poisson process** parameterized by the **Multiplicity of Infection (`MOI` = mean guides per cell)** — creating the exact analog of Lecture 5's droplet-loading trade-off:
![Pooled Perturb-seq Poisson Lentiviral Single-Guide Trade-Off vs MOI](lecture_06_cellular_state_spaces/images/perturbseq_moi_and_optical_codebook.png){ width=98% center }

[[0,1]]
### Single-Gene Screens vs. Combinatorial Enhancer Screens
- For Poisson lentiviral transduction ($P(k) = \frac{\text{MOI}^k e^{-\text{MOI}}}{k!}$), after puromycin/FACS removes uninfected ($k = 0$) cells, the **clean single-guide purity** is:
$$
P(k = 1 \mid k \ge 1) = \frac{\text{MOI}\cdot e^{-\text{MOI}}}{1 - e^{-\text{MOI}}}
$$
- **Standard Single-Gene `Perturb-seq` (`MOI = 0.1–0.3`):**
  - At `MOI = 0.20`, **`90.3%`** of drug-selected cells carry **exactly 1 sgRNA** (only `9.7%` multi-guide) — requiring `~5–10×` extra starting cells before puromycin selection, then **`~50–100` sequenced cells per perturbation** to measure clean state shifts!
- **High-MOI Enhancer Screens (`MOI = 5–15`):**
  - Intentionally delivers `~10` distinct enhancer guides per cell (linear regression deconvolves individual effects), testing **`>5,000` cis-regulatory enhancers** in a fraction of the cells!
:::

---
# Interactive Lab — Spatial Decoding & `Perturb-seq` MOI Lab

<div style="float: right; width: 65%; margin: 4px 0 12px 26px;">
<iframe src="lecture_06_cellular_state_spaces/demo/spatial_decoding_perturb_lab.html" title="Interactive Spatial Array Blur, MERFISH MHD4 Error Correction, and Perturb-seq MOI Lab" style="width: 100%; height: 525px; border: 1px solid var(--border-color); border-radius: 10px; background: var(--secondary-bg); display: block;"></iframe>
</div>

### Guided Exploration
- **Tab 1 (Spatial Array Blur & `MERFISH` `MHD4` Codebook):**
  - Click across **10x Visium (`55 μm`, `~7.9` cells/spot, `σ_eff = 17.8 μm`) $\to$ Slide-seqV2 (`10 μm`) $\to$ Visium HD (`2 μm`, subcellular, `σ_eff = 4.0 μm`)** and watch the blurred Tumor–Immune margin snap sharp!
  - Increase **Lateral Diffusion** on Visium HD from `4 μm` to `18 μm` to see why wet-lab over-permeabilization destroys fine array resolution!
  - At `16` MERFISH rounds and `5.0%` optical bit error, compare **Uncoded (`44.0%`)** against **`MHD4` 1-bit error correction (`81.1%`)**!
- **Tab 2 (Pooled `Perturb-seq` MOI Optimizer):**
  - Compare **Sweet Spot (`MOI = 0.20`, `90.3%` purity)** against **Over-Infected (`MOI = 1.0`, `41.8%` multi-guide contamination)** for a `200`-gene library!

<button class="demo-btn" onclick="window.open('lecture_06_cellular_state_spaces/demo/spatial_decoding_perturb_lab.html', '_blank')">Open Fullscreen ↗</button>

<div style="clear: both;"></div>

---

# Multi-Donor Organ Atlases, Batch Geometry & Reference Mapping

Consortia like the **Human Cell Atlas (HCA)** and **Tabula Sapiens** assemble whole-organ state spaces across **`10–100+` human donors**, multiple hospitals, `3'` vs. `5'` chemistries, and mixed `scRNA`/`snRNA` datasets — creating a geometric challenge for Part 3's PCA & $k$-NN manifold:

:::matrix { cols="1fr 1fr" gap="28px" }
[[0,0]]
### How Multi-Lab Batches Distort 40D PCA Space
- Technical differences between donor prep day, digestion protocol, `scRNA` vs. `snRNA` (cytoplasmic vs. intronic ratios), and `v2` vs. `v3` kits add systematic **shift vectors** in gene space.
- **Manifold failure mode:** In unintegrated 40D PCA space, Donor 1 T cells sit closer to Donor 1 B cells than to Donor 2 T cells $\implies$ naive `sc.pp.neighbors` builds **donor-specific islands** instead of unified cell types!
- **Never over-correct biology!** True disease shifts (e.g., tumor vs. healthy) must not be erased alongside hospital batch effects.

[[0,1]]
### Modern Atlas Integration & Reference Projection
- **Linear latent harmonization (`Harmony`, `BBKNN`):** Iteratively aligns donor centroids inside 40D PCA space while preserving fine cell-type boundaries (`<10 s` for `100k` cells).
- **Deep generative models (`scVI` / `scANVI`):** Models raw UMI counts with a Negative Binomial variational autoencoder conditioned on `batch_key`, learning a batch-invariant low-dimensional latent manifold directly!
- **Reference Query Mapping (`scArches` / `Azimuth`):** Projects a new patient biopsy onto a pre-built `1,000,000`-cell organ reference atlas in seconds, transferring cell-type annotations automatically!
:::

---
# Whole-Tissue Single-Cell & Spatial Modalities Comparison Matrix

Choosing the right whole-tissue profiling instrument balances **atlas cell count**, **spatial `(x, y)` retention**, **gene plexity**, **FFPE / frozen tissue compatibility**, and **causal vs. observational power**:

:::matrix {cols="1fr"}
[[0,0]]
| Whole-Tissue Modality | Typical Scale | Spatial `(x, y)` | Gene Plexity | Frozen / FFPE | Primary Biological Question |
| :--- | :---: | :---: | :---: | :---: | :--- |
| **10x Chromium scRNA-Seq** | `5k–20k` / lane | No | Whole (`~20k`) | Fresh live cells | High-sensitivity immune & soft-tissue state discovery |
| **`snRNA-Seq` & `10x Flex`** | `10k–100k+` | No | Whole (`~18–20k`) | **Frozen / FFPE** | Unbiased solid organs (brain, heart, archived tumors) |
| **Split-Pool (`Parse`/`sci-RNA-seq3`)** | **`100k–1M+`** | No | Whole (`~20k`) | Fixed cells/nuclei | Mega-scale multi-donor organ atlases & rare `<0.05%` cells |
| **`10x Visium` / `Visium HD`** | `5k` spots – `2 μm` bins | **Yes (`55 → 2 μm`)** | **Whole (`~20k`)** | **Frozen & FFPE** | Unbiased spatial discovery, niches, tumor margins |
| **`MERFISH` / `Xenium` / `CosMx`** | `10⁵–10⁶` cells / slide | **Subcellular (`0.1–0.3 μm`)** | Targeted (`300–6k`) | **Frozen & FFPE** | High-sensitivity in situ pathology & subcellular RNA maps |
| **Pooled `Perturb-seq` / Scars** | `20k–500k` cells | No (or optical pooled) | Whole + `sgRNA` | Cultured / organoids | **Causal GRN mapping** & clonal lineage trees |
:::

> **Looking ahead to Lecture 7:** Lectures 4–6 quantified *which genes* are expressed across tissues and single-cell manifolds; Lecture 7 steps down to **atomic 3D structure** — **Cryo-EM and X-ray crystallography** solving how translated polypeptide chains fold into molecular machines!

---
# Artifact-to-Algorithm Traceability Map (Part 2 $\to$ Part 3 & 4)

Every algorithmic tool you build in Lecture 6 Parts 3 and 4 directly models, diagnoses, or compensates for a physical property of whole-tissue single-cell profiling introduced in Part 2:

:::matrix {cols="1fr"}
[[0,0]]
| Part 2 Whole-Tissue Mechanism | Observable Signature in Expression Space | Exact Part 3 Algorithm & Part 4 `Scanpy` Response |
| :--- | :--- | :--- |
| **Rare `<1%` subtypes (`Megakaryocytes`, `DCs`)** | Tiny cluster hidden at low resolution $\gamma$ | **Leiden resolution sweep ($\gamma$)**, CPM objective, & **Homework Task 5** |
| **Warm `37°C` ECM dissociation stress** | Spurious `FOS`/`JUN`/`HSP` spikes across cells | **HVG audit**, **`sc.tl.score_genes`**, & switching to **`snRNA-seq`/`Flex`** |
| **Single-cell co-regulated GRN modules** | Low-rank biological subspace inside $\mathbb{R}^{20{,}000}$ | **Mean-binned HVGs** + **Economy SVD (40D Spectral PCA)** denoising |
| **Multi-donor / multi-kit organ atlases** | Technical batch offsets splitting $k$-NN graphs | **40D PCA batch inspection**, **`Harmony`/`scVI`**, & `scArches` mapping |
| **Asynchronous ongoing differentiation** | Continuous bridge (`CD14⁺ → FCGR3A⁺`), no arrow | **PAGA edge ratios**, **DPT + biological root**, **RNA velocity**, & `4sU` |
| **Spatial niches lost upon dissociation** | Clusters lack `(x, y)` tissue coordinates | **Marker dotplots** $\to$ **Visium deconvolution** / **`Xenium` panel design** |
| **Causal transcription-factor barriers** | Observational basins cannot prove causality | **Pooled `Perturb-seq`** shifts cells across **Waddington KDE ridges** |
:::

---

# Summary & Bridge to Part 3 (Underlying Algorithms)

:::matrix { .summary cols="1fr 1fr 1fr" gap="20px" }
[[0,0]]{ .purple }
### Whole-Organ Scale
#### Abundance & Integrity
- Solid organs have ECM + fragile cells
- Catching `0.05%` HSCs needs **`67k+` cells**
- Warm digestion distorts ratios + `FOS`/`JUN` $\implies$ **`snRNA-seq` / `10x Flex`**
- **Split-Pool ($W^R$):** `85M` barcodes, **`1M` cells** with zero microfluidic chips

[[0,1]]{ .orange }
### Time & Native Space
#### Velocity & Spatial Maps
- Snapshots need roots, **RNA velocity** ($u$ vs. $s$), or **`4sU` pulse labeling**
- Cryosections preserve `(x, y)` histology
- **Arrays (`Visium HD`, `Stereo-seq`):** `20k` genes vs. lateral diffusion blur
- **Imaging (`MERFISH` `MHD4`, `Xenium` RCA):** `0.1–0.3 μm` on FFPE

[[0,2]]{ .green }
### Causality & Atlases
#### CRISPR & Harmonization
- **CRISPR scars** separate clonal ancestry from state convergence
- **Pooled `Perturb-seq` (`MOI 0.1–0.3`):** `90%` single-guide purity testing causal GRNs
- Multi-donor atlases need **Harmony / `scVI`** before $k$-NN manifolds
:::

> **Bridge to Part 3 (Underlying Algorithms):** Now that we understand how whole-tissue profiling, split-pool atlases, spatial platforms, and perturbation screens generate high-dimensional single-cell state spaces — and which physical biases distort them — Part 3 derives the exact geometric and graph-theoretic engine (**mean-binned HVGs**, **Economy SVD Spectral PCA**, **adaptive fuzzy $k$-NN graphs**, **Leiden community refinement**, **UMAP cross-entropy**, **PAGA**, and **multi-scale Diffusion Pseudotime**) that maps `PBMC3k`'s immune landscape!
