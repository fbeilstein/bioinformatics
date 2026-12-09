:::titlepage
[[top]]
Part 1

[[title]]
Biological Mechanisms

[[subcaption]]
Tissue Heterogeneity · Transcriptional Bursting · Lysis &amp; Microfluidics · mtDNA &amp; Apoptosis · Human PBMCs · Multimodal Chromatin
:::

---
# Biological Roadmap

Every engineering step in **Part 2** (`Ficoll`, laminar `Re ≪ 1` chips, hydrogel beads, `DTT` + `TSO`, `CITE-seq`, `Multiome`) and every QC model in **Parts 3–4** (`Knee Plot`, `EmptyDrops`, `1.4826 MAD`, `Scrublet`, `UMI Collisions`, `CP10k`) solves a concrete **cellular, biophysical, or immunological mechanism**:

:::static-diagram { width=96% center }
{
  "nodes": [
    { "id": "p1", "label": "1. Heterogeneity &\nCell RNA Scale",     "x": 15,  "y": 55, "width": 175, "height": 68, "style": "fill: #2563eb; color: #fff;" },
    { "id": "p2", "label": "2. Bursting &\n97% Zero Origins",       "x": 215, "y": 55, "width": 175, "height": 68, "style": "fill: #7c3aed; color: #fff;" },
    { "id": "p3", "label": "3. Lysis, ECM &\nLaminar Re ≪ 1",       "x": 415, "y": 55, "width": 175, "height": 68, "style": "fill: #ea580c; color: #fff;" },
    { "id": "p4", "label": "4. mtDNA &\nApoptotic Leakage",         "x": 615, "y": 55, "width": 175, "height": 68, "style": "fill: #dc2626; color: #fff;" },
    { "id": "p5", "label": "5. Ficoll & Human\nPBMC3k Lineages",    "x": 815, "y": 55, "width": 180, "height": 68, "style": "fill: #0284c7; color: #fff;" },
    { "id": "p6", "label": "6. CITE-seq &\nMultiome Chromatin",     "x": 1020,"y": 55, "width": 185, "height": 68, "style": "fill: #16a34a; color: #fff;" }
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
#### 1. Heterogeneity &amp; Sparsity
Lineage **heterochromatin silencing**, two-state **bursting**, and `10–20%` RT capture explain **Simpson's bulk paradox** and why `97.4%` of `PBMC3k` entries are exact zeros.

[[0,1]]{ .orange }
#### 2. Lysis, Flow &amp; Apoptosis
Non-ionic detergent micelles, **`Re ≈ 0.1`** laminar microfluidics, and **size-asymmetric leakage** explain droplet capture, ambient soup (`6.62%` `MT-`), and the `4.43%` `3-MAD` cutoff.

[[0,2]]{ .green }
#### 3. PBMCs &amp; Multimodal Layers
**Ficoll (`1.077 g/mL`)** isolates T, B, NK, and Monocyte lineages (`PBMC3k`), while `B2M` surface antigens and `147 bp` nucleosomes power **`CITE-seq`** and **`10x Multiome`**.
:::

---
# Pillar 1: Tissue Heterogeneity &amp; Epigenetic Lineage Silencing

:::matrix { cols="46/54" gap="24px" }
[[0,0]]
![Hematopoietic differentiation tree from stem cells to mature blood lineages](lecture_05_cellular_individuality/images/tb_abbas_fig2_9_hematopoiesis.png){ width=67 center }
<p class="credit">One genome differentiates into specialized blood lineages expressing mutually exclusive marker sets (Abbas 7th Ed., Fig. 2-9).</p>

### Why Bulk Sequencing Averages Away Cellular Reality
- **One genome, dozens of silenced sub-programs:** Every immune, stromal, and epithelial lineage locks **`>50%`** of the `32,738` human genes inside condensed **heterochromatin**, actively transcribing only a specialized repertoire (`~800` detected genes/cell in `PBMC3k`).

[[0,1]]
![Interphase nucleus electron micrograph contrasting condensed heterochromatin and accessible euchromatin](lecture_05_cellular_individuality/images/tb_cooper_fig6_17_chromatin.png){ width=81 center }
<p class="credit">Interphase nucleus EM contrasting silenced heterochromatin vs. transcriptionally active euchromatin (Cooper 8th Ed., Fig. 6.17).</p>

- **Simpson's bulk-averaging paradox:** Grinding a tissue measures only the population-weighted mean:
  $$\bar{y}_g = \sum_{c} \pi_c\,\mu_{c,g}$$
  - Cannot distinguish whether a `2×` bulk change reflects a **gene doubling per cell** or a **cell-type proportion shifting**!
  - Completely erases **bimodal switches** and **rare (`1–2%`) stem, dendritic, or drug-resistant tumor clones**.
- **Heterotypic doublet artifact (`Scrublet`):** Accidentally encapsulating two different lineages in one droplet (e.g., `B cell + Monocyte`) creates a **synthetic hybrid state** (`MS4A1+ / LYZ+`) that looks biologically novel until flagged in Part 3!
:::

---
# Cell Volume, `30×` RNA-Budget Scaling &amp; the `1 nL` Droplet

:::matrix { cols="56/43" gap="24px" }
[[0,0]]
![Cellular polyA mRNA budget scaling across platelets, lymphocytes, monocytes, and plasma cells](lecture_05_cellular_individuality/images/part1_cell_size_rna_budget.png){ width=98 center }
<p class="credit">30×+ variation in cellular mRNA content across human blood lineages vs. 1 nL microfluidic GEM dilution.</p>

[[0,1]]
### Physical Scaling Consequences in Parts 2–4
- **Dramatic cell-to-cell RNA budgets:** Even within healthy peripheral blood, cell volume spans **`~0.01 pL` (platelets)** to **`~0.2 pL` (resting T/B cells)** to **`~2–4 pL` (monocytes &amp; plasma cells)**—causing total mRNA copy number to vary **`>30×`**!
- **Three direct algorithmic consequences:**
  1. **`Knee Plot` &amp; `EmptyDrops` (Part 3):** A rigid `>500 UMI` threshold risks deleting real small quiescent cells and **anucleate platelets** (`PPBP+`, `~300–500` UMIs); `EmptyDrops` tests whether their gene profile diverges from ambient soup!
  2. **Library-size scaling (`CP10k`):** A `2×` higher raw count in a monocyte vs. a resting T cell often reflects `2×` larger cytoplasm, not upregulation—requiring per-cell total scaling (`10,000` UMIs) before comparing expression.
  3. **`1,000×` GEM dilution:** Lysing a `~1 pL` cell inside a **`1 nL` (`1,000 pL`) oil droplet** dilutes every mRNA **`1,000-fold`**, capping in-droplet RT capture efficiency at **`q ≈ 10–20%`**!
:::

---
# Pillar 2: Transcriptional Bursting &amp; Three Origins of `97%` Zeros

:::matrix { cols="46/54" gap="24px" }
[[0,0]]
![Two-state telegraph promoter states and transition weights](lecture_05_cellular_individuality/images/tb_phillips_fig19_36_twostate.png){ width=94 center }
<p class="credit">Two-state telegraph promoter toggling between active and inactive states (Phillips et al., 2nd Ed., Fig. 19.36).</p>
![Stochastic promoter switching inflating the Fano factor above one](lecture_05_cellular_individuality/images/tb_phillips_fig19_37_fano.png){ width=90 center }
<p class="credit">Slow promoter switching generates transcriptional bursts with Fano factor F = σ²/μ ≫ 1 (Phillips et al., 2nd Ed., Fig. 19.37A–B).</p>

[[0,1]]
### Episodic Pol II Bursts Create Super-Poisson Single-Cell Counts
- **Two-state telegraph kinetics:** Chromatin remodeling and TF binding toggle each locus stochastically:
  $$\text{OFF} \underset{k_{\text{off}}}{\overset{k_{\text{on}}}{\rightleftharpoons}} \text{ON} \xrightarrow{\;k_{\text{syn}}\;} \text{mRNA} \xrightarrow{\;\gamma\;} \varnothing$$
- **Burst size $b = k_{\text{syn}}/k_{\text{off}}$ &amp; frequency $k_{\text{on}}$:** Bursting yields Beta–Poisson / **Negative Binomial** mRNA distributions with Fano factor $F = \sigma^2/\mu = 1 + b > 1$ and **excess zeros** compared to Poisson:
  $$P_{\text{NB}}(0) = (1 + \alpha\mu)^{-1/\alpha} \;>\; e^{-\mu} = P_{\text{Poisson}}(0)$$
- **Three distinct origins of `PBMC3k`'s `97.4%` exact zeros:**
  1. **Epigenetic lineage silence:** Gene is locked in heterochromatin (`MS4A1` is strictly OFF in `88%` of non-B PBMCs).
  2. **Transcriptional OFF-state bursting:** Gene is permissible in that lineage, yet transiently OFF during the cell's snapshot.
  3. **Technical RT binomial thinning (`q ≈ 10–20%`):** Low-copy transcripts (`1–5` molecules) miss reverse transcription purely by Poisson chance ($e^{-q m}$).
:::

---
# Zero-Fraction Physics in `PBMC3k`: Shot Noise vs. Cell-Type Silence

:::matrix { cols="48/52" gap="24px" }
[[0,0]]
![Zero fraction versus mean UMI count comparing Poisson dropout against PBMC3k bursting and lineage heterogeneity](lecture_05_cellular_individuality/images/part1_zero_origin_decomposition.png){ width=98 center }
<p class="credit">PBMC3k sparsity regime transition: technical Poisson RT dropout at μ &lt; 0.1 vs. lineage/bursting overdispersion (Var/μ = 3.78) at μ ≥ 1.</p>

[[0,1]]
### Why `97.4%` Sparsity Is Biological Signal, Not Broken Data
- **Real `PBMC3k` matrix anatomy (Part 4):**
  - `~2,600` QC-passed cells $\times$ `32,738` annotated genes $\approx$ **`85 million`** entries—only **`2.2 million` (`2.6%`)** are non-zero (`97.4%` zeros!).
  - Median detected genes per cell: **`~800`** (`< 3%` of human genes); nearly half of all `32,738` genes have zero UMIs across all `2,700` PBMCs.
- **Two quantitative regimes across mean UMI $\mu$:**
  - **Low mean ($\mu < 0.1$):** Observed zero fraction tracks pure **Poisson binomial thinning** ($e^{-\mu}$) almost identically (e.g., low-copy `CD4` mRNA).
  - **Moderate–high mean ($\mu \ge 1$, $\operatorname{Var}/\mu = 3.78$):** Lineage markers (`MS4A1`, `NKG7`, `LYZ`) float **far above the Poisson curve** because they are strongly ON in `10–20%` of cells and strictly OFF in all others!
- **Computational consequence (Part 3):** Storing `97.4%` zeros as dense `float64` wastes `40×` RAM $\implies$ **`SciPy CSR/CSC` sparse matrices** inside `AnnData` (`.h5ad`) are mandatory!
:::

---
# Pillar 3: Membrane Detergent Lysis, Redox Chemistry &amp; `RT` Enzymology

:::matrix { cols="46/54" gap="24px" }
[[0,0]]
![Amphipathic wedge micelles, cylindrical bilayers, and closed vesicles in water](lecture_05_cellular_individuality/images/tb_lehninger_fig11_1_micelle.png){width=91}
<p class="credit">Amphipathic lipid packing: wedge-shaped detergents form micelles while cylindrical phospholipids form bilayers (Lehninger 8th Ed., Fig. 11-1).</p>
![Detergent molecules solubilizing integral membrane proteins and lipid bilayers](lecture_05_cellular_individuality/images/tb_lehninger_fig11_9_detergent.png){ width=91}
<p class="credit">Detergents intercalate into the bilayer and coat hydrophobic lipid/protein domains as mixed micelles (Lehninger 8th Ed., Fig. 11-9).</p>

[[0,1]]
### Inside the `1 nL` GEM Reactor: Three Coupled Reactions
1. **Non-ionic micellar lysis (`NP-40` / `Triton X-100`):**
   - Above the **Critical Micelle Concentration (`CMC`)**, wedge-shaped non-ionic detergents invade the plasma membrane, converting the phospholipid bilayer into soluble **mixed lipid–detergent micelles** within milliseconds!
   - **Why non-ionic (NEVER `SDS`)?** Charged anionic `SDS` unfolds soluble enzymes, whereas mild non-ionic surfactants dissolve membranes while preserving **`M-MLV` Reverse Transcriptase** activity inside the same droplet!
2. **Disulfide redox bead dissolution (`DTT`):**
   - `10x` polyacrylamide hydrogel beads are crosslinked by **disulfide bonds ($\ce{-S-S-}$)**. Adding dithiothreitol (`DTT`) reduces $\ce{-S-S-} \to 2\;\ce{-SH}$, liquefying the gel bead and releasing `~10^7` barcoded `Poly(dT)` oligos into solution.
3. **`M-MLV` RT &amp; Template Switching (`TSO`):**
   - Upon reaching the `5'` $m^7\text{G}$ cap, `M-MLV` RT adds 3 untemplated **`CCC`** bases; a `3' rGrGrG` **Template-Switching Oligo (`TSO`)** anneals so RT appends a PCR handle onto full-length cDNA!
:::

---
# Tissue `ECM` Dissociation Stress vs. Single-Nucleus RNA-Seq (`snRNA-seq`)

:::matrix { cols="44/56" gap="24px" }
[[0,0]]
![Focal adhesions and hemidesmosomes linking integrins and cytoskeleton to extracellular matrix](lecture_05_cellular_individuality/images/tb_cooper_fig16_17_ecm.png){ width=94 center }
<p class="credit">Integrin-mediated focal adhesions and hemidesmosomes weld solid-tissue cells to collagen/laminin ECM (Cooper 8th Ed., Fig. 16.17).</p>

[[0,1]]
### Why Blood PBMCs Are Effortless While Solid Organs Fight Back
- **Blood advantage:** Peripheral blood leukocytes float naturally as isolated single cells in plasma—requiring zero enzymatic digestion!
- **Solid-tissue dissociation trap:** Epithelial, tumor, brain, and muscle cells are mechanically welded to **collagen/laminin ECM** (via integrins) and to neighbors (via cadherins/desmosomes):
  - **Warm `37 °C` collagenase / trypsin:** Keeps Pol II metabolically active during 30–60 min digestion $\implies$ triggers huge artifactual **immediate-early stress genes (`FOS`, `JUN`, `EGR1`, `HSPA1A`)** and mechanically shears fragile dendritic arborizations or giant cardiomyocytes!
  - **Cold `4 °C` proteases (*B. licheniformis*):** Digests ECM on ice where Pol II transcription is kinetically frozen.
  - **Single-Nucleus RNA-seq (`snRNA-seq`):** Detergent + Dounce homogenization strips cytoplasm to isolate **intact nuclei**—works on archived **`-80 °C` frozen biobanks** and delicate neurons, drops `MT-` to `~0%`, enriches intronic pre-mRNA, but loses mature cytoplasmic mRNAs!
:::

---
# Low-Reynolds Laminar Flow ($\operatorname{Re} \ll 1$) &amp; Diffusion

:::matrix { cols="26/48/26" gap="18px" }
[[0,0]]
![Laminar flow below Re 10 transitioning to vortices and turbulence at high Reynolds number](lecture_05_cellular_individuality/images/tb_phillips_fig12_12_reynolds.png){ width=80 center }
<p class="credit">Flow transitions from laminar streamlines (Re &lt; 10) to shedding vortices (Phillips 2nd Ed., Fig. 12.12).</p>

[[0,1]]
### Viscous Dominance Inside `50 μm` Channels
At `10x Chromium` microchannel dimensions ($D \approx 50\,\mu\text{m}$, $v \approx 2\text{ mm/s}$, water $\eta \approx 10^{-3}\text{ Pa}\cdot\text{s}$):
$$\operatorname{Re} = \frac{\rho\,v\,D}{\eta} \approx \mathbf{0.1} \ll 1$$
- **Zero turbulence:** Viscous drag completely suppresses eddies—aqueous cell/bead streams flow side-by-side without premature mixing until capillary pinch-off ($\operatorname{Ca} = \eta v/\gamma$) snaps uniform `1 nL` oil droplets (`GEMs`) at `~1,000 Hz`.
- **Close-packed deformable hydrogel beads:** Squeezing soft gel beads into a single-file train breaks the `36.8%` Poisson loading ceiling, achieving **`~82%` single-bead droplets**!
- **In-droplet capture kinetics:** Once lysed inside a `~50 μm` GEM, soluble mRNAs ($D \approx 10\text{–}30\,\mu\text{m}^2/\text{s}$) traverse the droplet in $t \sim R^2 / (2D) \approx \mathbf{1\text{–}10\text{ s}}$, hybridizing rapidly to released `Poly(dT)` primers.

[[0,2]]
![Log-log scaling of molecular diffusion time versus distance traveled](lecture_05_cellular_individuality/images/tb_phillips_fig13_4_diffusion.png){ width=96 center }
<p class="credit">Diffusion time grows quadratically as t = x² / D (Phillips 2nd Ed., Fig. 13.4).</p>

- **Stokes–Einstein law:**
  $$D = \frac{k_B T}{6\pi\eta r}$$
- Small `~15 nm` mRNAs diffuse **`50×` faster** than bulky `~750 nm` mitochondria—governing both fast GEM capture and **apoptotic leakage**!
:::

---
# Pillar 4: Human `CmtDNA` &amp; Double-Membrane Mitochondria

:::matrix { cols="46/54" gap="24px" }
[[0,0]]
![Structure of a double-membrane mitochondrion with cristae and 0.5 micrometer electron micrograph](lecture_05_cellular_individuality/images/tb_cooper_fig13_1_mito.png){ width=94 center }
<p class="credit">~0.5–1 μm double-membrane mitochondrion with folded inner cristae enclosing the matrix (Cooper 8th Ed., Fig. 13.1).</p>
![Circular map of the 16.6 kb human mitochondrial genome encoding 13 OXPHOS proteins](lecture_05_cellular_individuality/images/tb_cooper_fig13_4_mtdna.png){ width=48 center }
<p class="credit">Human circular mtDNA (16.6 kb): 13 OXPHOS mRNAs (Complexes I, III, IV, V), 2 rRNAs, and 22 tRNAs (Cooper 8th Ed., Fig. 13.4).</p>

[[0,1]]
### The Exact `13` Human `MT-` Genes in `PBMC3k`
Human circular `mtDNA` (`16,569 bp`, hundreds–thousands of copies per cell) encodes **13 polyadenylated OXPHOS mRNAs** transcribed and retained strictly inside the double-membrane mitochondrial matrix:
- **Complex I (`NADH` dehydrogenase — `7`):** `MT-ND1`, `MT-ND2`, `MT-ND3`, `MT-ND4`, `MT-ND4L`, `MT-ND5`, `MT-ND6`
- **Complex III (Cytochrome $bc_1$ — `1`):** `MT-CYB`
- **Complex IV (Cytochrome $c$ oxidase — `3`):** **`MT-CO1`**, `MT-CO2`, **`MT-CO3`**
- **Complex V ($\ce{ATP}$ synthase — `2`):** `MT-ATP6`, `MT-ATP8`

> **Critical QC Distinction (`MT-` prefix only!):** Over `1,100` mitochondrial proteins (e.g., `MRPL30`, `NDUFA1`, `CYCS`) are encoded on **nuclear chromosomes**—their mRNAs float freely in the cytosol and leak out during cell death! Only the **13 `MT-` transcripts** stay trapped inside mitochondria and report plasma-membrane integrity!
:::

---
# Apoptosis vs. Necrosis: The Size-Asymmetric Leakage 

:::matrix { cols="38/22/40" gap="16px" }
[[0,0]]
![Morphologic comparison of cell injury culminating in necrosis versus apoptosis](lecture_05_cellular_individuality/images/tb_robbins_fig2_4_necrosis_apoptosis.png){ width=96 center }
<p class="credit">Necrosis (plasma-membrane rupture &amp; leakage) vs. Apoptosis (chromatin condensation, blebbing &amp; intact organelles) (Robbins &amp; Cotran 10th Ed., Fig. 2.4).</p>

[[0,1]]
![Intrinsic mitochondrial pathway of apoptosis via BAX BAK channel and caspase activation](lecture_05_cellular_individuality/images/tb_robbins_fig2_14_intrinsic_apoptosis.png){ width=96 center }
<p class="credit">Stress-triggered BAX/BAK activation driving caspase cascade (Robbins 10th Ed., Fig. 2.14).</p>

[[0,2]]
### Why Dying Cells Spike to `50%` `MT-` (`HW Q3`)
1. **Perforation of the plasma membrane:** Mechanical shear, ischemia, or late apoptotic/necrotic pore formation rips holes (`50–200 nm`) in the outer membrane during sample prep.
2. **Size-asymmetric escape (`Stokes–Einstein`):**
   - Soluble **cytoplasmic mRNAs** (`r ≈ 10–30 nm`, high $D$) rapidly diffuse out into the extracellular suspension buffer!
   - Bulky **`0.5–1.0 μm` double-membrane mitochondria** ($50\times$ larger radius, entangled in the collapsed cytoskeleton!) stay **physically trapped inside the dying cell husk**!
3. **Dual forensic signature in `PBMC3k`:**
   - **Inside ruptured cells:** `MT-` fraction skyrockets from `2% → 50%` while `n_genes` collapses!
   - **Outside in empty droplets ("Ambient Soup"):** Lysed debris contaminates empty GEMs—driving **`6.62%` `MT-`** in empty droplets vs. **`2.15%`** in intact cells (**`2.9×` enrichment** of `MT-CO1` &amp; `MT-CO3`)!
:::

---
# Quantitative Leakage Mass Balance &amp; Organ-Specific `MT-` Baselines

:::matrix { cols="48/52" gap="24px" }
[[0,0]]
### Exact Derivation &amp; Why `MAD` Beats Any Fixed Cutoff
Let an intact cell have baseline mitochondrial fraction $f_0 = M_0 / (C_0 + M_0)$.
![Quantitative apoptotic MT leakage mass balance curve across PBMCs, liver, and heart baselines](lecture_05_cellular_individuality/images/part1_mt_leakage_and_tissues.png){ width=98 center }
<p class="credit">Mass-balance MT-% escalation vs. cytoplasmic mRNA loss L, showing PBMC3k 3-MAD (4.43%), 50% husk (L = 98%), and intact liver/heart baselines.</p>

[[0,1]]
If membrane perforation leaks fraction $L \in [0, 1)$ of cytoplasmic mRNA $C_0$ while retaining mitochondrial mRNA $M_0$:

$$f_{\text{MT}}(L) = \frac{M_0}{M_0 + (1 - L)\,C_0} = \frac{f_0}{f_0 + (1 - f_0)(1 - L)}$$
- **Practice 5 `PBMC3k` exact numbers ($f_0 = 2.03\\%$):**
  - **`Median + 3 × 1.4826 MAD = 4.43%`** (`MAD_scaled = 0.80%`): corresponds to **`L ≈ 55%`** cytoplasmic loss and cleanly flags **`95` dying cells (`3.51%`)**!
  - **Homework Q3 (`50% MT-` husk):** Requires **`L ≈ 98%`** cytoplasmic mRNA leakage—virtually all cytosolic transcripts have fled!
- **Why hardcoded `5%` rules fail biologically:**
  - Metabolically intense organs naturally pack far more mitochondria: **Liver (`~6%`)**, **Kidney proximal tubules (`~10%`)**, and **Cardiomyocytes (`~15–30%`)**!
  - A rigid `5%` threshold **amputates healthy heart/kidney cells**, whereas **data-driven `Median + 3 MAD`** adapts automatically to every tissue!
:::

---
# Interactive Lab — Bursting Sparsity &amp; Apoptotic `MT-` Leakage

<div style="float: right; width: 67%; margin: 4px 0 12px 24px;">
  <iframe src="lecture_05_cellular_individuality/demo/single_cell_biology_lab.html" title="Single-Cell Bursting Sparsity and Apoptotic MT Leakage Lab" style="width: 100%; height: 550px; border: 1px solid var(--border-color); border-radius: 10px; background: var(--secondary-bg); display: block;"></iframe>
</div>

### Guided Exploration
- **Tab 1 (`Bursting & 97% Zero Origins`):**
  - Click **`MS4A1 (B cell)`** and **`LYZ (Monocyte)`**: watch **epigenetic lineage silence (`80–88%`)** push zeros far above the dashed Poisson curve.
  - Click **`CD4 (Low-copy)`**: see how `15%` RT capture turns `3.5` true mRNAs into **`>50%` technical dropout**—motivating `CITE-seq` surface antibodies!
  - Drag **burst size `b`** from `0` to `12` to observe super-Poisson zero inflation inside active cells.
- **Tab 2 (`Apoptotic MT- Leakage & Organ MAD`):**
<button class="demo-btn" style="float:right; top:0px" onclick="window.open('lecture_05_cellular_individuality/demo/single_cell_biology_lab.html', '_blank')">Open Fullscreen ↗</button>
  - Compare **`PBMC3k 3-MAD`** (`L = 55%` $\to$ `4.43%`) vs. **`PBMC Husk`** (`L = 98%` $\to$ **`50% MT-`**, **Homework Q3**).
  - Click **`Intact Liver (6%)`**, **`Kidney (10%)`**, and **`Heart (18%)`**: watch the rigid `5%` rule falsely destroy healthy cells while adaptive **`Median + 3 MAD`** protects them!

---
# Pillar 5: Human Peripheral Blood &amp; Ficoll-Paque `PBMC` Isolation

:::matrix { cols="52/46" gap="24px" }
[[0,0]]
![Ficoll-Paque 1.077 g/mL density gradient separation of human whole blood into PBMCs versus pelleted granulocytes and RBCs](lecture_05_cellular_individuality/images/part1_ficoll_pbmc_composition.png){ width=100}
<p class="credit">Ficoll-Paque (1.077 g/mL) density cutoff captures the PBMC buffy coat while pelleting dense granulocytes and erythrocytes.</p>

[[0,1]]
### What Enters (and What Never Enters) `10x PBMC3k`
- **Density-gradient physics (`1.077 g/mL` Ficoll-Paque):**
  - **Pelleted &amp; discarded (`> 1.077 g/mL`):** Dense **Erythrocytes (`1.095 g/mL`, anucleate)** and **Granulocytes / Neutrophils (`1.080 g/mL`)** sink to the bottom!
  - **Clinical caveat:** Neutrophils represent `50–70%` of circulating human leukocytes, yet are **systematically absent** from Ficoll-isolated `PBMC3k` (and fragile due to high endogenous RNases!).
  - **Floating PBMC buffy coat (`~1.065–1.072 g/mL`):** Mononuclear leukocytes—**T cells (`50–70%`)**, **Monocytes (`10–25%`)**, **B cells (`5–15%`)**, **NK cells (`5–15%`)**, and **Dendritic cells (`1–2%`)**—plus tiny residual **anucleate platelets** (`PPBP`, `PF4`).
- **Practice 5 `PBMC3k` benchmark scale:**
  - `737,280` total 10x v1 whitelist droplets $\xrightarrow{\text{Knee Plot}}$ **`2,700` intact cells** $\times$ **`32,738` genes** (`hg19`), bridging directly into Lecture 6 clustering!
:::

---
# `PBMC3k` Lineage Morphology, Canonical Markers &amp; `V(D)J` Diversity

:::matrix { .cards .compact cols="1fr 1fr 1fr" gap="14px" }
[[0,0]]{ .blue }
#### 1. Lymphocytes (`T`, `B`, `NK`)
![Light and electron micrographs of small resting and activated peripheral blood lymphocytes](lecture_05_cellular_individuality/images/tb_abbas_fig2_7_lymphocyte.png){ width=56 center }
<p class="credit">Small resting lymphocytes (A, B) with thin cytoplasmic rim vs. activated lymphoblasts (C, D) (Abbas 7th Ed., Fig. 2-7).</p>

- **Compact (`6–8 μm`):** Dense heterochromatic nucleus + minimal cytoplasm $\implies$ **`~1.8–2.5k` UMIs/cell**.
- **T cells (`50–70%`):** `CD3D`, `IL7R` (`CD4+`), `CD8A`.
- **B cells (`5–15%`):** `MS4A1` (`CD20`), `CD79A`.
- **NK cells (`5–15%`):** `NKG7`, `GNLY`, `GZMB`.

[[0,1]]{ .orange }
#### 2. Monocytes &amp; Dendritic Cells
![Light and electron micrographs of peripheral blood monocytes and tissue macrophages](lecture_05_cellular_individuality/images/tb_abbas_fig2_3_monocyte.png){ width=96 center }
<p class="credit">Large peripheral blood monocyte (A, B) and organelle-rich macrophage (C) (Abbas 7th Ed., Fig. 2-3).</p>

- **Large phagocytes (`12–20 μm`):** Kidney-shaped nucleus + abundant ribosome/lysosome cytoplasm $\implies$ **`3–5×` higher UMIs** (`~4–7k`) than T cells!
- **Classical (`CD14+`):** `CD14`, `LYZ`, `S100A8`, `FTL`.
- **Non-classical (`CD16+`):** `FCGR3A`, `MS4A7`.
- **cDCs (`~1–2%`):** `FCER1A`, `CST3`, `HLA-DRA`.

[[0,2]]{ .purple }
#### 3. Clonal `V(D)J` Repertoire (`10x 5'`)
![Somatic V-D-J recombination and N/P junctional diversity across lymphocyte clones](lecture_05_cellular_individuality/images/tb_abbas_fig8_9_vdj.png){ width=96 center }
<p class="credit">Somatic V–D–J joining + N/P nucleotides create unique 5' CDR3 mRNAs in every B/T clone (Abbas 7th Ed., Fig. 8-9).</p>

- **Somatic recombination (`RAG1/2`):** Randomly rearranges `V–(D)–J` segments + junctional `N/P` bases at the **`5'` variable region** (`CDR3`), yielding `$>10^{11}$` unique receptors!
- **Why `10x 5'` scRNA-seq matters:** Bulk sequencing breaks pairing between heavy/light (`BCR`) or $\alpha/\beta$ (`TCR`) chains; single-cell `5'` capture links **paired clonotype + transcriptome**!
:::

---
# `PBMC3k` Transcriptome Drivers &amp; `UMI` Collision Risk

:::matrix { cols="48/52" gap="24px" }
[[0,0]]
![Top PBMC3k cellular transcriptome driver genes and ambient soup markers](lecture_05_cellular_individuality/images/part1_pbmc3k_top_drivers.png){ width=98 center }
<p class="credit">Dominant transcripts in PBMC3k (MALAT1 #1 driver, B2M ubiquitous MHC-I, ribosomal RPL/RPS, monocyte FTL, and 2.9× ambient-enriched MT-CO1/CO3).</p>

[[0,1]]
### Biology Behind Practice 5 Homework Tasks 3 &amp; 4
- **Homework Task 3 — Why `MALAT1` is `#1` in raw `PBMC3k` counts:**
  - **`MALAT1`** (*Metastasis-Associated Lung Adenocarcinoma Transcript 1*) is an ultra-abundant **`8.7 kb` nuclear speckle `lncRNA`** carrying an internal `A`-rich tract that primes `oligo-dT` beads aggressively—dominating raw gene sums alongside **`B2M`**, **`TMSB4X`**, **`FTL`**, and ribosomal `RPL`/`RPS` genes!
- **Homework Task 4 — Why ultra-abundant genes cause `UMI` collisions:**
  - `10x v1/v2` uses a **`10-nt` UMI** $\implies$ $N = 4^{10} = \mathbf{1{,}048{,}576}$ distinct tags per gene per cell.
  - If a hyper-expressed gene (e.g., `MALAT1` or immunoglobulin in a plasma cell) captures $k = 50{,}000$ molecules in one droplet, random birthday collisions yield only:
    $$E = N\left[1 - \left(1 - \frac{1}{N}\right)^k\right] = \mathbf{48{,}827}$$
    observed UMIs ($\mathbf{1{,}173}$ lost!)
  - Upgrading to **`12-nt` UMIs (`10x v3`, $4^{12} = 16.8\text{M}$)** cuts that collision loss `16×` (to `~74` molecules)!
:::

---
# Pillar 6: Surface Proteomes &amp; Open Chromatin 

:::matrix { .cards .compact cols="45/55" gap="18px" }
[[0,0]]{ .blue }
#### 1. Surface Proteome: `CITE-seq` &amp; `Cell Hashing`
![Class I MHC heterodimer with ubiquitous beta-2 microglobulin surface subunit](lecture_05_cellular_individuality/images/tb_abbas_fig6_10_mhci_b2m.png){ width=56 center }
<p class="credit">Class I MHC + invariant β2-microglobulin (B2M) surface complex present on every nucleated human cell (Abbas 7th Ed., Fig. 6-10).</p>

- **mRNA vs. protein copy discordance:** Stable surface receptors (`CD4`, `CD8`, `CD19`, `CD14`) sit at **`10⁴–10⁶` proteins/cell** even when cognate mRNAs sit at `1–10` copies (`50–80%` RT dropout!).
- **`CITE-seq` (`ADTs`):** Conjugating `Poly(A)` DNA barcodes to monoclonal antibodies lets the *same* `10x` bead capture **mRNA + surface proteins** simultaneously!
- **`Cell Hashing` (`HTOs`):** Barcoded anti-**`B2M`** / `CD298` antibodies tag every nucleated sample before super-loading (`8×` samples/lane + direct cross-sample doublet removal!).

[[0,1]]{ .purple }
#### 2. Open Chromatin: `10x Multiome` (`scATAC-seq`)
![Nucleosome core particles wrapping 147 bp of DNA with exposed linker DNA and 200 bp ladder](lecture_05_cellular_individuality/images/tb_cooper_fig6_16_nucleosome.png){ width=63}
<p class="credit">147 bp nucleosome core particles separated by exposed linker DNA yielding periodic ~200 bp cleavage ladders (Cooper 8th Ed., Fig. 6.16).</p>

- **Physical chromatin barrier:** Wrapping `147 bp` of DNA tightly around histone octamers (`H2A/H2B/H3/H4`) shields heterochromatin, while active promoters and lineage enhancers expose **nucleosome-free linker DNA**.
- **Hyperactive `Tn5` transposase (`scATAC-seq`):** Cuts and tags *only* accessible linker DNA, producing the hallmark periodic **`~100 bp` (NFR), `~200 bp` (mono-), and `~400 bp` (di-nucleosome)** insert ladder!
- **`10x Multiome`:** Profiles **`scATAC-seq` + `snRNA-seq`** from the *exact same nucleus*, linking distal enhancer opening directly to target gene transcription!
:::

---
# Biology-to-Digital Traceability Map (`Part 1` $\to$ `Parts 2–4`)

:::matrix {cols="1fr" .smaller-table}
[[0,0]]
| Part 1 Biological / Biophysical Mechanism | Part 2 Wet-Lab / Microfluidic Design | Part 3 Algorithmic / Statistical Solution | Practice 5 (`PBMC3k`) Proof |
| :--- | :--- | :--- | :--- |
| **Epigenetic lineage silencing &amp; Simpson paradox** | Isolate intact single cells into `1 nL` oil droplets (`GEMs`) | `Scrublet` detects fake heterotypic hybrids (`B + Mono`) | `2,700` individual PBMCs resolve T, B, NK, Mono, DC |
| **`30×` cell-volume &amp; mRNA-budget scaling** | `1,000×` droplet dilution; rescue small lymphocytes/platelets | **`Knee Plot`** + **`EmptyDrops`** + **`CP10k`** scaling | Platelets (`~400` UMI) vs. Monocytes (`~5k` UMI); `n_genes ≤ 2,500` |
| **Two-state bursting + `10–20%` RT thinning** | `Poly(dT)` + `TSO` + **`UMI` before PCR** (`HW Q5`) | **Sparse `CSR`/`CSC`** (`40×` RAM save); NB vs. Poisson | **`97.4%` zeros**, `~800` median genes, `Var/μ = 3.78` at `μ ≥ 1` |
| **Non-ionic CMC micelles, `DTT` redox &amp; `Re ≈ 0.1`** | Laminar flow-focusing + close-packed hydrogel beads (`82%`) | Poisson multiplet collision curve ($\lambda$ loading trade-off) | `737,280` droplets $\to$ sharp microfluidic knee at `2,700` cells |
| **ECM integrin anchoring (`37 °C` vs. `4 °C` / nuclei)** | Cold proteases or **`snRNA-seq`** nuclei for frozen solid organs | Intron-aware counting; near-zero `MT-` in nuclei | Blood PBMCs skip digestion (`0` collagenase stress!) |
| **`16.6 kb` `mtDNA` (`13` `MT-`) + asymmetric leakage** | Gentle handling &amp; viability QC before chip loading | **Robust `Median + 3 × 1.4826 MAD`** (`HW Tasks 1–2`) | `2.03%` med $\to$ **`4.43%`** (`95` cells); **`50%`** husk (`HW Q3`); **`6.62%`** soup |
| **Ficoll `1.077 g/mL`, `MALAT1`/`B2M` &amp; `V(D)J`** | Ficoll buffy coat; `10-nt` $\to$ `12-nt` UMIs; `10x 5'` V(D)J | **Occupancy birthday-collision math** (`HW Task 4`) | **`MALAT1`** #1 (`HW Task 3`); `1,173` collisions at `k = 50k` |
| **`10⁵` surface proteins (`B2M`/`CD4`) &amp; `147 bp` nucleosomes** | **`CITE-seq` (`ADTs`)**, **`Cell Hashing` (`HTOs`)**, **`Multiome`** | Demultiplexing super-loaded doublets; peak-to-gene links | Resolves `CD4` mRNA dropout &amp; enables `8×` super-loading |
:::

---
# Summary: Biological Foundations of Single-Cell RNA-Seq

:::matrix { .cards cols="1fr 1fr 1fr" gap="16px" }
[[0,0]]{ .blue }
#### 1. Heterogeneity &amp; Bursting Sparsity
- Lineage **heterochromatin silencing** (`>50%` genes OFF) drives **Simpson's bulk paradox** and explains why heterotypic doublets fabricate fake cell states.
- Cellular mRNA spans **`30×`** from platelets to monocytes (`CP10k` &amp; `EmptyDrops`).
- **`PBMC3k`'s `97.4%` zeros** combine lineage silence, two-state bursting (`Var/μ = 3.78`), and `10–20%` Poisson RT dropout.

[[0,1]]{ .orange }
#### 2. Lysis, Laminar Flow &amp; Apoptosis
- Non-ionic **CMC micelles** lyse membranes without denaturing `M-MLV RT`, while **`DTT`** dissolves disulfide beads and **`Re ≈ 0.1`** ensures laminar droplet formation.
- **Size-asymmetric leakage** (`15 nm` mRNAs diffuse out `50×` faster than trapped `0.75 μm` mitochondria) spikes dying cells from **`2% → 50%` `MT-`** and enriches ambient soup `3×` (`6.62%`).
- Organ baselines (`2%` PBMC vs. `15%+` heart) make **`Median + 3 MAD`** essential.

[[0,2]]{ .green }
#### 3. Human PBMCs &amp; Multimodal Layers
- **Ficoll (`1.077 g/mL`)** isolates T (`CD3D`), Monocytes (`CD14`/`LYZ`), B (`MS4A1`), NK (`NKG7`), and DCs while pelleting neutrophils and RBCs.
- Hyper-abundant **`MALAT1`** (`#1` driver) and `B2M` motivate `12-nt` UMIs against birthday collisions.
- Ubiquitous **`B2M`** / `CD` surface antigens and **`147 bp` nucleosome linkers** power **`CITE-seq`**, **`Cell Hashing`**, and **`10x Multiome`**.
:::

> **Transition to Part 2 (Instrumental Methods):** Now that we understand cellular RNA budgets, non-ionic lysis, `Re ≪ 1` streamlines, apoptotic leakage, and PBMC surface biology, how does a **`10x Chromium` microfluidic chip** physically assemble `1 nL` gel-bead emulsions, barcode transcripts with `CB + UMI`, and sequence them cleanly?

---
# Reference Textbooks &amp; Primary Sources (Part 1)

:::matrix { cols="1fr 1fr" gap="22px" }
[[0,0]]
### Core Textbooks (Figures &amp; Mechanisms)
1. **Abbas, A. K., Lichtman, A. H. &amp; Pillai, S.** *Cellular and Molecular Immunology*, 7th Ed. (Elsevier / Saunders, 2012) — Ch. 2 (`Figs. 2-3, 2-7, 2-9`), Ch. 6 (`Fig. 6-10` MHC-I/`B2M`), Ch. 8 (`Fig. 8-9` `V(D)J`).
2. **Kumar, V., Abbas, A. K. &amp; Aster, J. C.** *Robbins &amp; Cotran Pathologic Basis of Disease*, 10th Ed. (Elsevier, 2021) — Ch. 2 (`Figs. 2.4, 2.14` necrosis vs. apoptosis &amp; mitochondrial pathway).
3. **Nelson, D. L. &amp; Cox, M. M.** *Lehninger Principles of Biochemistry*, 8th Ed. (W. H. Freeman, 2021) — Ch. 11 (`Figs. 11-1, 11-9` micelles &amp; detergent solubilization), Ch. 19 (`OXPHOS`/`mtDNA`), Ch. 26 (`RT`).
4. **Cooper, G. M.** *The Cell: A Molecular Approach*, 8th Ed. (Oxford Univ. Press, 2019) — Ch. 6 (`Figs. 6.16, 6.17` nucleosomes &amp; chromatin), Ch. 13 (`Figs. 13.1, 13.4` mitochondrion &amp; `16.6 kb` `mtDNA`), Ch. 16 (`Fig. 16.17` ECM/integrins).

[[0,1]]
### Biophysics, Cell Biology &amp; Primary scRNA-Seq Papers
5. **Phillips, R., Kondev, J., Theriot, J. &amp; Garcia, H. G.** *Physical Biology of the Cell*, 2nd Ed. (Garland Science, 2013) — Ch. 12 (`Fig. 12.12` Reynolds laminar flow), Ch. 13 (`Fig. 13.4` diffusion scaling), Ch. 19 (`Figs. 19.36, 19.37` two-state bursting &amp; Fano factor).
6. **Lodish, H., Berk, A., Kaiser, C. A., et al.** *Molecular Cell Biology*, 9th Ed. (Macmillan, 2021) — Ch. 7 (Chromatin), Ch. 10 (Membrane detergents), Ch. 22 (Regulated apoptosis).
- **Zheng, G. X. Y. et al.** (2017). Massively parallel digital transcriptional profiling of single cells. *Nat. Commun.*, 8, 14049 (`10x PBMC3k` benchmark).
- **Stoeckius, M. et al.** (2017/2018). `CITE-seq` (*Nat. Methods*, 14, 865) &amp; `Cell Hashing` (*Genome Biol.*, 19, 224).
- **Lun, A. T. L. et al.** (2019) `EmptyDrops` (*Genome Biol.*, 20, 63); **Wolock, S. L. et al.** (2019) `Scrublet` (*Cell Syst.*, 8, 281).
:::

<!--
VERIFIED READ-ONLY TEXTBOOK MANIFEST (/data/BooksSorting/ — DO NOT MODIFY):
1. Біологія/Імунологія/Abbas A., Lichtman A., Pillai S., Cellular and molecular immunology.pdf
2. Біологія/Молекулярна біологія/Lodish H., Berk A., Kaiser C., Krieger M., Bretscher A., Ploegh H., Martin K., Yaffe M., Amon A., Molecular Cell Biology.pdf
3. Медицина/Kumar V., Abbas A., Aster J., Robbins and Cotran Pathologic basis of disease.pdf
4. Хімія/Біохімія/Nelson D., Cox M., Lehninger principles of biochemistry, Ed.8.pdf
5. Біологія/Молекулярна біологія/Cooper G., The Cell. A Molecular Approach.pdf
6. Біологія/Системна біологія/Phillips R., Kondev J., Theriot J., Garcia H., Physical Biology of the Cell.pdf
-->
