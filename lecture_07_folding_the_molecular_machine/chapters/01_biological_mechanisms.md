:::titlepage
[[top]]
Lecture 7: Folding the Molecular Machine
[[title]]
Part 1: Biological Mechanisms
[[subcaption]]
Ribosomal Synthesis &amp; Chirality · Peptide Resonance &amp; Sterics · Secondary Motifs · Folding Thermodynamics · Model Machines (`6LU7`, `TRPV1`, `1D3Z`) · Structural Biophysics
:::

---

# Biological Roadmap

A linear 1D polypeptide synthesized by the ribosome folds spontaneously into a precise 3D molecular machine whose covalent geometry, folding thermodynamics, and atomic dynamics dictate every structural assay in **Part 2** and coordinate algorithm in **Parts 3–4**:

:::static-diagram { width=96% center }
{
  "nodes": [
    { "id": "p1", "label": "1. Translation &\nPeptide Planarity",  "x": 15,   "y": 55, "width": 178, "height": 70, "style": "fill: #7c3aed; color: #fff;" },
    { "id": "p2", "label": "2. Pauli Sterics &\nRamachandran",      "x": 215,  "y": 55, "width": 178, "height": 70, "style": "fill: #2563eb; color: #fff;" },
    { "id": "p3", "label": "3. α-Helices,\nβ-Sheets & Turns",       "x": 415,  "y": 55, "width": 178, "height": 70, "style": "fill: #ea580c; color: #fff;" },
    { "id": "p4", "label": "4. Hydrophobic Fold,\nFunnels & IDPs",  "x": 615,  "y": 55, "width": 178, "height": 70, "style": "fill: #16a34a; color: #fff;" },
    { "id": "p5", "label": "5. Hero Machines\n6LU7, TRPV1, 1D3Z",   "x": 815,  "y": 55, "width": 182, "height": 70, "style": "fill: #0d9488; color: #fff;" },
    { "id": "p6", "label": "6. Bragg, Electrons\n& NMR Tumbling",   "x": 1020, "y": 55, "width": 182, "height": 70, "style": "fill: #0284c7; color: #fff;" }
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

:::matrix { .cards cols="1fr 1fr 1fr" gap="18px" margin-top: 14px; }
[[0,0]]{ .purple }
#### Backbone Geometry (Pillars 1–2)
L-chirality, resonant planar peptide units ($\omega \approx 180^\circ$), and $r^{-12}$ Pauli clashes compress 3D folding onto $(\phi, \psi)$ valleys (`Gly`/`Pro` exceptions).

[[0,1]]{ .green }
#### Folding &amp; Dynamics (Pillars 3–4)
Backbone H-bond ladders, entropic hydrophobic collapse, and rugged folding funnels create marginally stable cores (`5–15 kcal/mol`) alongside mobile loops and `IDPs`.

[[0,2]]{ .teal }
#### Machines &amp; Physics (Pillars 5–6)
`SARS-CoV-2` $M^{\text{pro}}$ (`6LU7`), membrane `TRPV1` (`3J5P`), and dynamic `Ubiquitin` (`1D3Z`) illustrate how Bragg diffraction, Cryo-EM, and NMR tumbling complement each other.
:::

---

# Pillar 1: Ribosomal Synthesis &amp; L-Amino Acid Homochirality

:::matrix { cols="50/50" gap="24px" }
[[0,0]]
- **Directional Polymerization (`N → C`):** Inside the ribosome's `23S`/`28S` rRNA **peptidyl-transferase ribozyme**, the $\alpha$-amino nitrogen of the `A`-site aminoacyl-tRNA attacks the `P`-site ester carbonyl, extending the polypeptide strictly from **`N`-terminus to `C`-terminus** at `~5–20 aa/s`.
- **Co-Translational Folding Tunnel:** The nascent chain threads through a `~100 Å`-long, `10–20 Å`-wide ribosomal exit tunnel where compact $\alpha$-helices already begin nucleating before the C-terminus is even synthesized!
- **Universal `L`-Homochirality (`(2S)` Configuration):**
  - Every ribosomal proteinogenic amino acid (except achiral **Glycine** and CIP-priority **`(2R)`-Cysteine**) is strictly the **`L`-enantiomer**—fixing the side-chain $C_\beta$ on one exact face of the tetrahedral $C_\alpha$ center!
  - Mirroring an L-protein produces a non-superposable **`D`-protein** that cannot fit chiral enzyme active sites or natural ligands.
- **Direct Bridge to Part 3 (`SE(3)` Chirality Guard):** Biological homochirality is why 3D structural superposition (`Kabsch SVD`) **forbids mirror reflections** ($\det(R) = +1 \in \text{SO}(3)$) and why distance-geometry reconstructions (`Classical MDS`) must pick the L-handed sign ($\pm X$)!

[[0,1]]
![Ribosomal peptidyl-transferase peptide bond formation](lecture_07_folding_the_molecular_machine/images/tb_lehninger_fig27_29_ribosome.png){ width=76% center }
<p class="credit">Peptidyl-transferase peptide-bond formation inside the ribosome P and A sites (Lehninger Principles of Biochemistry 8th Ed., Fig. 27-29).</p>

![L-Alanine versus D-Alanine stereoisomers](lecture_07_folding_the_molecular_machine/images/tb_lehninger_fig3_3_chirality.png){ width=74% center }
<p class="credit">Non-superposable mirror-image L- and D-alanine enantiomers around tetrahedral Cα (Lehninger 8th Ed., Fig. 3-3a).</p>
:::

---

# Peptide Bond Resonance, Planarity &amp; Proline *cis*/*trans*

:::matrix { cols="50/50" gap="24px" }
[[0,0]]
- **Delocalized Amide Resonance:** The nitrogen lone pair delocalizes into the carbonyl $\pi^*$ orbital ($\ce{-C(=O)-NH- <-> -C(O^-)=N^+H-}$), imparting **`~40%` double-bond character** to the peptide $\ce{C-N}$ link:
  - Shortens $\ce{C-N}$ from `1.46 Å` (single) to **`1.32–1.33 Å`** and locks nitrogen in planar $sp^2$ geometry (`~18–20 kcal/mol` rotation barrier!).
  - Creates a strong permanent electric dipole (`~3.5 D`) pointing from carbonyl $\ce{O}^{\delta-}$ to amide $\ce{H}^{\delta+}$.
- **Rigid Six-Atom Planes:** Atoms $C_{\alpha,i}, \text{C}_i, \text{O}_i, \text{N}_{i+1}, \text{H}_{i+1}, C_{\alpha,i+1}$ lie in one flat plane, fixing adjacent $C_\alpha\text{–}C_\alpha$ spacing at **`~3.8 Å`** (`trans`, $\omega \approx 180^\circ$).
- **Why *trans* Dominates (`>99.95%`) — Except Before Proline:**
  - In normal amino acids, *cis* ($\omega \approx 0^\circ$) slams consecutive $C_\alpha$ groups together (`~1,000:1` *trans* preference).
  - In **Proline**, the cyclic pyrrolidine ring's $C_\delta$ clashes similarly in *both* isomers—raising *cis*-Proline frequency to **`~5–6%`** (often rate-limiting during folding until accelerated by **peptidyl-prolyl isomerases**, `PPIases`)!

[[0,1]]
![Planar peptide group resonance and hinged planes](lecture_07_folding_the_molecular_machine/images/tb_lehninger_fig4_2_peptide.png){ width=94% center }
<p class="credit">Amide resonance structures (a) and rigid 6-atom peptide planes rotating around φ and ψ hinges at Cα (Lehninger 8th Ed., Fig. 4-2a–b).</p>

![Trans versus cis peptide isomers of Proline](lecture_07_folding_the_molecular_machine/images/tb_lehninger_fig4_7_proline_cis.png){ width=62% center }
<p class="credit">Trans vs. cis peptide bond equilibrium preceding cyclic Proline (~6% cis vs. &lt;0.05% for other residues) (Lehninger 8th Ed., Fig. 4-7).</p>
:::

---
# Pillar 2: Backbone Dihedrals, Pauli Repulsion &amp; Ramachandran Basins

:::matrix { cols="50/50" gap="24px" }
[[0,1]]
- **Quantum Pauli Steric Walls (Lennard–Jones Potential):** When non-bonded electron clouds approach closer than their van der Waals sum $r_0$, Pauli exclusion drives an exponential **$1/r^{12}$ repulsive cliff**:
$$V_{\text{LJ}}(r) = 4\varepsilon\!\left[\left(\frac{r_0}{r}\right)^{12} - \left(\frac{r_0}{r}\right)^{6}\right]$$
- **Allowed Basins vs. Steric Residue Exceptions:**
  - Hard-sphere clashes forbid **`>75%`** of the $(\phi, \psi)$ torus, carving out the **right-handed $\alpha$-helix** (`−60°, −45°`) and **$\beta$-sheet** (`−135°, +140°`) valleys while tetrahedral $C_\beta \cdots \text{O}_{i-1}$ clashes block nearly the entire $+\phi$ half!
  - **Glycine (`R = -H`, achiral):** Carrying no $C_\beta$, Glycine escapes the $+\phi$ clash wall—unlocking symmetric flexibility, tight turns, and the **left-handed $\alpha_L$** pocket (`+60°, +45°`).
  - **Proline (cyclic ring):** Locks $\phi \approx -63^\circ$ into a narrow vertical corridor and lacks an amide $\ce{N-H}$ H-bond donor (kinking helices and producing **zero cross-peak** in $\ce{^{1}H-^{15}N}$ NMR `HSQC`!).

[[0,0]]
- **Dimensionality Collapse to Two Hinges per Residue:** Because $\omega$ is frozen near $180^\circ$, the entire backbone conformation of a `306`-residue enzyme (`6LU7`) reduces to just two rotatable single-bond dihedrals per amino acid:
  - **$\phi$** ($\ce{C_{i-1}-N_i-C_{\alpha,i}-C_i}$): rotation around the $\ce{N-C}_\alpha$ bond.
  - **$\psi$** ($\ce{N_i-C_{\alpha,i}-C_i-N_{i+1}}$): rotation around the $\ce{C}_\alpha\ce{-C}$ bond.

:::matrix{cols="50/50"}
[[0,0]]
![Lennard-Jones 12-6 potential energy curve](lecture_07_folding_the_molecular_machine/images/tb_atkins_fig14b_8_lj.png){width=100}
<p class="credit">Lennard-Jones potential balancing steep short-range 1/r¹² Pauli repulsion against weak −1/r⁶ dispersion attraction (Atkins Physical Chemistry 12th Ed., Fig. 14B.8).</p>
[[0,1]]
![Ramachandran plot showing allowed secondary structure regions](lecture_07_folding_the_molecular_machine/images/tb_lehninger_fig4_8_ramachandran.png){width=100}
<p class="credit">Ramachandran conformational map showing sterically allowed right-handed α-helix, β-sheet, collagen, and left-handed α regions (Lehninger 8th Ed., Fig. 4-8a).</p>
:::
:::

---

# Pillar 3: Secondary Structure — $\alpha$-Helices vs. $\beta$-Sheets

Because burying polar backbone $\ce{C=O}$ and $\ce{N-H}$ groups inside a water-free hydrophobic protein core costs **`~5 kcal/mol` per unsatisfied H-bond**, polypeptides nucleate regular **self-satisfying H-bond ladders**:

:::matrix { cols="1fr 1fr" gap="22px" .cards .compact }
[[0,0]]{ .blue }
#### 1. Right-Handed $\alpha$-Helix
![Models of the right-handed alpha helix](lecture_07_folding_the_molecular_machine/images/tb_lehninger_fig4_3_alpha_helix.png){ width=96% center }
<p class="credit">Right-handed α-helix geometry (5.4 Å pitch, 3.6 residues/turn), axial core packing, and amphipathic helical wheel (Lehninger 8th Ed., Fig. 4-3).</p>

- **Local $i \to i+4$ H-bonding:** Every backbone carbonyl $\ce{C=O}_i$ forms a nearly linear H-bond (`~2.9 Å`) to amide $\ce{H-N}_{i+4}$, yielding **`3.6` residues/turn** (`1.5 Å` axial rise, **`5.4 Å` pitch**).
- **Tight core &amp; macro-dipole:** Side chains radiate outward (`3.6` periodicity yields amphipathic helices in membranes and globular surfaces!), while aligned peptide dipoles add into a **`+0.5 e` (`N`) $\to$ `−0.5 e` (`C`) helix macro-dipole** that stabilizes anions and ions!

[[0,1]]{ .orange }
#### 2. Antiparallel &amp; Parallel $\beta$-Sheets
![Antiparallel versus parallel beta pleated sheets](lecture_07_folding_the_molecular_machine/images/tb_lehninger_fig4_5_beta_sheet.png){ width=44% center }
<p class="credit">Antiparallel (7.0 Å repeat, linear H-bonds) vs. parallel (6.5 Å repeat, angled H-bonds) pleated β-sheets (Lehninger 8th Ed., Fig. 4-5b–c).</p>

- **Extended pleated strands (`~3.3–3.5 Å`/res):** Adjacent side chains alternate sharply above and below the pleated plane, forming rigid lateral H-bond cross-links between sequence-distant strands (`~4.8 Å` inter-strand spacing).
- **Strand polarity governs H-bond linearity:** **Antiparallel** strands (`N→C` paired against `C→N`) form collinear, geometrically optimal H-bonds (`7.0 Å` repeat), whereas **parallel** strands (`N→C` beside `N→C`) force angled, slightly weaker H-bonds (`6.5 Å`) and almost always bury inside hydrophobic cores!
:::

---
# $\beta$-Turns, Supersecondary Motifs &amp; Covalent Disulfides

Connecting rigid $\alpha$-helices and $\beta$-strands into a compact globular enzyme requires sharp **chain reversals**, recurring **supersecondary motifs**, and extracellular **covalent locks**:

:::matrix { cols="1fr 1fr" gap="22px" .cards .compact }
[[0,0]]{ .purple }
#### 1. Tight `180°` $\beta$-Turns (`Pro` &amp; `Gly`)
![Type II beta turn with Glycine at position 3](lecture_07_folding_the_molecular_machine/images/tb_lehninger_fig4_6_beta_turn.png){ width=57}
<p class="credit">Type II β-turn stabilized by an i → i+3 H-bond requiring sterically tiny Gly at position 3 (Lehninger 8th Ed., Fig. 4-6).</p>

- **Sharp surface hairpins:** Four consecutive residues reverse chain direction by `180°`, braced by an **$i \to i+3$** backbone H-bond on the solvent-exposed surface.
- **Why `Pro` &amp; `Gly` dominate turns:** `cis`-**Proline** naturally kinks position `2`, while achiral **Glycine** (`R = -H`) occupies position `3` where any $C_\beta$ side chain would slam directly into carbonyl `2`!

[[0,1]]{ .green }
#### 2. Supersecondary Motifs, Domains &amp; Disulfides
![Beta-alpha-beta loop and beta-barrel supersecondary motifs](lecture_07_folding_the_molecular_machine/images/tb_lehninger_fig4_16_motifs.png){width=83}
<p class="credit">Recurring supersecondary architectures: right-handed β–α–β crossover loop (a) and closed β-barrel domain (b) (Lehninger 8th Ed., Fig. 4-16).</p>

- **Modular domains:** Motifs ($\beta$-hairpins, right-handed $\beta\text{-}\alpha\text{-}\beta$ loops, $\beta$-barrels) assemble into independently folding **structural domains** (`~50–250 aa`)—the evolutionary LEGO bricks of multi-domain enzymes (`6LU7`'s 3 domains!).
- **Disulfide bridges ($2\,\ce{Cys-SH} \rightleftharpoons \ce{Cys-S-S-Cys}$):** In oxidizing compartments (ER lumen, secreted enzymes, antibodies), covalent disulfide cross-links slash unfolded-state entropy to lock native topology; reducing cytosol (high `GSH`) keeps cytosolic `Cys` thiols free!
:::

---

# Pillar 4: The Hydrophobic Effect &amp; Anfinsen's Dogma

What physical force drives a disordered polypeptide to collapse into a single unique native fold—and where is the blueprint of that 3D structure stored?

:::matrix { cols="1fr 1fr" gap="22px" .cards .compact }
[[0,0]]{ .blue }
#### 1. Entropic Hydrophobic Collapse
![Ordered water clathrate cages surrounding hydrophobic chains](lecture_07_folding_the_molecular_machine/images/tb_lehninger_fig2_7_hydrophobic.png){ width=51% center }
<p class="credit">Highly ordered H₂O clathrate cages around exposed nonpolar groups vs. bulk flickering water clusters (Lehninger 8th Ed., Fig. 2-7a).</p>

- **Driven by solvent entropy, not oil-oil attraction:** Exposed nonpolar side chains (`Leu, Ile, Val, Phe, Trp`) force surrounding water into rigid, low-entropy H-bonded **clathrate cages**.
- **Thermodynamic balance ($\Delta G = \Delta H - T\Delta S$):** Sequestering hydrophobic residues into the protein core liberates ordered cage water ($\Delta S_{\text{water}} \gg 0$), paying the massive entropic cost ($\Delta S_{\text{chain}} < 0$) of pinning the flexible backbone!

[[0,1]]{ .green }
#### 2. Anfinsen's Ribonuclease A Proof (1961)
![Anfinsen denaturation and spontaneous refolding of Ribonuclease A](lecture_07_folding_the_molecular_machine/images/tb_lehninger_fig4_25_anfinsen.png){ width=30% center }
<p class="credit">Urea + β-mercaptoethanol completely unfolds RNase A; dialyzing both away spontaneously restores all 4 native disulfides and catalytic activity (Lehninger 8th Ed., Fig. 4-25).</p>

- **Random pairing would fail `99%` of the time:** Eight `Cys` residues can pair into `7 × 5 × 3 × 1 = 105` distinct 4-disulfide isomers—yet removing urea and $\beta$-ME restored **`~100%` native pairing &amp; activity**!
- **Anfinsen's Thermodynamic Hypothesis:** A protein's **1D amino-acid sequence alone encodes its native 3D global free-energy minimum**—the foundational theorem that makes structure prediction (`AlphaFold`, Lecture 8) physically possible!
:::

---
# Marginal Stability &amp; Gibbs–Helmholtz Folding Thermodynamics

:::matrix { cols="50/50" gap="20px" }
[[0,0]]
- **The Paradox of Razor-Thin Native Stability:** Hundreds of backbone H-bonds, hydrophobic contacts, and van der Waals interactions sum to huge favorable enthalpy ($\Delta H \sim -100\text{ kcal/mol}$), yet nearly cancel against huge chain conformational entropy loss ($-T\Delta S \sim +90\text{ kcal/mol}$)!
- **Net stability is only $\Delta G_{\text{fold}} \approx \mathbf{-5\text{ to }-15\text{ kcal/mol}}$:**
  - Equivalent to the energy of just **`3–5` hydrogen bonds**!
  - Explains why a **single buried point mutation** (swapping a core `Val` for `Asp` or disrupting `BRCA1` `RING`/`BRCT`, Lecture 3) or a brief **`+9 °C` heat shock** (Lecture 4) can cooperatively unfold an enzyme!
- **Why Both Heat AND Cold Denature Proteins:** Burying hydrophobic cores lowers heat capacity ($\Delta C_p < 0$), bending $\Delta G_{\text{fold}}(T)$ into an inverted parabola:
$$\Delta G(T) = \Delta H_m\\!\left(1 - \frac{T}{T_m}\right) + \Delta C_p\\!\left[(T - T_m) - T\ln\frac{T}{T_m}\right]$$
  - Above $T_m$: chain entropy $T\Delta S_{\text{chain}}$ wins (**heat denaturation**).
  - Below `~0 °C`: bulk water itself freezes into ordered cages, weakening the hydrophobic entropy bonus (**cold denaturation**).

[[0,1]]
$~$
![Marginal stability Gibbs-Helmholtz folding curve](lecture_07_folding_the_molecular_machine/images/part1_folding_thermodynamics.png){ width=96%}

> **Why Evolution Avoids Hyper-Rigid Proteins:** Marginal stability is a feature, not a bug—enzymes need conformational flexibility (`k_B T` breathing) for substrate binding, allosteric switching, and timely proteasomal turnover!
:::

---

# Levinthal's Paradox, Folding Funnels, Chaperones &amp; Amyloids

:::matrix { cols="50/50" gap="24px" }
[[0,0]]
- **Levinthal's Paradox (1969):** Even if each residue in a small `100-aa` protein sampled only `3` Ramachandran states, there are $3^{100} \approx \mathbf{5 \times 10^{47}}$ conformations—at `10¹³` flips/s, an exhaustive blind search would take **$10^{27}$ years** ($>10^{17}\times$ the age of the universe!), yet real proteins fold in **`ms–s`**!
- **Resolution — The 3D Folding Funnel:** Folding is **not** a flat golf-course random walk; every locally correct native contact lowers free energy, biasing thousands of parallel routes downhill along a funnel toward native state **`N`**.
- **Rugged Traps &amp; Molecular Chaperones (`Hsp70` / `GroEL–GroES`):**
  - Inside a crowded cell (`~300 mg/mL` macromolecules!), partially folded intermediates expose sticky hydrophobic patches and can get stuck in **local kinetic valleys** or clump into insoluble aggregates.
  - ATP-driven **`Hsp70`** clamps and **`GroEL–GroES`** "Anfinsen cages" isolate single unfolded chains so they get a fresh, aggregation-free attempt to descend the funnel.
- **When Folding Fails — Cross-$\beta$ Amyloid Fibrils:** Misfolded $\beta$-strands can stack intermolecularly into ultra-stable, protease-resistant **cross-$\beta$ amyloid fibers**—deeper in free energy than the native state—driving Alzheimer's (`Aβ`), Parkinson's ($\alpha$-synuclein), and prion diseases!

[[0,1]]
![Smooth versus rugged 3D protein folding funnels](lecture_07_folding_the_molecular_machine/images/tb_lehninger_fig4_27_funnel.png){ width=84% center }
<p class="credit">Smooth (a) vs. rugged (b) free-energy folding funnels guiding parallel pathways downhill to native minimum N (Lehninger 8th Ed., Fig. 4-27).</p>

![Amyloid beta peptide misfolding into cross-beta fibrils](lecture_07_folding_the_molecular_machine/images/tb_lehninger_fig4_29_amyloid.png){ width=84% center }
<p class="credit">Helical amyloid-β monomer (b) refolding into stacked intermolecular cross-β amyloid fibrils (c) (Lehninger 8th Ed., Fig. 4-29b–c).</p>
:::

---
# Conformational Dynamics, IDPs &amp; DW Thermal Disorder

:::matrix { cols="50/50" gap="24px" }
[[0,0]]
- **Native Proteins Are Ensembles, Not Static Statues:**
  - Even folded enzymes exhibit a steep mobility gradient—tightly packed hydrophobic cores vibrate by only `~0.4 Å`, whereas solvent-exposed binding loops and termini fluctuate across `>1–3 Å` or switch between functional conformers!
  - **Intrinsically Disordered Proteins (`IDPs`, `~30–40%` of human proteome):** Rich in charged/polar residues and depleted in bulky hydrophobics (`Leu, Ile, Phe, Trp`), segments like the **`p53` C-terminus** remain unstructured alone and **fold upon binding** into distinct shapes for different signaling partners!
- **Debye–Waller Thermal Disorder ($B$-Factor Physics):**
  - In a crystal lattice, isotropic atomic vibration with mean-square displacement $\langle u^2 \rangle$ defines the crystallographic **$B$-factor** (temperature factor):
$
  B = 8\pi^2 \langle u^2 \rangle \quad\Longleftrightarrow\quad \sigma_u = \sqrt{{B}/{8\pi^2}}
$
  - Thermal smearing multiplies every Bragg reflection of spacing $d$ by the **Debye–Waller attenuation factor** $\exp(-B / (2d^2))$—explaining why high-$B$ loops lose high-resolution coherent diffraction intensity and blur out of X-ray electron-density maps!

[[0,1]]
![Intrinsically disordered p53 C-terminus folding upon binding four partners](lecture_07_folding_the_molecular_machine/images/tb_lehninger_fig4_20_idp.png){ width=68}
<p class="credit">Intrinsically disordered p53 C-terminus (PONDR disorder profile) adopting four distinct folds across different binding partners (Lehninger 8th Ed., Fig. 4-20).</p>

![Debye-Waller Bragg attenuation across crystallographic B-factors](lecture_07_folding_the_molecular_machine/images/part1_thermal_bfactor_debye.png){ width=75 center }
:::

---

# Steric Ramachandran, Stability &amp; B-Factors

<iframe src="lecture_07_folding_the_molecular_machine/demo/protein_folding_biophysics_lab.html" title="Interactive Steric Ramachandran, Folding Stability and Debye-Waller Disorder Lab" style="float: right; width: 67%; height: 570px; border: 1px solid var(--border-color); border-radius: 10px; background: #fff; margin: 0 0 0 18px;"></iframe>

Explore the covalent and thermodynamic forces shaping protein 3D coordinates before meeting the experimental instruments in Part 2:

- **Tab 1 — Steric $(\phi, \psi)$ Ramachandran &amp; Pauli Wall:**
  1. Switch between **L-Alanine**, **Glycine**, and **Proline**: watch how deleting $C_\beta$ (`Gly`) doubles allowed area symmetrically while cyclic `Pro` collapses $\phi$ into one narrow vertical corridor.
  2. Click **Left-Handed $\alpha_L$ (`+57°, +47°`)** and **`0°, 0°` Clash** to inspect $r_{\min}$ and the $1/r^{12}$ Pauli steric cliff!
- **Tab 2 — Folding Stability $\Delta G(T)$ &amp; Debye–Waller Disorder:**
  1. Drag **Temperature $T$** past $T_m$ (`66 °C`) and below `0 °C` to observe both heat and cold denaturation across the marginal stability curve.
  2. Compare **Rigid Core (`B = 18`)**, **Surface Loop (`B = 65`)**, and **Disordered Tail (`B = 120`)** at `d = 2.16 Å` to see Bragg intensity collapse!

<div style="position:absolute; top:550px;  left:1200px">
  <a href="lecture_07_folding_the_molecular_machine/demo/protein_folding_biophysics_lab.html" target="_blank" rel="noopener noreferrer" style="display: inline-block; padding: 8px 14px; border-radius: 8px; background: var(--accent-color, #2563eb); color: #fff; text-decoration: none; font-weight: 600; font-size: 0.9em;">Open Fullscreen Lab ↗</a>
</div>

---
# Pillar 5: SARS-CoV-2 Main Protease ($M^{\text{pro}}$ / `6LU7`) Catalysis

:::matrix { cols="54/46" gap="24px" }
[[0,0]]
![SARS-CoV-2 Mpro 3-domain fold and His41-Cys145 catalytic dyad](lecture_07_folding_the_molecular_machine/images/part1_mpro_domain_architecture.png){width=100}

- **Essential Viral Scissors (Practice 7 Hero Machine):** Immediately after `SARS-CoV-2` `+ssRNA` enters a host cell *(Lecture 1)*, host ribosomes translate giant viral polyproteins (`pp1a`/`pp1ab`); **`Mpro` (`3CLpro`, `306 aa`, `PDB: 6LU7`)** cleaves `11` essential viral junctions—without it, replication halts!
- **Obligate Dimer &amp; Covalent Inhibitor `N3`:** Domain **III** (`5`-helix bundle) locks two protomers into an active **`~68 kDa` homodimer** (its `N`-finger shapes the partner's `S1` pocket!). Peptidomimetic **`N3`** mimics the natural substrate and forms an irreversible covalent thioether bond to `Cys145`—making `Mpro` a prime antiviral drug target (`nirmatrelvir`/Paxlovid)!

[[0,1]]
![Chymotrypsin two beta-barrel fold and catalytic pocket](lecture_07_folding_the_molecular_machine/images/tb_lehninger_fig6_24_protease.png){ width=100}
<p class="credit">Chymotrypsin superfamily fold: twin β-barrels (c) forming the substrate-binding cleft, oxyanion hole (Gly193), and nucleophilic pocket (d) analogous to SARS-CoV-2 Mpro (Lehninger 8th Ed., Fig. 6-24c–d).</p>

- **Chymotrypsin-Like Cysteine Protease Mechanism:**
  - Domains **I &amp; II** fold into twin antiparallel **$\beta$-barrels** mirroring classical serine proteases (right), yet swap `Ser195–His57–Asp102` for a **`His41–Cys145` catalytic dyad**.
  - **`His41`** acts as a general base deprotonating **`Cys145`** into a potent nucleophilic **thiolate ($\ce{-S^-}$)** that attacks the substrate carbonyl after `P1-Gln↓`, stabilized by backbone `Gly143`/`Cys145` oxyanion-hole H-bonds!
:::

---

# Membrane Ion Channels (`TRPV1`) &amp; Dynamic Ubiquitin (`1D3Z`)

No single experimental method can solve every macromolecule—compare the two complementary non-crystallographic hero systems of Lecture 7 Part 2:

:::matrix { cols="1fr 1fr" gap="22px" .cards .compact }
[[0,0]]{ .teal }
#### 1. Tetrameric Membrane Channels (`TRPV1` / `3J5P`)
![Tetrameric transmembrane alpha-helix potassium ion channel](lecture_07_folding_the_molecular_machine/images/tb_lehninger_fig11_45_ion_channel.png){ width=96% center }
<p class="credit">Prototypical tetrameric transmembrane α-helix ion channel (KcsA): bilayer-spanning helices (a), C4 symmetric central pore (b), and backbone-carbonyl selectivity filter + pore-helix dipoles (c) (Lehninger 8th Ed., Fig. 11-45).</p>

- **Amphipathic bilayer architecture:** `~20-aa` hydrophobic transmembrane $\alpha$-helices shield backbone H-bonds inside the oily `30 Å` lipid core while polar selectivity-filter loops line a gated central pore (`TRPV1` `~380 kDa` capsaicin/heat-sensing homotetramer!).
- **Why crystals fail $\implies$ Cryo-EM:** Solubilizing flexible membrane complexes in detergent micelles or lipid nanodiscs disrupts rigid 3D crystal contacts—making single-particle **Cryo-EM** (`3.4 Å`, `2013`) transformative!

[[0,1]]{ .purple }
#### 2. Dynamic Ubiquitin (`1D3Z`, `8.6 kDa`)
![Ubiquitin Lys63-Gly76 isopeptide signaling linkage](lecture_07_folding_the_molecular_machine/images/tb_lodish_fig3_39_ubiquitin.png){width=100}
<p class="credit">Covalent isopeptide linkage from Ubiquitin's flexible C-terminal Gly76 to target or inter-ubiquitin Lys side chains (Lys63 signaling; Lys48 proteasomal degradation) (Lodish 9th Ed., Fig. 3-39a).</p>

- **Compact $\beta$-grasp core + flexible tail:** Only `76 aa` (`8.6 kDa`)—a rock-solid mixed $\beta$-sheet + $\alpha$-helix core presenting the **`Leu8–Ile44–Val70`** hydrophobic patch, coupled to a dynamically waving **`RLRGG` C-terminal tail (`72–76`)**!
- **Polyubiquitin code:** E1–E2–E3 ligases link `Gly76` onto substrate or inter-ubiquitin lysines (`Lys48` $\to$ `26S` proteasome degradation; `Lys63` $\to$ DNA-repair/immune signaling).
- **Why Solution NMR excels:** Fast Brownian tumbling (`τ_c ≈ 5 ns`) captures both rigid core coordinates *and* the flexible `72–76` tail ensemble directly in physiological water!
:::

---

# Pillar 6: Wave Diffraction &amp; Nuclear Spin Physics

Determining atomic coordinates (`~1.5 Å` C–C bonds!) demands physical probes whose wavelength or spatial coupling resolves sub-nanometer geometry:

:::matrix { cols="1fr 1fr" gap="22px" .cards .compact }
[[0,0]]{ .blue }
#### 1. Bragg Diffraction (X-Rays) vs. Electron Scattering
![Bragg law X-ray diffraction from periodic crystal planes](lecture_07_folding_the_molecular_machine/images/tb_atkins_fig15b_6_bragg.png){ width=84% center }
<p class="credit">Constructive Bragg interference from crystal lattice planes of spacing d when path difference 2d sinθ equals nλ (Atkins 12th Ed., Fig. 15B.6).</p>

- **Coherent crystal amplification (X-Ray):** `~1 Å` synchrotron X-rays scatter weakly off electron clouds, requiring **`~10¹²` aligned copies** in a periodic crystal so waves interfere constructively whenever **$n\lambda = 2d\sin\theta$** (cryo-cooled to `100 K` to slow hydroxyl-radical radiolysis!).
- **Single-particle Coulomb scattering (Cryo-EM):** `300 keV` electrons ($\lambda_{\text{dB}} = 0.0197\text{ Å}$) interact **`10⁴–10⁵×` more strongly** with atomic electrostatic potentials—imaging single flash-frozen molecules inside amorphous **vitreous ice** (`−183 °C`) with zero crystal needed!

[[0,1]]{ .green }
#### 2. Solution NMR: Through-Space `NOE` ($r^{-6}$) Ensembles
![2D NOESY spectrum, through-space distance restraints, and 3D NMR ensemble](lecture_07_folding_the_molecular_machine/images/tb_lehninger_fig4_31_nmr.png){width=100}
<p class="credit">2D ¹H NOESY off-diagonal cross-peaks (b) yield through-space dipolar distance restraints (c) folded into a 3D conformational ensemble (d) (Lehninger 8th Ed., Fig. 4-31b–d).</p>

- **Chemical shielding &amp; scalar coupling:** Spin-$1/2$ nuclei ($\ce{^{1}H}, \ce{^{15}N}, \ce{^{13}C}$) precess at local Larmor frequencies sensitive to chemical environment ($\delta$ ppm), while through-bond **Karplus $^3J(\phi)$** couplings report backbone torsion angles directly!
- **Through-space dipolar ruler (`NOE`):** Magnetic dipole–dipole cross-relaxation decays steeply as **$\text{NOE} \propto r^{-6}$** (`< 5 Å`), converting dense pairwise proton contacts into a solution **3D structural ensemble** (`1D3Z`)!
:::

---
# Stokes–Einstein Tumbling &amp; Structural Modality Complementarity

:::matrix { cols="50/50" gap="24px" }
[[0,0]]
- **Why Solution NMR Hits a Fundamental Size Wall:**
  - In liquid water of viscosity $\eta$, a globular macromolecule of hydrodynamic radius $r$ tumbles randomly with **Stokes–Einstein rotational correlation time**:
$$\tau_c = \frac{4\pi \eta r^3}{3 k_B T} \propto \text{MW}$$
  - Slow tumbling prevents rapid motional averaging of local dipolar magnetic fields, causing transverse spin relaxation rate $1/T_2 \propto \tau_c$ to soar—broadening NMR spectral lines (`Δν = 1/(π T_2)`) straight into baseline noise above **`~30–40 kDa`**!
  - **Biophysical rescue (`²H-TROSY`, `30–100 kDa`):** Replacing aliphatic $\ce{^{1}H}$ with deuterium ($\ce{^{2}H}$) and selecting constructive dipole–CSA interference sharpens peaks enough for mid-sized complexes.
- **Why Cryo-EM Loves Large Complexes (Inverted Scaling!):** Larger mass (`>100 kDa`) yields *higher* electron-scattering contrast against vitreous ice—making **NMR, X-Ray, and Cryo-EM** physically complementary across the entire proteome!

[[0,1]]

![Brownian rotational tumbling sets the solution NMR size wall](lecture_07_folding_the_molecular_machine/images/part1_nmr_tumbling_noe_physics.png){width=100}

> **Three Probes, Three Regimes:** **Solution NMR** rules `<30 kDa` dynamic proteins &amp; `IDPs` (`1D3Z`), **X-Ray Crystallography** delivers `1.0–2.5 Å` drug-design precision for crystallizable enzymes (`6LU7`), and **Cryo-EM** conquers `>100 kDa` membrane &amp; multi-state machines (`TRPV1`, ribosomes)!

:::

---
# Biology-to-Digital Traceability Map (Part 1 → Parts 2–4)

:::matrix { cols="1fr" }
[[0,0]]
| Biological / Physical Mechanism (Part 1) | Physical / Biochemical Constraint | Structural &amp; Algorithmic Solution (Parts 2–3) | Practice 7 / `Bio.PDB` Workflow (Part 4) |
| :--- | :--- | :--- | :--- |
| **Ribosomal `L`-homochirality (`(2S)`)** | Mirror reflections produce non-biological `D`-proteins | Kabsch SVD chirality guard ($\det(R) = +1 \in \text{SO}(3)$); MDS sign check | `Bio.PDB.Superimposer` (`6LU7` vs. `1UK4`) |
| **Peptide resonance ($\omega \approx 180^\circ$) &amp; $r^{-12}$ Pauli walls** | 6 coplanar atoms; $C_\beta$ clashes forbid `>75%` of $(\phi, \psi)$; `Gly`/`Pro` exceptions | Signed `atan2` backbone dihedrals &amp; Ramachandran steric validation | `PPBuilder().build_peptides` &amp; $(\phi, \psi)$ scatter |
| **Secondary H-bond ladders ($\alpha$-helix, $\beta$-sheets, turns)** | Local $i \to i+4$ helices vs. sequence-distant parallel/antiparallel strands | $\text{SE}(3)$-invariant pairwise $C_\alpha$ distance geometry &amp; contact maps | Pairwise Euclidean $C_\alpha$ distance matrices |
| **Hydrophobic collapse, rugged funnels &amp; `IDPs`** | Marginal `5–15 kcal/mol` stability; rigid cores coexist with mobile loops | Debye–Waller $B = 8\pi^2\langle u^2\rangle$ attenuation $\exp(-B/(2d^2))$; multi-model ensembles | Per-residue $C_\alpha$ `atom.get_bfactor()` profiling |
| **Viral `Mpro` (`6LU7`), `TRPV1` (`3J5P`) &amp; `Ubiquitin` (`1D3Z`)** | Active-site covalent `N3` ligand; lipid-bilayer channels; dynamic `72–76` tail | `2.16 Å` X-ray (`6LU7`), `3.4 Å` Cryo-EM (`TRPV1`), solution NMR ensemble (`1D3Z`) | `SMCRA` Chain `A` vs. ligand Chain `C` &amp; `py3Dmol` |
| **Bragg interference, `300 keV` electrons &amp; $\tau_c \propto \text{MW}$** | Phase problem; Cryo-EM `CTF` phase contrast; NMR $T_2$ size wall (`²H-TROSY`) | `MR`/`SAD` phasing, `FSC = 0.143` 3D reconstruction, `NOE` ($r^{-6}$) distance geometry | Modality selection &amp; PDB coordinate QC audit |
:::

---

# Summary: Biological Foundations of Protein 3D Conformation

:::matrix { cols="1fr 1fr 1fr" gap="18px" .cards }
[[0,0]]{ .purple }
#### 1. Covalent &amp; Steric Grammar
- Ribosomal **`L`-homochirality** fixes $C_\alpha$ handedness ($\det(R) = +1$), while amide resonance flattens peptide units ($\omega \approx 180^\circ$, `~6%` *cis*-Proline).
- Lennard–Jones **$1/r^{12}$ Pauli clashes** restrict folding to $(\phi, \psi)$ valleys (`Gly` unlocks $+\phi$ turns; cyclic `Pro` pins $\phi \approx -63^\circ$).

[[0,1]]{ .green }
#### 2. Folding Energy &amp; Dynamics
- Self-satisfying **$\alpha$-helix** ($i \to i+4$) and **$\beta$-sheet** (antiparallel vs. parallel) H-bonds plus **entropic water-cage release** drive funnel-guided folding (Anfinsen's dogma).
- Globular stability is marginal (`−5` to `−15 kcal/mol`), creating functional flexibility, `IDPs` (`p53`), and Debye–Waller $B$-factor attenuation in crystals.

[[0,2]]{ .teal }
#### 3. Machines &amp; Physical Probes
- **`SARS-CoV-2` $M^{\text{pro}}$ (`6LU7`)** deploys a `His41–Cys145` dyad inhibited covalently by `N3`; **`TRPV1`** needs lipid/detergent environments; **`Ubiquitin` (`1D3Z`)** pairs a rigid core with a mobile tail.
- **Bragg X-ray diffraction**, **Cryo-EM electron scattering**, and **NMR `NOE` ($r^{-6}$) / $\tau_c \propto \text{MW}$** cover complementary size and dynamics regimes.
:::

> **Next up — Part 2 (Instrumental Methods):** How do synchrotron **X-Ray crystallography** (solving the phase problem via `MR`/`Se-Met SAD`), single-particle **Cryo-EM** (`DDD` movies, `CTF`, `FSC = 0.143`), and **Solution NMR** (`HSQC`, `NOESY`, `²H-TROSY`) physically convert these scattered waves and nuclear spins into atomic `.pdb` coordinates?

---

# Reference Textbooks &amp; Primary Sources (Part 1)

:::matrix { cols="1fr 1fr" gap="22px" .cards }
[[0,0]]{ .blue }
#### Core Textbooks &amp; Reference Chapters
- **Nelson, D. L., Cox, M. M. &amp; Hoskins, A. A.** *Lehninger Principles of Biochemistry* (8th Ed., W. H. Freeman, 2021) — Ch. 2 (`Fig. 2-7` hydrophobic cages), Ch. 3 (`Fig. 3-3` L/D-chirality), Ch. 4 (`Figs. 4-2, 4-3, 4-5, 4-6, 4-7, 4-8, 4-16, 4-20, 4-25, 4-27, 4-29, 4-31`), Ch. 6 (`Fig. 6-24` chymotrypsin fold), Ch. 11 (`Fig. 11-45` tetrameric ion channel), Ch. 27 (`Fig. 27-29` ribosome peptidyl-transferase).
- **Lodish, H. et al.** *Molecular Cell Biology* (9th Ed., Macmillan, 2021) — Ch. 3 (`Fig. 3-39` ubiquitin isopeptide linkages), Ch. 10–11 (transmembrane helices &amp; ion channels).
- **Atkins, P., de Paula, J. &amp; Keeler, J.** *Atkins' Physical Chemistry* (12th Ed., Oxford, 2023) — Focus 14 (`Fig. 14B.8` Lennard–Jones potential) &amp; Focus 15 (`Fig. 15B.6` Bragg's law diffraction).
- **Voet, D. &amp; Voet, J. G.** *Biochemistry* (4th Ed., Wiley, 2011) &amp; **Berg, J. M. et al.** *Biochemistry* (8th Ed.) — peptide geometry, protease catalysis, and protein folding thermodynamics.
- **Keeler, J.** *Understanding NMR Spectroscopy* (Wiley, 2005) &amp; **Phillips, R. et al.** *Physical Biology of the Cell* (2nd Ed.) — dipolar `NOE`, `TROSY`, and Stokes–Einstein rotational diffusion.

[[0,1]]{ .green }
#### Primary Structural Biology Literature
- **Ramachandran, G. N., Ramakrishnan, C. &amp; Sasisekharan, V.** (1963). Stereochemistry of polypeptide chain configurations. *J. Mol. Biol.*, 7, 95–99.
- **Anfinsen, C. B.** (1973). Principles that govern the folding of protein chains (Nobel Lecture). *Science*, 181, 223–230.
- **Dill, K. A. &amp; MacCallum, J. L.** (2012). The protein-folding problem, 50 years on. *Science*, 338, 1042–1046.
- **Jin, Z. et al.** (2020). Structure of $M^{\text{pro}}$ from SARS-CoV-2 and discovery of its inhibitors (`PDB: 6LU7`, `2.16 Å`). *Nature*, 582, 289–293.
- **Liao, M. et al.** (2013). Structure of the `TRPV1` ion channel determined by electron cryo-microscopy (`PDB: 3J5P`). *Nature*, 504, 107–112.
- **Cornilescu, G. et al.** (1998). Validation of protein structure from anisotropic carbonyl chemical shifts in a dilute liquid crystalline phase (`Ubiquitin` `PDB: 1D3Z`). *J. Am. Chem. Soc.*, 120, 6836–6837.
:::

<!-- Part 1 Extracted Figures Manifest (all read-only from /data/BooksSorting/ at 250 DPI + 4 standalone Python plots):
  tb_lehninger_fig3_3_chirality.png, tb_lehninger_fig4_2_peptide.png,
  tb_lehninger_fig27_29_ribosome.png, tb_lehninger_fig4_7_proline_cis.png,
  tb_atkins_fig14b_8_lj.png, tb_lehninger_fig4_8_ramachandran.png,
  tb_lehninger_fig4_3_alpha_helix.png, tb_lehninger_fig4_5_beta_sheet.png,
  tb_lehninger_fig4_6_beta_turn.png, tb_lehninger_fig4_16_motifs.png,
  tb_lehninger_fig2_7_hydrophobic.png, tb_lehninger_fig4_25_anfinsen.png,
  tb_lehninger_fig4_27_funnel.png, tb_lehninger_fig4_29_amyloid.png,
  tb_lehninger_fig4_20_idp.png, tb_lehninger_fig6_24_protease.png,
  tb_lehninger_fig11_45_ion_channel.png, tb_lodish_fig3_39_ubiquitin.png,
  tb_atkins_fig15b_6_bragg.png, tb_lehninger_fig4_31_nmr.png,
  part1_folding_thermodynamics.png, part1_thermal_bfactor_debye.png,
  part1_mpro_domain_architecture.png, part1_nmr_tumbling_noe_physics.png
-->
