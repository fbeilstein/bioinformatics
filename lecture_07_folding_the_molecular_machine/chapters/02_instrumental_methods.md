:::titlepage
[[top]]
Part 2

[[title]]
Instrumental Methods

[[subcaption]]
X-Ray Crystallography · The Phase Problem · Cryo-EM Resolution Revolution · Solution NMR
:::

---

# Curriculum & Experimental Structural Biology Roadmap

Part 1 explained why polypeptides fold into rigid secondary structures and compact 3D cores. **How do experimental instruments actually measure atomic $(x, y, z)$ coordinates inside the Protein Data Bank (`PDB`)?** Three complementary physical pillars probe atomic space across size, dynamics, and native state:

:::static-diagram { width=96% center }
{
  "nodes": [
    { "id": "prot", "label": "Purified Folded\nMacromolecule\n(10 kDa – 50 MDa)",     "x": 15,   "y": 35, "width": 155, "height": 70 },
    { "id": "xray", "label": "Pillar 1: X-Ray\nCrystals, Bragg\n& Phase Solving",      "x": 200,  "y": 35, "width": 160, "height": 70, "style": "fill: #2563EB; color: #fff;" },
    { "id": "cryo", "label": "Pillar 2: Cryo-EM\nVitreous Ice, CTF\n& 3D Classes",     "x": 390,  "y": 35, "width": 165, "height": 70, "style": "fill: #0891B2; color: #fff;" },
    { "id": "nmr",  "label": "Pillar 3: NMR\nHSQC, NOE (r⁻⁶)\n& Ensembles",            "x": 585,  "y": 35, "width": 160, "height": 70, "style": "fill: #7C3AED; color: #fff;" },
    { "id": "val",  "label": "Model Refinement\nR_free · FSC 0.143\n& Restraints",     "x": 775,  "y": 35, "width": 165, "height": 70, "style": "fill: #D97706; color: #fff;" },
    { "id": "pdb",  "label": "PDB / mmCIF File\nATOM · B-Factor\nModel 0..19",         "x": 970,  "y": 35, "width": 155, "height": 70, "style": "fill: #16A34A; color: #fff;" },
    { "id": "p34",  "label": "Parts 3 & 4:\nRamachandran · SVD\nContact Maps · 6LU7",  "x": 1155, "y": 35, "width": 165, "height": 70, "style": "fill: #DC2626; color: #fff;" }
  ],
  "links": [
    { "from": "prot", "to": "xray" },
    { "from": "xray", "to": "cryo" },
    { "from": "cryo", "to": "nmr"  },
    { "from": "nmr",  "to": "val"  },
    { "from": "val",  "to": "pdb"  },
    { "from": "pdb",  "to": "p34"  }
  ]
}
:::

:::matrix { .cards cols="1fr 1fr 1fr" gap="18px" }
[[0,0]]{ .blue }
### 1. X-Ray Crystallography
Synchrotron Bragg diffraction, the **Fourier Phase Problem**, `MR` vs. `SAD` phasing, `R_free`, and `Wilson B` decay — how **`6LU7`** (`2.16 Å`) was solved.

[[0,1]]{ .teal }
### 2. Single-Particle Cryo-EM
Vitreous ice (`−183°C`), Direct Electron Detectors, phase-contrast **`CTF`** optics, 3D conformational sorting, and Gold-Standard **`FSC = 0.143`**.

[[0,2]]{ .purple }
### 3. Solution NMR Spectroscopy
Native aqueous ensembles (`<40 kDa`), **$\ce{^{1}H-^{15}N}$ HSQC**, **`NOE` ($r^{-6}$)** contacts, **Karplus $^3J(\phi)$**, tumbling $T_2$ broadening, and **$\ce{^{2}H}$-TROSY**!
:::

---
# The Atomic Diffraction Barrier: Photons vs. Electrons

Why can't an optical microscope photograph a protein's covalent bonds? Resolving two atoms separated by distance $d$ requires probing radiation whose wavelength $\lambda$ satisfies **Abbe's diffraction limit** ($d \ge \lambda / (2\,\text{NA})$):

:::matrix { cols="0.96fr 1.04fr" gap="28px" }
[[0,0]]
![Diamond Light Source Synchrotron X-Ray Beamline and Goniometer](lecture_07_folding_the_molecular_machine/images/wiki_synchrotron_beamline.jpg){ width=96% center }

*Synchrotron X-ray beamline hutch at Diamond Light Source showing the robotic sample changer, precision goniometer stage, and detector optics. Credit: Sintakso, CC BY-SA 4.0 (Wikimedia Commons).*

[[0,1]]
### Reaching the `1.54 Å` Covalent Bond Scale
- **Visible light ($\lambda \approx 5{,}000\text{ Å}$):** Over **`3,200×` too coarse** to resolve a `1.54 Å` $\ce{C-C}$ bond or `3.8 Å` $C\alpha\text{–}C\alpha$ backbone spacing!
- **Hard Synchrotron X-Rays ($\lambda \approx 0.98\text{ Å}$, `~12.7 keV`):** Wavelength matches inter-atomic bonds, **but** refractive index $n \approx 1 - 10^{-6} \implies$ **no X-ray lenses exist** and a single molecule scatters `~10⁻¹²` too weakly before radiolysis destroys it $\implies$ requires **3D crystals** amplifying signal coherently across $\sim 10^{12}$ copies!
- **300 keV Electrons ($\lambda_{\text{dB}} = 0.0197\text{ Å}$):** Charged electrons scatter **`~10⁴–10⁵×` more strongly** from Coulomb potentials AND focus cleanly via electromagnetic lenses $\implies$ direct single-particle imaging (**Cryo-EM**) with **zero crystals**!
:::

---
# Pillar 1 (X-Ray): Growing Protein Crystals & `100 K` Cryo-Cooling

:::matrix { cols="0.80fr 1.20fr" gap="28px" }
[[0,0]]
![Polarized Light Micrograph of Tetragonal Lysozyme Protein Crystals](lecture_07_folding_the_molecular_machine/images/wiki_protein_crystals.jpg){ width=84% center }

*Birefringent faceted lysozyme protein crystals grown by vapor diffusion, imaged under cross-polarized light. Credit: Taavi.Ivan, CC BY-SA 3.0 (Wikimedia Commons).*

[[0,1]]
Before a synchrotron ever fires a beam, the crystallographer must coax millions of identical protein molecules into a **periodically repeating 3D crystal lattice** — historically the hardest bottleneck in structural biology.

### Vapor Diffusion, Solvent Channels & Cryo-Protection
1. **Vapor-Diffusion Phase Diagram:** A microliter protein drop equilibrates slowly against a higher-salt/PEG reservoir — concentrating protein into the **nucleation zone** so sparse nuclei form, then dropping into the **metastable zone** to grow large ordered crystals instead of useless amorphous precipitate!
2. **Hydrogel Architecture (`30–70%` water):** Unlike table salt, protein crystals are fragile water-filled lattices held together by a few weak **crystal-packing contacts** (which can subtly pin flexible surface loops!).
3. **Cryo-Cooling (`100 K` $\ce{N2}$ stream):** Harvesting a crystal in a nylon loop with cryoprotectant (glycerol/PEG) and flash-cooling to `100 K` freezes secondary free-radical diffusion — slowing radiation damage **`~70×`** up to the **Garman–Henderson limit (`~30 MGy`)**!
:::

---
# Bragg's Law, Reciprocal Space & Arbitrary Unit Cells

Rotating a frozen crystal in a monochromatic synchrotron beam produces thousands of razor-sharp **Bragg diffraction spots** on a hybrid pixel detector (`EIGER` / `PILATUS`):

:::matrix { cols="0.86fr 1.14fr" gap="28px" }
[[0,0]]
![Experimental X-Ray Bragg Diffraction Pattern of Coronavirus 3CLpro Main Protease](lecture_07_folding_the_molecular_machine/images/wiki_xray_diffraction_3clpro.jpg){ width=90% center }

*Real experimental X-ray diffraction pattern of a coronavirus $3\text{CL}^{\text{pro}}$ ($M^{\text{pro}}$) crystal showing concentric reciprocal-space Bragg reflections and central beamstop shadow. Credit: Jeff Dahl, CC BY-SA 3.0 (Wikimedia Commons).*

[[0,1]]
### Reciprocal Geometry & Direct Bridge to Part 3
- **Bragg's Constructive Interference Law:**
$$
2 d_{hkl} \sin\theta = n \lambda \quad \Longleftrightarrow \quad s = \frac{\sin\theta}{\lambda} = \frac{1}{2 d_{hkl}}
$$
- **Reciprocal Inversion:** Because $\sin\theta \propto 1/d$, spots near the **beamstop center** measure coarse molecular shape (`>10 Å`), while faint spots at the **outer detector edge** encode atomic detail (`1.5–2.2 Å`)!
- **Indexing & Unit-Cell Symmetry:** Spot spacing defines the 3D crystal unit cell $(a, b, c, \alpha, \beta, \gamma)$ and space group — **not** the atomic fold itself!
- **Why Part 3 Needs Kabsch SVD:** Every crystal chooses its own arbitrary unit-cell origin and rotation — leaving identical folds like **`6LU7`** and **`1UK4`** over **`100 Å` apart** in raw PDB files!
:::

---

# Structure Factors & The Crystallographic Phase Problem

Each measured Bragg reflection $\mathbf{h} = (h, k, l)$ corresponds to one complex **structure factor** $F(\mathbf{h}) = \lvert F(\mathbf{h}) \rvert e^{i\alpha(\mathbf{h})}$ — the 3D Fourier transform of the unit cell's electron density $\rho(\mathbf{r})$:

:::matrix { cols="1.15fr 0.85fr" gap="26px" }
[[0,0]]
![The Crystallographic Phase Problem Showing Phase Dominance Over Amplitudes](lecture_07_folding_the_molecular_machine/images/phase_problem_fourier_synthesis.png){ width=98% center }

[[0,1]]
### Why Lost Phases Break Fourier Inversion
- Reconstructing real-space electron density $\rho(x, y, z)$ requires **both** amplitudes $\lvert F(\mathbf{h}) \rvert$ and **phases $\alpha(\mathbf{h})$**:
$$
\rho(\mathbf{r}) = \frac{1}{V} \sum_{\mathbf{h}} \lvert F(\mathbf{h}) \rvert \, e^{i \alpha(\mathbf{h})} \, e^{-2\pi i \, \mathbf{h} \cdot \mathbf{r}}
$$
- **The Phase Problem:** X-ray detectors count photon **intensities** $I(\mathbf{h}) \propto \lvert F(\mathbf{h}) \rvert^2$ — **every phase angle $\alpha(\mathbf{h})$ is completely lost!**
- **Phases carry the structural geometry:** Under Gaussian phase error $\sigma_\phi$ and amplitude noise $\sigma_A$, map correlation obeys $CC = e^{-\sigma_\phi^2/2}/\sqrt{1+\sigma_A^2}$:
  - Exact $\lvert F \rvert$ + `90°` phase error $\implies$ **`CC = 0.29`** (unreadable!).
  - Exact phases + **`60%` amplitude noise** $\implies$ **`CC = 0.86`** (fold still crisp!).
:::

---
# Solving the Phase Problem: Molecular Replacement (`MR`) vs. `SAD`/`MAD`

Without initial phase estimates $\alpha(\mathbf{h})$, Bragg intensities cannot produce an electron-density map. Structural biologists recover phases via two primary routes:

:::static-diagram { width=92 center }
{
  "nodes": [
    { "id": "obs", "label": "Measured Bragg\nAmplitudes |F_obs(h)|\n(Phases Lost!)",           "x": 15,  "y": 65,  "width": 175, "height": 68 },
    { "id": "mr",  "label": "Molecular Replacement\n(MR · ~80% of PDB)\nRotate/Translate Homolog","x": 240, "y": 15,  "width": 215, "height": 68, "style": "fill: #2563EB; color: #fff;" },
    { "id": "sad", "label": "Experimental Phasing\n(Se-Met SAD / MAD)\nBreak Friedel's Law!",   "x": 240, "y": 115, "width": 215, "height": 68, "style": "fill: #7C3AED; color: #fff;" },
    { "id": "ph",  "label": "Initial Phases α(h)\n+ Density Modification\n(Solvent Flattening)","x": 505, "y": 65,  "width": 195, "height": 68, "style": "fill: #0891B2; color: #fff;" },
    { "id": "map", "label": "Fourier Map ρ(x,y,z)\nBuild Atomic Model\n+ Refine R_work/R_free", "x": 750, "y": 65,  "width": 195, "height": 68, "style": "fill: #16A34A; color: #fff;" }
  ],
  "links": [
    { "from": "obs", "to": "mr"  },
    { "from": "obs", "to": "sad" },
    { "from": "mr",  "to": "ph"  },
    { "from": "sad", "to": "ph"  },
    { "from": "ph",  "to": "map" }
  ]
}
:::

:::matrix { cols="1fr 1fr" gap="28px" }
[[0,0]]
### 1. Molecular Replacement (`MR`) — How `6LU7` Was Solved!
- When a known homolog (e.g., SARS-CoV-1 $M^{\text{pro}}$ `1UK4`/`2BX4`, `96%` identical to `6LU7`) or an **AlphaFold2 prediction (Lecture 8!)** exists, a 6D search (`Rotation + Translation`) places the model in the unit cell and borrows its calculated phases $\alpha_{\text{calc}}(\mathbf{h})$.
- **Danger (`Model Bias`):** Because phases dominate maps, bad search models imprint false features — diagnosed via **omit maps** ($F_o - F_c$) and **`R_free`**!

[[0,1]]
### 2. Experimental Phasing (`SAD` / `MAD`) — *De Novo* Folds
- Replace Methionines with **Selenomethionine (`Se-Met`)** (or soak heavy atoms $\ce{Pt}$, $\ce{Hg}$, $\ce{Zn}$).
- Tune synchrotron X-rays to the **Selenium ($\ce{Se}$) K-absorption edge (`0.979 Å`, `12.66 keV`)**: anomalous absorption breaks **Friedel's Law** ($\lvert F(\mathbf{h}) \rvert \ne \lvert F(-\mathbf{h}) \rvert$), letting Patterson/direct methods pinpoint $\ce{Se}$ atoms and phase a brand-new fold from scratch!
:::

---

# From Electron Density to PDB Coordinates & `6LU7` in 3D

Iterative real-space model building (`Coot`) and reciprocal-space refinement (`Phenix` / `REFMAC`) fit polypeptide atoms into $\rho(x, y, z)$ while enforcing covalent geometry and stereochemical Ramachandran restraints:

:::matrix { cols="0.92fr 1.08fr" gap="28px" }
[[0,0]]
![3dmol](lecture_07_folding_the_molecular_machine/structures/mpro_6lu7.pdb){width=100% height=365px style=cartoon color=spectrum pocket="41,145:crimson:0.45" zoomTo=all spin=false bg=#f8fafc border-radius: 10px; border: 1px solid var(--border-color);}

*Interactive 3D: **SARS-CoV-2 $M^{\text{pro}}$ (`6LU7`, 2.16 Å X-ray)** — our hero enzyme for Parts 3 & 4 — with the rigid low-$B$ catalytic dyad **His41–Cys145** in crimson (drag to rotate, scroll to zoom).*

[[0,1]]
### Resolution Ladder, `R_free` & Why Part 3/4 Metrics Exist
- **What resolution actually looks like:**
  - `3.5 Å`: Cα trace & helices visible; side-chain rotamers uncertain.
  - **`2.16 Å` (`6LU7`):** Crisp aromatic rings, peptide carbonyl bumps, ordered $\ce{H2O}$ (`HOH`), and covalent inhibitor **`N3` (Chain C)**!
  - `< 1.2 Å`: Individual atoms separate cleanly; hydrogens appear!
- **Preventing Overfitting (`R_work` vs. `R_free`, Brünger 1992):** Hold out **`5%`** of Bragg reflections untouched during refinement:
$$
R = \frac{\sum_{\mathbf{h}} \bigl\lvert \lvert F_{\text{obs}}(\mathbf{h}) \rvert - \lvert F_{\text{calc}}(\mathbf{h}) \rvert \bigr\rvert}{\sum_{\mathbf{h}} \lvert F_{\text{obs}}(\mathbf{h}) \rvert}
$$
  Well-refined `2.16 Å` crystal (`6LU7`): `R_work = 0.202`, `R_free = 0.235` (`R_free − R_work < 0.05`). A widening gap flags noise overfitting!
:::

---

# Wilson Intensity Decay, Radiation Damage & Serial `XFEL`

Even a visually flawless crystal stops diffracting at a finite resolution $d_{\min}$ because lattice disorder and thermal vibration attenuate outer Bragg reflections exponentially:

:::matrix { cols="1.15fr 0.85fr" gap="26px" }
[[0,0]]
![Wilson Intensity Decay Showing How Overall B-Factor Sets X-Ray Resolution](lecture_07_folding_the_molecular_machine/images/xray_resolution_and_wilson_decay.png){ width=98% center }

[[0,1]]
### Directly Linking X-Ray Data to Part 3's Debye–Waller Law
- **Wilson Plot Decay:** Average Bragg intensity falls with reciprocal resolution $s = 1/(2d)$ as $\exp(-2 B_{\text{Wilson}} s^2) = \exp\!\bigl(-B_{\text{Wilson}} / (2d^2)\bigr)$:
  - Well-ordered crystal (`B = 20 Å²`) hits the `2%` noise floor at **`1.60 Å`**.
  - **`6LU7` (`B ≈ 38 Å²`):** cuts off right around **`2.20 Å`**.
  - Disordered crystal (`B = 75 Å²`) drops into noise by **`3.10 Å`** — and flexible loops with local $B > 80\text{ Å}^2$ vanish entirely (**missing residues** in `.pdb` files!).
- **Serial Femtosecond `XFEL` (`LCLS` / `EuXFEL`):** Ultra-bright `10–40 fs` X-ray laser pulses record diffraction from streaming microcrystals **before Coulomb explosion** ("diffraction before destruction") — capturing **room-temperature enzyme catalysis movies**!
:::

---

# Interactive Lab — Bragg Diffraction, Wilson Decay & Phase Problem

<div style="float: right; width: 65%; margin: 4px 0 12px 26px;">
<iframe src="lecture_07_folding_the_molecular_machine/demo/xray_diffraction_phase_lab.html" title="Interactive Bragg Diffraction, Wilson Decay, and Fourier Phase Problem Lab" style="width: 100%; height: 520px; border: 1px solid var(--border-color); border-radius: 10px; background: var(--secondary-bg); display: block;"></iframe>
</div>

### Guided Exploration
- **Tab 1 (Bragg's Law & Wilson Decay):**
  - Start on **`6LU7` Mpro (`λ = 0.979 Å`, `d = 2.16 Å`, `B = 38 Å²`)**: verify scattering angle **`2θ = 26.2°`** and **`d_min = 2.20 Å`**, then switch to **Home Cu-Kα (`1.542 Å`)** to see `2θ` jump to **`41.8°`**!
  - Click **Atomic Lysozyme (`B = 15 Å²`)** vs. **Mobile Crystal (`B = 75 Å²`)** to watch outer detector Bragg rings fade as `d_min` degrades from **`1.38 Å`** to **`3.10 Å`**!
- **Tab 2 (Fourier Phase Problem & `R_free`):**
  - Click **Exact Phases + 60% `|F|` Noise**: theoretical `CC = 0.86` and all 3 atomic peaks remain sharp!
  - Click **Lost Phases (`90°` Scramble)**: even with **exact** `|F(h)|`, `CC` crashes to **`0.29`** and atomic peaks collapse into noise. Drag **Model Overfit Bias** to watch `R_work` drop while `R_free` diverges!

<button class="demo-btn" onclick="window.open('lecture_07_folding_the_molecular_machine/demo/xray_diffraction_phase_lab.html', '_blank')">Open Fullscreen ↗</button>

<div style="clear: both;"></div>

---
# Pillar 2 (Cryo-EM): Vitreous Ice & Breaking the Crystal Barrier

:::matrix { cols="0.72fr 1.28fr" gap="28px" }
[[0,0]]
![Twin FEI Titan Krios G2 300 kV Cryo-EM Microscopes at University of Leeds](lecture_07_folding_the_molecular_machine/images/wiki_cryoem_titan_krios.jpg){ width=78% center }

*Twin FEI Titan Krios G2 `300 kV` Cryo-EM microscopes at the University of Leeds Astbury Centre. Credit: Hiramano92, CC BY-SA 4.0 (Wikimedia Commons).*

[[0,1]]
Integral membrane channels, flexible multi-domain signaling complexes, and megadalton ribonucleoprotein machines routinely **refuse to crystallize**. **Single-Particle Cryo-EM** images individual frozen molecules directly from microliters of purified solution.

### Dubochet's Vitrification & Low-Dose `300 kV` Imaging
1. **Plunge-Freezing into Vitreous Ice (Nobel Prize 2017):** Apply `~3 μL` of protein onto a holey carbon/gold EM grid, blot to an ultrathin **`30–100 nm`** aqueous film, and plunge into **liquid ethane (`−183°C`, `>10⁴ K/s`)** — freezing water into **amorphous glass (vitreous ice)** without crystalline ice spikes that shred proteins and diffract electrons!
2. **Relativistic `300 kV` Electrons ($\lambda = 0.0197\text{ Å}$):** Electromagnetic lenses directly focus elastically scattered electrons onto a camera inside ultra-high vacuum — **preserving both amplitude AND phase** (no crystallographic phase problem!).
3. **Extreme Radiation Fragility:** Total electron dose must stay below **$40\text{–}60\ \ce{e-}/\text{Å}^2$**, yielding noisy raw micrographs (`SNR < 0.1` per particle!) that require averaging **`10⁴–10⁶`** individual particle images!
:::

---

# The 2013 "Resolution Revolution": Direct Electron Detectors (`DDD`)

For decades Cryo-EM produced `10–20 Å` "blobology" while X-ray dominated atomic biology. Starting in **2013**, two hardware + software breakthroughs pushed Cryo-EM to **`1.2–2.5 Å`** atomic resolution:

:::matrix { cols=50/50 gap="26px" }
[[0,0]]
![Detective Quantum Efficiency Comparison Between Direct Electron Detectors and Legacy CCD Cameras](lecture_07_folding_the_molecular_machine/images/cryoem_dqe_and_dose_weighting.png){ width=98% center }

[[0,1]]
### Two Pillars of the Resolution Revolution
- **1. Electron-Counting Direct Detectors (`K3`, `Falcon 4i`):**
  - Legacy **CCD cameras** converted electrons into light inside a phosphor scintillator — optical photon bloom destroyed high-frequency `DQE` (`<0.08` at `0.5×` Nyquist!).
  - Radiation-hardened **CMOS direct detectors** count individual `300 kV` electron impacts directly, boosting `DQE` **`>5×`** at high resolution!
- **2. Movie-Mode Motion Correction & Dose Weighting:**
  - Instead of one blurred exposure, cameras record **`40–60` rapid movie frames** per second while the electron beam heats and flexes the vitreous ice.
  - **`MotionCor2` / `cryoSPARC`** aligns sub-pixel particle trajectories per frame and applies **frequency-dependent dose weighting** — extracting atomic detail from pristine early frames ($< 15\ \ce{e-}/\text{Å}^2$) while using later frames only for low-frequency alignment!
:::

---

# Phase-Contrast Optics & The Contrast Transfer Function (`CTF`)

Unstained biological proteins consist of light atoms ($\ce{C, N, O, H}$) whose density barely differs from vitreous water — making them **weak phase objects** that are nearly invisible at exact focus ($\Delta z = 0$):

:::matrix { cols="1.15fr 0.85fr" gap="26px" }
[[0,0]]
![300 kV Cryo-EM Phase-Contrast Transfer Function Oscillations and Zero Crossings](lecture_07_folding_the_molecular_machine/images/cryoem_ctf_oscillations.png){ width=98% center }

[[0,1]]
### Deliberate Underfocus, Thon Rings & Phase-Flipping
- To generate phase contrast, microscopists **deliberately underfocus** the objective lens by $\Delta z \approx 0.5\text{–}2.5\ \mu\text{m}$, modulating spatial frequency $s = 1/d$ by the oscillatory **Contrast Transfer Function (`CTF`)**:
$$
\text{CTF}(s) = \Bigl(-\sqrt{1 - w^2}\sin\chi(s) - w\cos\chi(s)\Bigr)\exp\!\left(-\frac{B_{\text{env}} s^2}{4}\right)
$$
  with aberration phase $\chi(s) = \pi\lambda\Delta z\, s^2 - \tfrac{1}{2}\pi C_s \lambda^3 s^4$.
- **The Defocus Trade-Off:** High defocus (`2.4 μm`) makes low-res particles easy to pick, but causes rapid sign inversions and **zero crossings** where signal vanishes (`CTF = 0`).
- **Computational Rescue:** Fit each micrograph's 2D **Thon rings** (`CTFFIND4`), **phase-flip** negative lobes, and collect across a **spread of defoci (`0.5–2.2 μm`)** so particles at one defocus fill the zero gaps of another!
:::

---

# From 2D Movies to 3D Maps: Projection-Slice & 3D Classification

How does software (`RELION`, `cryoSPARC`) reconstruct a 3D atomic Coulomb-potential map from hundreds of thousands of noisy 2D projections at unknown random angles?

:::static-diagram { width=96% center }
{
  "nodes": [
    { "id": "mov", "label": "Dose-Fractionated\nMovies (40–60 fr)\nMotionCor2 + CTF",  "x": 15,  "y": 35, "width": 165, "height": 68 },
    { "id": "pk",  "label": "Particle Picking\n10⁵–10⁶ Single\nMolecules in Ice",     "x": 210, "y": 35, "width": 160, "height": 68, "style": "fill: #2563EB; color: #fff;" },
    { "id": "c2d", "label": "2D Class Averages\nBoost SNR & Discard\nIce / Junk",      "x": 400, "y": 35, "width": 165, "height": 68, "style": "fill: #0891B2; color: #fff;" },
    { "id": "c3d", "label": "3D Classification\nSort Open / Closed\nDiscrete States!", "x": 595, "y": 35, "width": 165, "height": 68, "style": "fill: #7C3AED; color: #fff;" },
    { "id": "ref", "label": "3D Auto-Refine\nProjection-Slice\n(2 Half-Maps!)",        "x": 790, "y": 35, "width": 165, "height": 68, "style": "fill: #D97706; color: #fff;" },
    { "id": "map", "label": "FSC = 0.143 &\nB-Sharpening\n→ Atomic Model",             "x": 985, "y": 35, "width": 160, "height": 68, "style": "fill: #16A34A; color: #fff;" }
  ],
  "links": [
    { "from": "mov", "to": "pk"  },
    { "from": "pk",  "to": "c2d" },
    { "from": "c2d", "to": "c3d" },
    { "from": "c3d", "to": "ref" },
    { "from": "ref", "to": "map" }
  ]
}
:::

:::matrix { cols="1fr 1fr" gap="28px" }
[[0,0]]
### The Central Projection-Slice Theorem
- The 2D Fourier transform of a 2D projection image taken along Euler angles $(\phi, \theta, \psi)$ equals a **central 2D slice** passing through the origin of the molecule's **3D Fourier volume** — **with phases already measured!**
- Estimating Euler angles across `10⁵` randomly oriented particles fills 3D Fourier space completely; inverse 3D FFT yields the real-space map directly!

[[0,1]]
### Solving Heterogeneity *In Silico* (Why Cryo-EM Beats Crystal Averaging)
- Maximum-likelihood **3D Classification** & **3D Variability Analysis (`3DVA`)** partition mixed populations computationally — resolving **open, closed, and ligand-bound conformers** from a *single* frozen grid!
- Contrast with X-ray (Part 3): Crystals force all $\sim 10^{12}$ molecules into one averaged lattice, erasing flexible loops into missing density!
:::

---

# Breaking the Membrane Barrier in 3D: Cryo-EM Showcase (`TRPV1`)

In December 2013, **Liao, Cao, Julius & Cheng (*Nature*)** solved the `3.4 Å` structure of the **TRPV1 capsaicin (chili-pepper heat) ion channel (`3J5P`)** by direct-detector Cryo-EM — shattering the crystallization wall for integral membrane proteins:

:::matrix { cols="0.92fr 1.08fr" gap="28px" }
[[0,0]]
![3dmol](lecture_07_folding_the_molecular_machine/structures/trpv1_3j5p.pdb){width=100% height=365px style=cartoon color=spectrum pocket="643,644,645:crimson:0.45" zoomTo=all spin=false bg=#f8fafc border-radius: 10px; border: 1px solid var(--border-color);}

*Interactive 3D: **TRPV1 homotetrameric ion channel (`3J5P`, 3.4 Å Cryo-EM)** with the central **`GMG` selectivity-filter pore (`643–645`)** across all 4 subunits in crimson (drag to rotate, scroll to zoom).*

[[0,1]]
### Why Cryo-EM Transformed Membrane & Megadalton Biology
- **Native detergent micelles & lipid nanodiscs:** Transmembrane helices remain embedded in amphipathic lipid belts rather than being stripped into artificial crystal lattices.
- **Symmetry amplification (`C4` here, `O-24` in Apoferritin):** Four identical subunits multiply effective asymmetric-unit particle counts by **`4×`** (up to **`24×`** in `1.22 Å` atomic-resolution Apoferritin!).
- **Local Resolution Maps:** Instead of a single global number, Cryo-EM maps display continuous **local resolution** — e.g., `2.6 Å` across TRPV1's rigid transmembrane pore vs. `~4.5 Å` in its flexible cytosolic ankyrin repeats!
:::

---
# Gold-Standard `FSC = 0.143` & Rosenthal–Henderson Scaling

How does Cryo-EM measure true resolution without hallucinating atomic features from aligned background noise (the famous **"Einstein from noise"** overfitting pitfall)?

:::matrix { cols=50/50 gap="26px" }
[[0,0]]
![Gold-Standard Half-Map FSC Curves and Rosenthal-Henderson Particle Scaling](lecture_07_folding_the_molecular_machine/images/cryoem_fsc_and_particle_scaling.png){ width=98% center }

[[0,1]]
### Independent Half-Maps & The Exponential `ln N` Wall
- **Gold-Standard Fourier Shell Correlation (`FSC`):** Split particles strictly into **two independent random halves** *before* 3D refinement, then correlate their 3D Fourier shells:
$$
\text{FSC}(s) = \frac{\sum_{|\mathbf{k}| \in s} F_1(\mathbf{k}) F_2^*(\mathbf{k})}{\sqrt{\sum |F_1(\mathbf{k})|^2 \sum |F_2(\mathbf{k})|^2}}
$$
  The **`FSC = 0.143`** cutoff (Rosenthal & Henderson 2003) marks where the combined full map retains correlation $C_{\text{ref}} = \sqrt{2\,\text{FSC}/(1+\text{FSC})} = \mathbf{0.50}$ with truth!
- **Rosenthal–Henderson Scaling:** $\ln N_{\text{particles}} \propto B_{\text{overall}} / (2 d^2)$ — jumping from `3.10 Å` to `2.32 Å` on an asymmetric `C1` complex takes **`60×` more particles** (`5k → 300k`)!
- **Key Failure Modes:** **Preferred orientation** at the air–water interface (missing Fourier wedge $\implies$ anisotropic stretching!) and **low-MW contrast limit (`<50–60 kDa`)**!
:::

---

# Interactive Lab — Cryo-EM CTF Optics & Gold-Standard `FSC` Lab

<div style="float: right; width: 65%; margin: 4px 0 12px 26px;">
<iframe src="lecture_07_folding_the_molecular_machine/demo/cryoem_ctf_fsc_lab.html" title="Interactive Cryo-EM Phase-Contrast CTF, Thon Rings, and Gold-Standard FSC Lab" style="width: 100%; height: 520px; border: 1px solid var(--border-color); border-radius: 10px; background: var(--secondary-bg); display: block;"></iframe>
</div>

### Guided Exploration
- **Tab 1 (Phase-Contrast CTF & 2D Thon Rings):**
  - Switch **Near Focus (`0.80 μm`, 1st zero `~12.6 Å`)** $\to$ **High Defocus (`2.40 μm`)** and watch the 2D FFT **Thon rings** tighten rapidly while packing **`3×` more zero crossings** below `3 Å`!
  - Switch **`300 kV` ($\lambda = 0.0197\text{ Å}$)** $\to$ **`200 kV` ($\lambda = 0.0251\text{ Å}$)** and drag **Envelope $B_{\text{env}}$** to see high-resolution signal damp out.
- **Tab 2 (Gold-Standard `FSC = 0.143` & Particles):**
  - Compare **Small Dataset (`5k` C1 $\to$ `3.10 Å`)** vs. **`50k` C1 (`2.58 Å`)**: notice how `10×` more particles gains only `0.52 Å`!
  - Click **Apoferritin `O-24` (`50k`, `B = 55 Å²`)** to see symmetry (`1.2M` asymmetric units) + low $B_{\text{overall}}$ smash past **`1.61 Å`**!

<button class="demo-btn" onclick="window.open('lecture_07_folding_the_molecular_machine/demo/cryoem_ctf_fsc_lab.html', '_blank')">Open Fullscreen ↗</button>

<div style="clear: both;"></div>

---
# Pillar 3 (Solution NMR): Spins, $\ce{^{15}N}/\ce{^{13}C}$ Labeling & `HSQC` Fingerprints

:::matrix { cols=35/65 gap="28px" }
[[0,0]]
![Bruker UltraShield Plus 700 MHz Superconducting NMR Spectrometer Magnet](lecture_07_folding_the_molecular_machine/images/wiki_nmr_spectrometer.jpg){ width=60 center }

*High-field Bruker UltraShield Plus `700 MHz` (`16.4 T`) superconducting NMR spectrometer magnet with liquid-helium cryostat and bottom-mounted probe. Credit: Chrumps, CC BY-SA 4.0 (Wikimedia Commons).*

[[0,1]]
Both X-ray crystallography and Cryo-EM freeze proteins into static solid states (`100 K` / `90 K`). **Solution Nuclear Magnetic Resonance (`NMR`)** measures atomic structure and **real-time physiological dynamics** while proteins tumble freely in aqueous buffer at `25–37°C`!

### Zeeman Precession, Chemical Shifts & $\ce{^{1}H-^{15}N}$ HSQC
1. **Magnetic Spins Inside `14–28 Tesla` Magnets:** Spin-$\frac{1}{2}$ nuclei ($\ce{^{1}H}$, $\ce{^{15}N}$, $\ce{^{13}C}$) precess at the **Larmor frequency** $\omega_0 = -\gamma B_0 (1 - \sigma)$, where local electron clouds shield each nucleus by $\sigma$ — giving every atom in a folded protein a distinct **chemical shift $\delta$ (ppm)**!
2. **Isotopic Enrichment ($\ce{^{15}N}/\ce{^{13}C}$):** Because natural $\ce{^{15}N}$ (`0.37%`) and $\ce{^{13}C}$ (`1.1%`) are scarce, proteins are expressed in *E. coli* grown on $\ce{^{15}NH4Cl}$ and $\ce{^{13}C6}$-glucose (`~0.2–1 mM` in `500 μL`).
3. **The 2D $\ce{^{1}H-^{15}N}$ `HSQC` Protein Fingerprint:** Produces **exactly one cross-peak per non-proline backbone amide ($\ce{N-H}$)**!
   - **Folded protein:** Wide peak dispersion (`6.5–10.5 ppm`).
   - **Intrinsically Disordered Protein (`IDP`):** Peaks collapse into a narrow `7.8–8.5 ppm` band — AND titrating a drug instantly maps the **exact binding pocket** via **Chemical Shift Perturbations (`CSPs`)**!
:::

---

# Measuring 3D Geometry in Solution: `NOE` ($r^{-6}$) & Karplus $^3J(\phi)$

Unlike X-ray or Cryo-EM, NMR does **not** record diffraction images or micrographs — it measures **local through-space distances** and **through-bond dihedral angles** across the folded polypeptide:

:::matrix { cols="1.15fr 0.85fr" gap="26px" }
[[0,0]]
![Solution NMR Dipolar NOE Intensity 1-over-r-to-the-6 Distance Ruler](lecture_07_folding_the_molecular_machine/images/nmr_noe_distance_ruler.png){ width=98% center }

[[0,1]]
### Three Complementary Atomic Restraints in Solution
1. **Nuclear Overhauser Effect (`NOESY`, $I_{\text{NOE}} \propto r_{ij}^{-6}$):**
   - Through-space dipolar cross-relaxation transfers magnetization between protons separated by **`< 5.0 Å`** regardless of sequence separation!
   - Doubling distance from `2.5 Å → 5.0 Å` cuts signal by **`2⁶ = 64×` (`1.6%`)** — directly producing a **sparse short-range contact map** (`Strong <2.7`, `Medium 2.7–3.5`, `Weak 3.5–5.0 Å`)!
2. **Scalar Coupling (`Karplus Equation`, $^3J_{H^N H^\alpha}$):**
   $$^3J(\phi) = 6.51\cos^2(\phi - 60^\circ) - 1.76\cos(\phi - 60^\circ) + 1.60$$
   Distinguishes **$\alpha$-helices (`~4 Hz`)** from **$\beta$-sheets (`~9–10 Hz`)** directly from 3-bond spin-spin splitting!
3. **Residual Dipolar Couplings (`RDCs`):** Weakly aligning proteins in liquid-crystal bicelles measures bond-vector angles relative to the magnetic field — locking **long-range multi-domain orientations**!
:::

---
# The NMR Size Wall: Tumbling $\tau_c$, $T_2$ Broadening & $\ce{^{2}H}$-TROSY Rescue

If Solution NMR resolves native aqueous structures AND dynamics without crystals, why doesn't it solve `400 kDa` ion channels or ribosomes? The bottleneck is **Brownian rotational tumbling**:

:::matrix { cols=45/55 gap="26px" }
[[0,0]]
![Solution NMR Linewidth Broadening vs Molecular Weight and Deuterated TROSY Rescue](lecture_07_folding_the_molecular_machine/images/nmr_tumbling_t2_size_limit.png){ width=98% center }

[[0,1]]
### Transverse Relaxation ($T_2$) Physics & Modern Breakthroughs
- **Stokes–Einstein Tumbling:** Rotational correlation time grows linearly with protein mass ($\tau_c \approx 0.6\text{ ns/kDa}$ at `25°C`). Slow tumbling strengthens spin-spin dephasing ($R_2 = 1/T_2 \propto \tau_c$), broadening peak linewidth $\Delta\nu_{1/2} = R_2 / \pi$ and slashing peak height!
  - **Ubiquitin (`8.6 kDa`):** `5.5 Hz` — razor sharp!
  - **`Mpro` monomer (`34 kDa`):** `18.2 Hz` — approaching the `~40 kDa` conventional HSQC ceiling!
- **Two Breakthrough Rescues:**
  - **Perdeuteration ($\ce{^{2}H}$) + `TROSY` (Wüthrich, Nobel Prize 2002):** Replacing non-exchangeable $\ce{^{1}H}$ with $\ce{^{2}H}$ and selecting the slow-relaxing DD–CSA interference component sharpens **82 kDa Malate Synthase** (`42.0 → 12.2 Hz`) and pushes methyl-TROSY past `300 kDa`!
  - **Solid-State Magic-Angle Spinning (`MAS` NMR):** Spinning insoluble amyloid fibrils / membrane bilayers at `54.74°` cancels dipolar broadening with **zero size limit**!
:::

---

# From Restraints to Ensembles: Distance Geometry & Ubiquitin (`1D3Z`)

Converting thousands of `NOE` upper distance bounds ($D_{ij} \le 5\text{ Å}$), Karplus $\phi$ angles, and `RDC` vectors into 3D coordinates directly mirrors **Part 3's Distance Geometry & Classical MDS**:

:::matrix { cols="0.92fr 1.08fr" gap="28px" }
[[0,0]]
![3dmol](lecture_07_folding_the_molecular_machine/structures/ubiquitin_1d3z.pdb){width=100% height=365px style=cartoon color=spectrum pocket="8,44,70:crimson:0.45;72,73,74,75,76:royalblue:0.35" zoomTo=all spin=false bg=#f8fafc border-radius: 10px; border: 1px solid var(--border-color);}

*Interactive 3D: **Human Ubiquitin (`1D3Z`, Solution NMR, Model 1 of 10)** showing the rigid **`Leu8–Ile44–Val70`** recognition patch (crimson) and dynamically flexible **`RLRGG` C-terminal tail (`72–76`)** (blue; drag to rotate).*

[[0,1]]
### Why Part 4's `Bio.PDB` SMCRA Hierarchy Has Multiple `Model`s!
1. **Distance Geometry + Simulated Annealing (`CYANA` / `XPLOR-NIH`):**
   - Solves 3D coordinates satisfying all `NOE` bounds $D_{ij}$, covalent bond lengths, and **Karplus/chiral restraints** (which break Part 3's **Classical MDS mirror ambiguity $\pm X$**!).
   - Repeating from random starting chains yields a **`10–20` conformer PDB ensemble (`Model 0..N−1`)**: tight convergence (`< 0.5 Å` RMSD) in the rigid core vs. wide spread across flexible tails like Ubiquitin `72–76`!
2. **Invisible Excited States (`CPMG` Relaxation Dispersion):**
   - Uniquely among all structural techniques, NMR measures **`ps–ns` loop fluctuations** AND detects transiently populated **`1%` catalytic excited states** interconverting on **`μs–ms`** timescales!
:::

---
# Solution NMR `NOE`, Karplus $\phi$ & $\ce{^{2}H}$-TROSY Lab

<div style="float: right; width: 65%; margin: 4px 0 12px 26px;">
<iframe src="lecture_07_folding_the_molecular_machine/demo/nmr_noe_karplus_t2_lab.html" title="Interactive Solution NMR NOE Distance Ruler, Karplus Dihedral, and TROSY Tumbling Lab" style="width: 100%; height: 520px; border: 1px solid var(--border-color); border-radius: 10px; background: var(--secondary-bg); display: block;"></iframe>
</div>

### Guided Exploration
- **Tab 1 (`NOE` $r^{-6}$ Distance Ruler & Karplus $^3J(\phi)$):**
  - Click **$\alpha$-Helix (`r = 2.8 Å`, `φ = −60°`)** ($^3J = 4.11\text{ Hz}$) vs. **$\beta$-Sheet (`r = 2.2 Å`, `φ = −120°`)** ($^3J = 9.87\text{ Hz}$) — notice how the orange dashed line crosses multiple $\phi$ values (ambiguity resolved by Ramachandran sterics + NOEs!).
  - Click **No NOE (`r = 5.8 Å`)** to see why $r^{-6}$ attenuation collapses signal to **`<1%`** beyond `5 Å`.
- **Tab 2 (Tumbling $\tau_c$, $T_2$ Wall & $\ce{^{2}H}$-TROSY):**
  - Step from **Ubiquitin (`8.6 kDa`, `5.5 Hz`)** $\to$ **`Mpro` (`34 kDa`, `18.2 Hz`)** $\to$ **Malate Synthase (`82 kDa`, `42.0 Hz` flat peak!)**, then click **$\ce{^{2}H}$-TROSY** to watch the amide resonance snap back **`3.4×` sharper (`12.2 Hz`)**!
  - Warm **Buffer Temp** from `298 K → 315 K` to see faster tumbling narrow lines further!

<button class="demo-btn" onclick="window.open('lecture_07_folding_the_molecular_machine/demo/nmr_noe_karplus_t2_lab.html', '_blank')">Open Fullscreen ↗</button>

<div style="clear: both;"></div>

---

# The Structural Biology Frontier: Size vs. Resolution Complementarity

No single physical instrument solves every macromolecule. **X-ray crystallography, Cryo-EM, Solution NMR, and in situ Cryo-ET** tile complementary territories across **molecular weight** and **spatial resolution**:

:::matrix { cols="1.15fr 0.85fr" gap="26px" }
[[0,0]]
![Experimental Structural Biology Size vs Resolution Complementarity Landscape](lecture_07_folding_the_molecular_machine/images/structural_methods_mw_vs_resolution.png){ width=98% center }

[[0,1]]
### Integrative Structural Biology & Training AI (Lecture 8)
- **Small, dynamic & intrinsically disordered (`< 45 kDa`):** **Solution NMR** owns native aqueous ensembles, weak fragment binding (`CSPs`), and `μs–ms` catalytic exchange.
- **Crystallizable enzymes & drug design (`10–300 kDa`):** **X-Ray Crystallography** delivers rapid `<2.0 Å` high-throughput ligand soaking (hundreds of `Mpro` drug fragments screened per day!).
- **Membrane channels & megadalton machines (`60 kDa – 10 MDa`):** **Single-Particle Cryo-EM** solves native multi-state complexes without crystals — and **Cryo-ET** maps them directly inside intact cells!
- **Foundation of Lecture 8 (`AlphaFold2` / `ESMFold`):** Deep-learning structure predictors learned protein folding geometry directly from the **`~225,000` experimental PDB deposits** produced by these three pillars!
:::

---
# Experimental Structural Biology Modalities Comparison Matrix

Choosing the optimal experimental modality balances **molecular weight**, **crystallizability**, **conformational dynamics**, **resolution**, and **physiological state**:

:::matrix { cols="1fr"}
[[0,0]]{ .dense }
| Experimental Modality | Sweet-Spot MW | Typical Res. | Sample State | Phase Problem? | Dynamics / Ensembles | Primary Strength / Key Artifact |
| :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| **X-Ray Crystallography** | `5–300 kDa` | **`0.8–2.8 Å`** | `100 K` 3D crystal | **Yes** (`MR`/`SAD`) | Single average (`B`-factor) | Unmatched ligand throughput; crystal contacts & missing loops |
| **Serial `XFEL`** | `10–500 kDa` | `1.2–2.5 Å` | `298 K` microcrystals | **Yes** | Time-resolved `fs–ms` | Room-temp damage-free movies; huge sample & beamtime cost |
| **Single-Particle Cryo-EM** | **`60 kDa–10 MDa`** | **`1.2–3.5 Å`** | `90 K` vitreous ice | **No** (lens phase!) | **3D discrete classes** | Membrane & giant complexes; preferred orientation, `<50 kDa` SNR |
| **In Situ Cryo-ET** | `500 kDa–50 MDa` | `3.5–15 Å` | Intact frozen cell | **No** | Native cellular states | True cellular sociology; missing wedge & thick-sample scattering |
| **Solution NMR ($\ce{^{2}H}$-TROSY)** | **`< 45 kDa`** (`~100 kDa`) | `~1.5–2.5 Å` eq. | **`298 K` aqueous** | **N/A** (`NOE`/`J`) | **Native `ps–ms` + ensembles** | Real dynamics, IDPs, weak drugs; $T_2$ tumbling size wall |
| **Solid-State `MAS` NMR** | Unlimited | `~1.5–3.0 Å` eq. | Fibrils / bilayers | **N/A** | Local solid dynamics | Amyloid fibrils & native membranes; requires isotopic labeling |
:::

> **Looking ahead to Lecture 8:** While experimental methods determine atomic structures one protein at a time over weeks to years, **Lecture 8** introduces **Deep Mutational Scanning (`DMS`)** and **Protein Language Models (`ESM-2` / `ESMFold`)** that infer 3D contact maps and atomic folds straight from evolutionary sequence memory!

---
# Artifact-to-Algorithm Traceability Map (Part 2 $\to$ Parts 3 & 4)

Every coordinate algorithm and `Bio.PDB` workflow you implement in Lecture 7 Parts 3 and 4 directly models, validates, or compensates for a physical property of X-ray, Cryo-EM, or NMR instrumentation:

:::matrix {cols="1fr"}
[[0,0]]
| Part 2 Instrumental Mechanism | Observable Signature in `.pdb` / `.mmcif` | Exact Part 3 Algorithm & Part 4 `Bio.PDB` Response |
| :--- | :--- | :--- |
| **Arbitrary X-ray crystal unit-cell origin** | Identical folds (`6LU7`, `1UK4`) sit `>100 Å` apart | **Kabsch $\text{SE}(3)$ SVD (`det R = +1`)** & `Bio.PDB.Superimposer` |
| **Weak electron density / model bias** | Misfitted backbone rotamers during refinement | **Signed `atan2` dihedrals ($\phi, \psi, \omega$)** & **`PPBuilder` Ramachandran audit** |
| **Crystal thermal motion & Wilson decay** | High-$B$ loops (`>80 Å²`) drop below $1\sigma$ noise | **Debye–Waller $B = 8\pi^2\langle u^2\rangle$ profile** & residue-ID pairing (missing loops!) |
| **Solution NMR `NOE` ($r^{-6}$) distance bounds** | Sparse local contact restraints ($r_{ij} \le 5\text{ Å}$) | **$\text{SE}(3)$-invariant `cdist` contact maps** & **Classical MDS** (chirality via Karplus!) |
| **Single crystal average vs. NMR aqueous ensemble** | X-ray has `Model 0`; NMR (`1D3Z`) has `Model 0..9` | **`Bio.PDB` SMCRA hierarchy** (`Structure → Model → Chain → Residue → Atom`) |
| **Cryo-EM 3D classes vs. `6LU7` ligand density** | Non-polymer inhibitors & ordered waters | **`ATOM` vs. `HETATM` / Chain `C` (`N3`)** & **`py3Dmol` WebGL inspection** |
:::

---
# Summary & Bridge to Part 3 (Underlying Algorithms)

:::matrix { .summary cols="1fr 1fr 1fr" gap="20px" }
[[0,0]]{ .blue }
### X-Ray Crystallography
#### Bragg & Phases
- `~1 Å` X-rays amplify coherently across crystals
- Bragg's Law: $2d\sin\theta = n\lambda$
- **Phase Problem:** lost $\alpha(\mathbf{h})$ solved via **`MR`** (`6LU7`) or **Se-Met `SAD`**
- **`R_free`** prevents overfitting; **Wilson $B$** sets $d_{\min}$ & erases mobile loops

[[0,1]]{ .teal }
### Cryo-EM Revolution
#### Ice, CTF & FSC
- Vitreous ice (`−183°C`) skips crystals
- **Direct Electron Detectors (`DDD`)** + movie motion correction (`2013`)
- Phase-contrast **`CTF(s)`** requires multi-defocus phase-flipping
- **Projection-Slice** + **3D classification** + Gold-Standard **`FSC = 0.143`**

[[0,2]]{ .purple }
### Solution NMR
#### Restraints & Dynamics
- Native `298 K` aqueous buffer ($\ce{^{15}N}/\ce{^{13}C}$ `HSQC`)
- **`NOE` ($r^{-6}$)** contact ruler (`<5 Å`) + **Karplus $^3J(\phi)$** + `RDCs`
- Slow tumbling ($\tau_c$) drives $T_2$ size wall — rescued by **$\ce{^{2}H}$-TROSY**
- Outputs **`Model 0..19` ensembles** & measures `ps–ms` dynamics!
:::

> **Bridge to Part 3 (Underlying Algorithms):** Now that we understand the physical optics, phase retrieval, relaxation physics, and error bounds that turn X-ray diffraction patterns, Cryo-EM movies, and NMR spectra into PDB coordinate files — including why `6LU7` sits in an arbitrary crystal frame with high-$B$ surface loops and why `1D3Z` stores a 10-model distance-geometry ensemble — **Part 3** derives the exact 3D mathematical engine (**signed `atan2` dihedrals**, **Kabsch $\text{SE}(3)$ SVD**, **TM-score**, **$\text{SE}(3)$-invariant contact maps & Classical MDS**, and **Debye–Waller diffraction physics**)!
