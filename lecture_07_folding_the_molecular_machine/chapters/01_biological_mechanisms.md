:::titlepage
[[top]]
Part 1

[[title]]
Biological Mechanisms

[[subcaption]]
Ribosomal Translation &amp; Peptide Resonance · Ramachandran Sterics · Secondary Motifs · Hydrophobic Folding Landscapes · Model Machines (`6LU7`, `TRPV1`, `Ubiquitin`) · Diffraction &amp; Spin Biophysics
:::

---
# Curriculum &amp; Biological-to-Digital Roadmap

Every structural instrument in Part 2 (`X-Ray Crystallography`, `Se-Met SAD`, `Cryo-EM`, `Solution NMR`, `TROSY`) and every 3D coordinate algorithm in Parts 3–4 (`atan2` dihedrals, `Ramachandran`, `Kabsch SE(3) SVD`, `TM-Score`, `cdist` contact maps, `Classical MDS`, `Debye–Waller B-factors`) rests on **covalent bond chemistry, folding thermodynamics, and macromolecular physics**:

:::matrix { .cards cols="1fr 1fr" gap="22px" margin-top: 8px; }
[[0,0]]{ .purple }
### 1. Ribosomal Translation, L-Chirality &amp; Peptide Resonance
- **Co-translational synthesis**: the ribosome (`23S`/`28S` rRNA peptidyl-transferase ribozyme) polymerizes an $N \to C$ polypeptide (`~5–20 aa/s`), extruding nascent chains through a `~100 Å` exit tunnel where local secondary folding begins.
- **L-amino acid homochirality (`(2S)`, except achiral `Gly` &amp; `(2R)-Cys`)**: fixes $C\beta$ on one asymmetric tetrahedral face of $C\alpha$ — **the biological law forcing Kabsch SVD to enforce $\det(R) = +1$ ($\text{SO}(3)$) and breaking Classical MDS mirror ambiguity ($\pm X$)**.
- **Peptide bond planar resonance ($\omega \approx 180^\circ$)**: lone-pair delocalization ($\ce{-C(=O)-NH- <-> -C(O^-)=N^+H-}$) gives $\ce{C-N}$ `~40%` double-bond character (`1.33 Å` vs. `1.46 Å` single bond), planar $sp^2$ nitrogen, six coplanar atoms per unit, fixed $C\alpha_i\text{–}C\alpha_{i+1} \approx 3.8\text{ Å}$ spacing, and `<0.05%` *cis* bonds (rising to `~5%` before **Proline**).
- *Bridge to Parts 2–4*: 3D orbital lab (`N-methylacetamide`), signed `atan2` dihedrals, Kabsch chirality guard, and `Bio.PDB` backbone parsing.

[[0,1]]{ .blue }
### 2. Steric Hindrance, Pauli Repulsion &amp; Ramachandran Basins
- **Two rotatable hinges per residue**: flanking single bonds **$\phi$ ($\ce{N-C}_\alpha$)** and **$\psi$ ($\ce{C}_\alpha\ce{-C}$)** collapse a `~2,400`-heavy-atom enzyme (`6LU7`) onto two internal coordinates per amino acid.
- **Hard-sphere Pauli repulsion ($V_{\text{rep}}(r) \propto (r_{\min}/r)^{12}$)**: van der Waals clashes forbid `>75%` of the $(\phi, \psi)$ torus, carving out the **right-handed $\alpha$-helix** (`−60°, −45°`) and **$\beta$-sheet** (`−135°, +140°`) valleys while $C\beta \cdots O_{i-1}$ clashes block the $+\phi$ half.
- **Two structural residue exceptions**:
  - **Glycine (`-H` side chain, achiral)**: zero $C\beta$ clash $\implies$ uniquely populates the **left-handed $\alpha$** quadrant (`+60°, +40°`) and tight turns (Practice 7 Q2).
  - **Proline (cyclic pyrrolidine ring)**: locks $\phi \approx -63^\circ$, lacks an amide $\ce{N-H}$ H-bond donor (breaking helices/sheets and giving zero cross-peak in $\ce{^{1}H-^{15}N}$ `HSQC`!).
- *Bridge to Parts 2–4*: `PPBuilder` Ramachandran validation, `Ace–Gly–NMe` vs. `Ace–L-Ala–NMe` 3D lab, Karplus $^3J(\phi)$ NMR couplings, and crystallographic restraints.
:::

---
# Curriculum (Continued): Motifs, Folding, Model Systems &amp; Biophysics

:::matrix { .cards cols="1fr 1fr" gap="20px" margin-top: 8px; }
[[0,0]]{ .orange }
### 3. Secondary Structure Nucleation &amp; H-Bond Geometry
- **Right-handed $\alpha$-helix**: `3.6` residues/turn (`5.4 Å` pitch) stabilized by linear **$i \to i+4$** backbone $\ce{C=O} \cdots \ce{H-N}$ H-bonds (`~2.9 Å`), holding $C\alpha_i\text{–}C\alpha_{i+3} \approx 5.1\text{ Å}$ and $C\alpha_i\text{–}C\alpha_{i+4} \approx 5.5\text{ Å}$ $\implies$ **thick main-diagonal band** on `cdist` contact maps.
- **Parallel vs. anti-parallel $\beta$-sheets**: pleated strands (`~4.8 Å` inter-strand $C\alpha$ spacing):
  - **Anti-parallel** ($N\to C$ opposite $C\to N$): straight H-bonds, $(i,j), (i+1,j-1) \implies$ **stripe perpendicular** to diagonal (Practice 7 Task 2 &amp; Q3).
  - **Parallel** ($N\to C$ alongside $N\to C$): angled H-bonds, $(i,j), (i+1,j+1) \implies$ **stripe parallel** to diagonal.
- **$\beta$-Turns, loops &amp; disulfides ($\ce{-S-S-}$)**: `Gly`/`Pro` turns reverse chain direction while solvent-exposed loops mediate binding &amp; catalysis.

[[0,1]]{ .green }
### 4. Hydrophobic Collapse, Anfinsen's Dogma &amp; Dynamics
- **Hydrophobic effect ($\Delta G = \Delta H - T\Delta S$)**: burying nonpolar side chains (`Leu, Ile, Val, Phe, Trp`) releases ordered water clathrate cages ($\Delta S_{\text{water}} > 0$), overcoming chain conformational entropy loss alongside H-bonds, salt bridges, and van der Waals packing.
- **Anfinsen's dogma &amp; folding funnels**: sequence specifies the native free-energy minimum, resolving **Levinthal's paradox** via funnel-guided collapse (assisted *in vivo* by **chaperones** `Hsp70`/`GroEL` to prevent misfolding &amp; **amyloid fibrils**).
- **Conformational ensembles &amp; `IDPs`**: rigid cores (`B < 25 Å²`) coexist with mobile surface loops (`B > 60 Å²`), multi-state allosteric conformers (`Cryo-EM` 3D classes / NMR `CPMG` `μs–ms` states), and unfolded `IDPs` (collapsed `HSQC` dispersion).

[[1,0]]{ .teal }
### 5. Hero Macromolecules of Lecture 7 (`6LU7`, `TRPV1`, `1D3Z`)
- **SARS-CoV-2 &amp; SARS-CoV-1 $M^{\text{pro}}$ (`6LU7` vs. `1UK4`, `96%` identity)**: homodimeric **cysteine protease** (chymotrypsin-like $\beta$-barrels + $\alpha$-helical dimerization domain) cleaving viral polyproteins `pp1a`/`pp1ab` via the rigid low-$B$ **catalytic dyad `His41–Cys145`** (base-activated `Cys145` thiolate $\ce{-S^-}$), covalently inhibited by peptidomimetic **`N3` (Chain `C` — Homework Task 4)**.
- **Integral membrane channels (`TRPV1`, `3J5P`)**: amphipathic transmembrane $\alpha$-helices (`C4` tetramer, central `GMG` pore) requiring detergent micelles/lipid nanodiscs instead of crystals.
- **Ubiquitin (`1D3Z`, `8.6 kDa`)**: rigid $\beta$-grasp core (`Leu8–Ile44–Val70` recognition patch) paired with a dynamically disordered **`RLRGG` C-terminal tail (`72–76`)**.

[[1,1]]{ .purple }
### 6. Structural Biophysics Behind X-Ray, Cryo-EM &amp; NMR
- **Wave diffraction &amp; radiation**: `~1 Å` X-rays scatter coherently off periodic crystal electron clouds (`Bragg` $2d\sin\theta = n\lambda$, $\ce{Se}$ K-edge anomalous scattering, `100 K` $\ce{N2}$ freezing radiolysis); `300 keV` electrons ($\lambda_{\text{dB}} = 0.0197\text{ Å}$) scatter $10^4\text{–}10^5\times$ stronger off Coulomb potentials inside amorphous **vitreous ice** (`−183 °C`).
- **Debye–Waller thermal disorder ($B = 8\pi^2\langle u^2\rangle$)**: harmonic vibration convolves atomic density by $\sigma_u$ and attenuates Bragg spots by $\exp(-B/(2d^2))$, making high-$B$ loops vanish in crystals (Practice 7 Q4).
- **Nuclear spins &amp; Brownian tumbling (NMR)**: $\ce{^{1}H}/\ce{^{15}N}/\ce{^{13}C}$ chemical shielding ($\delta$), through-space dipolar **`NOE` ($\propto r^{-6}$)**, Karplus $^3J(\phi)$, and Stokes–Einstein tumbling ($\tau_c \propto \text{MW} \implies T_2$ broadening rescued by $\ce{^{2}H}$-`TROSY`).
:::

---
# Reference Textbooks &amp; Source Material

Conceptual explanations and textbook illustrations in Part 1 are drawn from the following standard university references:

:::matrix { cols="1fr" margin-top: 6px; }
[[0,0]]{ .dense }
| Reference Textbook | Edition / Publisher | Core Chapters Used | Topics &amp; Visuals Supplied to Part 1 |
| :--- | :--- | :--- | :--- |
| **Nelson D. L., Cox M. M., Hoskins A. A.** *Lehninger Principles of Biochemistry* | 8th Ed. (W. H. Freeman, 2021) | Ch. 3 (`3.1–3.2`), Ch. 4 (`4.1–4.5`), Ch. 6 (`6.4`), Ch. 27 (`27.2`) | L-amino acid chirality, **peptide planar resonance** &amp; **Ramachandran plots** (`Gly`/`Pro` exceptions), $\alpha$-helix &amp; parallel/anti-parallel $\beta$-sheet H-bonding, hydrophobic collapse, Anfinsen's dogma, folding funnels, chaperones, IDPs, protease catalysis, ribosomal translation &amp; X-ray/Cryo-EM/NMR overview |
| **Voet D., Voet J. G.** *Biochemistry* | 4th Ed. (Wiley, 2011) | Ch. 4, Ch. 8 (`8.1–8.5`), Ch. 9 (`9.1–9.5`), Ch. 15 (`15.3–15.4`) | Quantitative peptide-plane geometry &amp; steric Ramachandran contours, globular domains &amp; quaternary structure, thermodynamic hydrophobic effect, Levinthal's paradox, **protein dynamics &amp; crystallographic $B$-factors**, amyloid misfolding, protease mechanisms &amp; structure-based drug design |
| **Berg J. M., Tymoczko J. L., Gatto G. J., Stryer L.** *Biochemistry* | 8th Ed. (W. H. Freeman, 2015) | Ch. 2 (`2.1–2.6`), Ch. 3 (`3.5`), Ch. 9 (`9.1`), Ch. 30 (`30.3`) | High-clarity secondary-structure ribbon/H-bond schematics ($\alpha$-helices, parallel vs. anti-parallel $\beta$-sheets, turns), Anfinsen Ribonuclease A refolding, **cysteine/serine protease catalytic mechanisms**, ribosomal peptidyl-transferase catalysis, and X-ray/NMR structure determination |
| **Lodish H., Berk A., Kaiser C. A., et al.** *Molecular Cell Biology* | 9th Ed. (W. H. Freeman, 2021) | Ch. 3 (`3.1–3.4`), Ch. 4 (`4.3`), Ch. 5 (`5.6`), Ch. 10 (`10.2`), Ch. 11 (`11.4`) | Hierarchical protein folding &amp; chaperones, **Ubiquitin** recognition &amp; turnover, **Cryo-EM** high-resolution imaging (`4.3`), stepwise ribosomal synthesis (`5.6`), and **integral transmembrane ion-channel architecture** (`TRPV1`-class helices in lipid bilayers) |
| **Atkins P., de Paula J., Keeler J.** *Atkins' Physical Chemistry* | 12th Ed. (Oxford University Press, 2023) | Focus 12 (`12A–12C`), Focus 14 (`14B, 14D–14E`), Focus 15 (`15A–15B`) | Quantum Pauli repulsion ($r^{-12}$ steric walls) &amp; intermolecular potentials, hydrophobic self-assembly thermodynamics ($\Delta G = \Delta H - T\Delta S$), crystal unit cells, **Bragg's Law**, **structure factors $F(\mathbf{h})$**, Fourier electron-density synthesis, and magnetic resonance fundamentals |
| **Keeler J.** *Understanding NMR Spectroscopy* | 1st Ed. (Wiley, 2005) | Ch. 2, Ch. 8, Ch. 9, Ch. 10 (`10.9`) | Larmor precession &amp; chemical shifts ($\delta$), scalar $J$-coupling, 2D heteronuclear **`HSQC`**, through-space dipolar **`NOE` ($r^{-6}$)** (`NOESY`), tumbling-driven transverse relaxation ($T_2$ line broadening), and **`TROSY`** DD–CSA interference rescue |
| **Phillips R., Kondev J., Theriot J., Garcia H.** *Physical Biology of the Cell* | 2nd Ed. (Garland Science, 2013) | Ch. 7 (`7.3`), Ch. 13 (`13.1–13.2`) | Statistical mechanics of macromolecular conformational states &amp; **gated ion channels**, thermal fluctuations, and **Stokes–Einstein diffusion** governing Brownian rotational tumbling ($\tau_c$) and protein dynamics |
:::

<!-- Read-only source library manifest (/data/BooksSorting/ — NEVER modify source files; copy/extract figures into lecture_07_folding_the_molecular_machine/images/):
1. Хімія/Біохімія/Nelson D., Cox M., Lehninger principles of biochemistry, Ed.8.pdf
2. Хімія/Біохімія/Voet D., Voet J., Biochemistry.pdf
3. Хімія/Біохімія/Berg J., Tymoczko J., Gatto G., Stryer L., Biochemistry.pdf
4. Біологія/Молекулярна біологія/Lodish H., Berk A., Kaiser C., Krieger M., Bretscher A., Ploegh H., Martin K., Yaffe M., Amon A., Molecular Cell Biology.pdf
5. Хімія/Фізична хімія/Atkins P., Paula J., Keeler J., Atkins' Physical Chemistry.pdf
6. Хімія/ЯМР/Keeler J., Understanding NMR spectroscopy.pdf
7. Біологія/Системна біологія/Phillips R., Kondev J., Theriot J., Garcia H., Physical Biology of the Cell.pdf
-->
