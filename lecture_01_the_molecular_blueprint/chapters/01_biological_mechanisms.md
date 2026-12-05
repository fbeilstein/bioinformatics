:::titlepage
[[top]]
Part 1

[[title]]
Biological Mechanisms

[[subcaption]]
DNA &amp; RNA Chemistry · Base Pairing &amp; $T_m$ · Replication Fidelity · Viral RNA · Genome Architecture · Microbial ANI
:::

---
# Biological Roadmap

Every sequencing instrument in Part 2 and every algorithm in Parts 3–4 builds directly on six biological foundations — from single nucleotides up to microbial species:

:::static-diagram { width=96% center }
{
  "nodes": [
    { "id": "chem",  "label": "1. Nucleotides\nDNA vs. RNA\nChemistry",         "x": 15,   "y": 32, "width": 170, "height": 64, "style": "fill: #2563EB; color: #fff;" },
    { "id": "helix", "label": "2. Double Helix\nBase Pairing,\nTm & Methylation", "x": 220,  "y": 32, "width": 170, "height": 64, "style": "fill: #16A34A; color: #fff;" },
    { "id": "pol",   "label": "3. Replication\nPolymerase,\nProofreading & Fork", "x": 425,  "y": 32, "width": 175, "height": 64, "style": "fill: #D97706; color: #fff;" },
    { "id": "rna",   "label": "4. RNA Viruses\nBaltimore, Eigen\n& Reverse Trans.", "x": 635, "y": 32, "width": 170, "height": 64, "style": "fill: #7C3AED; color: #fff;" },
    { "id": "arch",  "label": "5. Genomes\nSize Scaling,\nPlasmids & Repeats",   "x": 840,  "y": 32, "width": 170, "height": 64, "style": "fill: #2563EB; color: #fff;" },
    { "id": "ani",   "label": "6. Species (ANI)\n95% Boundary &\nPractice 1 Set", "x": 1045, "y": 32, "width": 170, "height": 64, "style": "fill: #16A34A; color: #fff;" }
  ],
  "links": [
    { "from": "chem",  "to": "helix" },
    { "from": "helix", "to": "pol"   },
    { "from": "pol",   "to": "rna"   },
    { "from": "rna",   "to": "arch"  },
    { "from": "arch",  "to": "ani"   }
  ]
}
:::

:::matrix { .cards cols="1fr 1fr 1fr" gap="20px" margin-top: 14px; }
[[0,0]]{ .blue }
### Molecule &amp; Double Helix
Why DNA is chemically built for archival storage, how antiparallel pairing and stacking work, and how `GC%` governs melting ($T_m$).

[[0,1]]{ .orange }
### Copying &amp; Viral RNA
How DNA polymerases achieve $10^{-10}$ fidelity in one direction ($5'\to 3'$), and how RNA viruses replicate under Eigen's error limit.

[[0,2]]{ .green }
### Genomes &amp; Microbial Species
How genome size, repeats, plasmids, and the `95% ANI` species gap frame all 8 Practice 1 organisms.
:::

---
# Pillar 1: Nucleotide Architecture — Pentoses, Bases &amp; Triphosphates


:::matrix { cols="1.15fr 0.85fr" gap="26px" }
[[0,0]]
Every DNA and RNA polymer is assembled from **nucleoside triphosphates (`dNTPs` / `NTPs`)** sharing a three-part chemical blueprint — **pentose sugar + nitrogenous base + $5'$ phosphates**:

:::matrix { cols="1fr 1fr" gap="12px" align-items: center; }
[[0,0]]
![Nucleotide pentose numbering and purine/pyrimidine rings](lecture_01_the_molecular_blueprint/images/tb_lehninger_fig8_1_nucleotide.png){ width=100 center }

[[0,1]]
![Major purine and pyrimidine bases of nucleic acids](lecture_01_the_molecular_blueprint/images/tb_lehninger_fig8_2_bases.png){ width=100 center }
:::
<p class="credit">Adapted from Nelson, Cox &amp; Hoskins, Lehninger Principles of Biochemistry (8th Ed., 2021), Figs. 8-1 &amp; 8-2.</p>

[[0,1]]
### Exact Atom Numbering &amp; Sequencing Targets
- **Pentose prime (`'`) numbering (`C1'–C5'`):** Primes distinguish sugar carbons from base ring atoms (`1–6` pyrimidine, `1–9` purine):
  - **`C1'`:** $\beta$-$N$-glycosidic bond anchoring the base.
  - **`C2'`:** $\ce{-H}$ in **DNA** (2'-deoxyribose) vs. reactive **$\ce{-OH}$** in **RNA**.
  - **`C3'`:** Free **$3'\text{-}\ce{OH}$ nucleophile** — the *exact* chemical handle required to extend every DNA chain!
  - **`C5'`:** Carries $\alpha, \beta, \gamma$ phosphates (`dNTP` energy currency).
- **Purines (`A, G`, 2 rings) vs. Pyrimidines (`C, T, U`, 1 ring):** Pairing one large purine with one small pyrimidine maintains a constant duplex width.
- **Direct Part 2 bridge:** Sanger **`2',3'-ddNTPs`** delete $3'\text{-}\ce{OH}$ permanently; Illumina **reversible terminators** cap $3'\text{-}\ce{OH}$ temporarily; PacBio tethers fluorophores to the leaving $\gamma$-phosphate!
:::

---
# Phosphodiester Polarity &amp; DNA vs RNA for Archival Storage


:::matrix { cols="0.88fr 1.12fr" gap="26px" }
[[0,0]]
:::matrix { cols="40/60" gap="10px"}
[[0,0]]
![DNA vs RNA 5-prime to 3-prime phosphodiester backbone](lecture_01_the_molecular_blueprint/images/tb_lehninger_fig8_7_backbone.png){ width=99}

[[0,1]]
![Spontaneous cytosine and 5-methylcytosine deamination](lecture_01_the_molecular_blueprint/images/tb_lehninger_fig8_29a_deamination.png){ width=88}
:::
<p class="credit">Adapted from Nelson et al., Lehninger Principles of Biochemistry (8th Ed., 2021), Figs. 8-7 &amp; 8-29a.</p>
![Alkaline hydrolysis of RNA via 2-prime hydroxyl attack](lecture_01_the_molecular_blueprint/images/tb_lehninger_fig8_8_rna_hydrolysis.png){ width=80}
<p class="credit">RNA self-cleavage via $2'\text{-}\ce{OH}$ attack (Lehninger 8th Ed., Fig. 8-8).</p>
[[0,1]]
Adjacent nucleotides link via **$3'\text{–}5'$ phosphodiester bonds**, creating an asymmetric polyanionic backbone (`pK_a < 1`, negatively charged at pH 7) that runs strictly from **$5'\text{-}\ce{PO4^{2-}} \to 3'\text{-}\ce{OH}$**.

### Two Chemical Upgrades That Made DNA Life's Hard Drive
1. **Deleting $2'\text{-}\ce{OH}$ stops self-destruction ($\sim 10^5\times$ stabler):** In RNA, the neighboring $2'\text{-}\ce{OH}$ acts as an internal nucleophile attacking the phosphodiester phosphorus to cleave the backbone (`2',3'-cyclic phosphate`) — explaining why genomic DNA survives acoustic shotgun shearing while viral/cellular RNA degrades rapidly!
2. **Methylating Uracil $\to$ Thymine exposes $\ce{C -> U}$ decay:** Spontaneous hydrolytic deamination converts **`~100–500` cytosines/cell/day** into uracil ($\ce{C + H2O -> U + NH3}$). Because DNA uses **Thymine (`5`-methyluracil)** natively, Uracil-DNA Glycosylase (`UDG`) flags every `U` in DNA as damage — whereas **`5mC` deamination ($\to \text{T}$)** creates a stealth `G:T` mismatch hotspot *(Lecture 3)*!
:::

---
# Pillar 2: Antiparallel Watson–Crick Pairing &amp; Base Stacking

In 1953, Watson, Crick, Franklin, and Wilkins revealed that two complementary DNA strands run in **opposite (antiparallel) chemical directions** ($5'\to 3'$ paired against $3'\to 5'$):

:::matrix { cols="1.08fr 0.92fr" gap="26px" }
[[0,0]]
![Antiparallel DNA strands and Watson-Crick A=T and G≡C hydrogen bonding](lecture_01_the_molecular_blueprint/images/tb_lehninger_fig8_11_basepairs.png){ width=96 center }
<p class="credit">Adapted from Nelson et al., Lehninger Principles of Biochemistry (8th Ed., 2021), Fig. 8-11.</p>

[[0,1]]
### Geometry, Thermodynamics &amp; Canonical $k$-mers
- **Isosteric base-pair width (`~10.8–11.1 Å` $C1'\text{–}C1'$):** Both **`A=T` (2 H-bonds)** and **`G≡C` (3 H-bonds)** span virtually the exact same glycosidic span — so any non-Watson–Crick mismatch (`G:G` purine bulge or `C:T` pinch) physically distorts the helix and triggers polymerase rejection!
- **Stacking drives stability; H-bonds drive specificity:**
  - Water competes for unpaired base H-bonds, so duplex formation gains most of its favorable free energy ($\Delta G < 0$) from **hydrophobic burial** and **$\pi\text{–}\pi$ aromatic base stacking** (`G≡C` steps stack more strongly than `A=T` steps).
  - Exact donor/acceptor H-bond complementarity enforces Chargaff's rules (`A = T`, `G = C`).
- **Direct bridge to Parts 2–3 (`Canonical k-mers`):** Because a sheared dsDNA duplex has **no preferred "top" strand**, symmetric Y-adapter ligation sequences the forward ($5'\to 3'$) and reverse-complement strands `50/50` — forcing `mash` to hash $\min(x, \overline{x}^{\text{rev}})$!
:::

---
# B-DNA 3D Helical Geometry &amp; Native Base Methylation

:::matrix { cols="0.95fr 1.05fr" gap="26px" }
[[0,0]]
![B-DNA major and minor groove helical dimensions](lecture_01_the_molecular_blueprint/images/tb_lehninger_fig8_13_bdna.png){ width=55 center }
<p class="credit">B-DNA ribbon, stick, and space-filling views (Lehninger 8th Ed., Fig. 8-13).</p>
![Native methylated bases 5mC and 6mA](lecture_01_the_molecular_blueprint/images/tb_lehninger_fig8_5a_methylation.png){ width=50 center }
<p class="credit">Native methylated bases (Lehninger 8th Ed., Fig. 8-5a).</p>

[[0,1]]
Under physiological hydration, genomic DNA adopts the **right-handed B-DNA double helix** — exposing sequence-specific chemical barcodes along its grooves and carrying native **epigenetic methyl marks**.

### Structural Parameters &amp; Molecular Readout
- **B-DNA dimensions:** Diameter **`20 Å`**, axial rise **`3.4 Å/bp`**, helical pitch **`~36 Å` (`~10.5 bp/turn` in solution)**; negatively charged phosphates face solvent while hydrophobic bases stack perpendicular to the axis.
- **Major vs. Minor Groove:** Asymmetric glycosidic bond angles create a wide **Major Groove** (displaying 4 unique H-bond/methyl patterns for `A:T`, `T:A`, `G:C`, `C:G` — read by transcription factors &amp; restriction enzymes without unzipping the helix!) and a narrow **Minor Groove** (used by DNA polymerases as a universal shape ruler!).
- **Native methylation (`5mC`, `6mA`):** Bacterial `Dam` (`GATC` $\to$ `6mA`) and `Dcm`/`CpG` (`5mC`) methyltransferases sit in the major groove without altering Watson–Crick pairing — erased by PCR, yet **read directly as ionic-current shifts on Oxford Nanopore** *(Part 2)*!
:::

---
# Thermal Denaturation ($T_m$), `GC%` &amp; UV Hyperchromicity

:::matrix { cols="38/62"}
[[0,0]]
![Cooperative DNA Melting Curves at 50 mM Na+](lecture_01_the_molecular_blueprint/images/part1_tm_melting_curves.png){ width=94}
![Melting Temperature Tm vs GC Content and Ionic Shielding](lecture_01_the_molecular_blueprint/images/part1_tm_vs_gc_salt.png){width=94}

[[0,1]]
Because the two DNA strands are held together solely by **non-covalent** stacking and H-bonds, heating or raising pH **reversibly unzips (denatures)** the duplex into single strands — and cooling **re-anneals** exact complements:

### Cooperative Zipping &amp; Ionic Shielding
- **UV `260 nm` hyperchromicity:** Stacked bases in dsDNA electronically quench one another; unzipping boosts `260 nm` UV absorbance by **`+40%`**, yielding a sharp sigmoidal transition centered at the **melting temperature $T_m$** (50% melted).
- **Marmur–Doty / Salt Law:**
  $$T_m \approx 81.5 + 16.6\log_{10}[\ce{Na^+}] + 0.41\,(\text{GC}\\%) - 600/L$$
  Cations ($\ce{Na^+}, \ce{Mg^{2+}}$) shield repulsion between negatively charged backbones, raising $T_m$; `G≡C` adds `+0.41 °C` per `%GC`.

### Direct Impact on Sequencing &amp; Practice 1 Genomes
- **Nearly `14 °C` $T_m$ spread across our Practice 1 bacteria:** *S. aureus* (`32.8% GC`, $T_m \approx 73.4\ ^\circ\text{C}$) melts far below *P. aeruginosa* (`66.6% GC`, $T_m \approx 87.2\ ^\circ\text{C}$)!
- **Primer annealing &amp; Illumina PCR GC bias:** Standard thermal cycling (`55–72 °C` extension) under-amplifies both extreme AT-rich fragments (poor annealing) and extreme GC-rich windows (stubborn secondary hairpins) — visible directly in `fastp` GC-content QC plots *(Parts 2 &amp; 4)*!
:::

---
# Pillar 3: DNA Polymerase Active Site &amp; Two-Metal-Ion Catalysis

Every natural genome replicator — and every sequencing-by-synthesis chemistry in Part 2 — runs on a single universal reaction: **template-directed nucleotidyl transfer** onto a primer's free **$3'\text{-}\ce{OH}$**:

:::matrix { cols="0.92fr 1.08fr" gap="28px" }
[[0,0]]
![Two-Mg2+ DNA polymerase catalytic mechanism](lecture_01_the_molecular_blueprint/images/tb_lehninger_fig25_3_polymerase.png){ width=84 center }
<p class="credit">Two-$\ce{Mg^{2+}}$ DNA polymerase mechanism (Lehninger 8th Ed., Mechanism Fig. 25-3).</p>

[[0,1]]
### Two-$\ce{Mg^{2+}}$ Chemistry &amp; Irreversible Thermodynamics
1. **Strict input requirements:** DNA polymerases **cannot start *de novo*** — they require a base-paired **primer with a free $3'\text{-}\ce{OH}$**, a **single-stranded template**, and incoming **`dNTPs`**.
2. **Two conserved $\ce{Mg^{2+}}$ ions (coordinated by `Asp` in the Palm):**
   - **Metal A (top):** Lowers the $\text{p}K_a$ of the primer $3'\text{-}\ce{OH}$, generating the nucleophilic $3'\text{-}\ce{O^-}$ that attacks the incoming dNTP's **$\alpha$-phosphate**.
   - **Metal B (bottom):** Stabilizes the pentacovalent transition state and neutralizes the leaving **pyrophosphate ($\ce{PP_i}$)** group.
3. **Thermodynamic ratchet:** Phosphodiester bond formation alone has $\Delta G^\circ \approx 0$; immediate cleavage by pyrophosphatase ($\ce{PP_i + H2O -> 2 P_i}$, $\Delta G^\circ \approx -19\text{ kJ/mol}$) makes elongation **irreversible**!
- **Part 2 instrument hook:** Sanger (`ddNTP`) &amp; Illumina (`3'-O-azidomethyl`) kill **Metal A's $3'\text{-}\ce{OH}$ attack**, while PacBio links fluorescent dyes to **Metal B's leaving $\gamma$-phosphate** so cleavage produces a light pulse!
:::

---
# Why Strictly $5' \to 3'$? Proofreading Energetics &amp; Fidelity

Every known DNA and RNA polymerase on Earth elongates exclusively in the **$5' \to 3'$ direction** — never $3' \to 5'$. The reason is not historical accident; it is **chemical proofreading physics**:

:::matrix { cols="1.05fr 0.95fr" gap="26px" }
[[0,0]]
![DNA polymerase palm fingers thumb switching mismatch to 3-to-5 exonuclease site](lecture_01_the_molecular_blueprint/images/tb_lodish_fig5_10_proofreading.png){ width=96 center }
<p class="credit">Right-hand polymerase (Pol $\leftrightarrow$ Exo) proofreading (Lodish et al., Molecular Cell Biology, 9th Ed., Fig. 5-10).</p>

### The Energetic Proof of $5' \to 3'$ Synthesis
- **In real $5' \to 3'$ synthesis:** When a mismatched base is excised by the **`3'→5'` exonuclease (`Exo`)**, the trimmed strand still exposes a clean **$3'\text{-}\ce{OH}$** — and the *next* incoming `dNTP` brings a fresh high-energy triphosphate to resume growth!
- **In hypothetical $3' \to 5'$ synthesis:** The high-energy triphosphate would have to sit on the *growing strand's* $5'$ end. Excising a mismatch would leave a **dead $5'$-monophosphate**, permanently terminating replication!

[[0,1]]{.dense}
### The Four-Layer Biological Fidelity Cascade
| Fidelity Layer | Mechanism | Cumulative Error / bp |
| :--- | :--- | :---: |
| **1. Base-pair $\Delta\Delta G$** | Watson–Crick H-bonds alone (`~2–4 kcal/mol`) | $\sim 10^{-2}$ |
| **2. Pol induced fit** | Fingers close tightly around `10.85 Å` Watson–Crick geometry; minor-groove H-bond ruler | $\sim 10^{-4}\text{–}10^{-5}$ |
| **3. $3'\to 5'$ Exo** | Mismatched $3'$ end frays `~3 nm` into `Exo` cleft and is hydrolyzed | $\sim 10^{-7}$ |
| **4. Mismatch Repair** | `MutS/MutL/MutH` scans post-fork; uses `Dam` `6mA` hemimethylation to fix the *new* strand | **$\sim 10^{-9}\text{–}10^{-10}$** |

- **Why bioinformatics QC exists (Parts 2–4):** Living cells copy *E. coli*'s `4.64 Mb` genome with **`< 0.001` errors/division**, whereas Illumina (`10⁻³`) and raw Nanopore (`10⁻²`) sit **`10⁷–10⁸×` noisier** — creating millions of false singleton $k$-mers removed by `fastp` and `mash -m 2`!
:::

---
# The Bacterial Replisome: Helicase, Primase, Okazaki &amp; Clamp


:::matrix { cols="1.15fr 0.85fr" gap="24px" }
[[0,0]]
Because DNA strands are **antiparallel** yet DNA polymerases synthesize strictly **$5' \to 3'$**, replicating both strands simultaneously at a moving fork requires a coordinated megadalton machine — the **replisome**:

:::matrix { cols="1.22fr 1fr" gap="10px" align-items: center; }
[[0,0]]
![Leading and lagging strand Okazaki synthesis at a replication fork](lecture_01_the_molecular_blueprint/images/tb_lodish_fig5_11_fork.png){ width=98 center }

[[0,1]]
![Trombone model of coordinated replisome with helicase and sliding clamps](lecture_01_the_molecular_blueprint/images/tb_berg_fig28_24_trombone.png){ width=98 center }
:::
<p class="credit">Left: Leading vs. lagging Okazaki fragments (Lodish 9th Ed., Fig. 5-11). Right: Trombone replisome with DnaB helicase &amp; $\beta_2$ clamps (Berg, Tymoczko, Gatto &amp; Stryer, Biochemistry, 8th Ed., Fig. 28.24).</p>

[[0,1]]
### Fork Mechanics &amp; Enzymes Repurposed in Part 2
1. **`DnaB` Helicase + `SSB` + `DNA Gyrase`:** Hexameric ring unzips dsDNA using ATP; `SSB` prevents hairpin re-annealing; `Gyrase` relieves positive supercoils ahead of the fork. *Repurposed as Oxford Nanopore's motor ratchet (`~450 bp/s`)!*
2. **`DnaG` Primase &amp; Leading vs. Lagging Strands:** Synthesizes short RNA primers (`~10 nt`); the **leading strand** grows continuously while the **lagging strand** loops ("trombone") into **`~1–2 kb` Okazaki fragments**.
3. **$\beta_2$ Sliding Clamp (`PCNA` in eukaryotes):** Donut-shaped ring tethers Pol III for **`> 100 kb` processivity** (`~1,000 nt/s`) — mirrored by PacBio's ultra-processive **$\Phi 29$ DNA polymerase** circling SMRTbells `10–30×`!
4. **Pol I (`5'→3'` Exo) + DNA Ligase:** Replaces RNA primers with DNA and seals nicks — the exact **DNA ligase** chemistry used to attach Illumina Y-adapters!
:::

---
# DNA Melting ($T_m$), Proofreading &amp; Eigen Threshold

<div style="float: right; width: 65%; margin: 4px 0 12px 26px;">
<iframe src="lecture_01_the_molecular_blueprint/demo/dna_chemistry_tm_fidelity_lab.html" title="Interactive DNA Melting Tm, Ionic Shielding, and Replication Fidelity Lab" style="width: 100%; height: 525px; border: 1px solid var(--border-color); border-radius: 10px; background: var(--secondary-bg); display: block;"></iframe>
</div>

### Guided Exploration
- **Tab 1 (`DNA Melting Tₘ, GC% & Salt`):**
  - Click **`S. aureus (32.8%)`** vs. **`P. aeruginosa (66.6%)`**: observe $T_m$ jump **`+13.8 °C`** (`71.4° → 85.2°C`) and flip from **AT-Rich Dropout** to **GC Hairpin Risk**!
  - Click **`20-nt PCR Primer`**: see how the `−600/L` length penalty drops $T_m$ to **`50.4 °C`** — then drag **`Salt [Na⁺]`** from `50 mM → 150 mM` to measure ionic shielding (`+7.9 °C`).
- **Tab 2 (`Fidelity Cascade & Eigen Threshold`):**
  - Start on **`E. coli Pol III + MMR`** (`4.64 Mbp`, `G·μ = 0.0005`, `100%` intact 21-mers), then click **`3'→5' Exo`** and **`MMR`** OFF to watch *E. coli* plunge straight into **Error Catastrophe ($G\mu > 1$)**!
  - Compare **`Ebola RdRp`** (`19 kb`, `G·μ = 1.14`, right on the quasispecies edge!) against **`SARS-CoV-2 +ExoN`** (`30 kb`, `G·μ = 0.045`) and **`Illumina Q30`** (`97.9%` intact 21-mers) vs. **`Raw Nanopore`** (`81.0%` intact 21-mers!).

<button class="demo-btn" onclick="window.open('lecture_01_the_molecular_blueprint/demo/dna_chemistry_tm_fidelity_lab.html', '_blank')">Open Fullscreen ↗</button>

<div style="clear: both;"></div>

---
# Pillar 4: Baltimore Viral Classes — `+ssRNA` vs. `-ssRNA`

Not every organism stores its molecular blueprint in double-stranded DNA. Two of our **8 Practice 1 outbreak pathogens** (**SARS-CoV-2** and **Ebola virus**) are **single-stranded RNA viruses** — classified by David Baltimore according to how their genome generates translatable **`+mRNA`**:

:::matrix { cols="0.95fr 1.05fr" gap="28px" }
[[0,0]]
<div class="img-overlay" style="width: 94%;">
![The Baltimore viral genome classification system](lecture_01_the_molecular_blueprint/images/tb_flint_fig1_11_baltimore.png){ width=100 }
<span class="pin" style="left: 2%; top: 15%;">VI (RT): HIV-1, Retroviruses</span>
<span class="pin" style="right: 2%; top: 4%;">II: Parvovirus, ΦX174</span>
<span class="pin" style="right: 2%; top: 33%;">I: Herpes, Adeno, T4</span>
<span class="pin hl" style="left: 2%; top: 77%;">IV: SARS-CoV-2 ★, Polio, Zika</span>
<span class="pin" style="right: 2%; top: 73%;">III: Rotavirus, Reovirus</span>
<span class="pin hl" style="right: 51%; top: 88%;">V: Ebola ★, Influenza, Rabies</span>
</div>
<p class="credit">The Baltimore Classification mapping viral genome classes to +mRNA (Flint, Racaniello, Rall, Skalka &amp; Enquist, Principles of Virology, 4th Ed., Fig. 1.11; examples overlaid).</p>

[[0,1]]
### Two Contrasting RNA Pathogens in Practice 1
- **Class IV — Positive-Sense `+ssRNA` (SARS-CoV-2, *Coronaviridae*, `29.9 kb`):**
  - Genomic RNA has the **exact same polarity as mRNA** ($5'$ cap + $3'$ poly-A tail); host ribosomes translate viral polyproteins (`pp1a`/`pp1ab`, including $M^{\text{pro}}$ from Lecture 7!) immediately upon entry.
  - Viral `RdRp` synthesizes a complementary `-RNA` intermediate, which templates new `+RNA` genomes and subgenomic mRNAs.
- **Class V — Negative-Sense `-ssRNA` (Ebola virus, *Filoviridae*, `18.9 kb`):**
  - Genomic RNA is **complementary** to mRNA — completely untranslatable by host ribosomes (`naked -ssRNA` is non-infectious!).
  - Because host cells possess **zero `RdRp`**, Ebola virions **must physically package their own viral `RdRp` (`L` polymerase)** inside every viral particle to transcribe `+mRNA` immediately upon infection!
:::

---
# Viral `RdRp` Fidelity &amp; Eigen's Error Threshold ($G_{\max} \approx 1/\mu$)

:::matrix { cols="38/62" gap="24px" }
[[0,0]]
![Biological Fidelity Layers vs Viral and Sequencer Error](lecture_01_the_molecular_blueprint/images/part1_fidelity_cascade.png){ width=94 center }
![Eigen Error Threshold Constraining Genome Size](lecture_01_the_molecular_blueprint/images/part1_eigen_threshold.png){ width=94 center }

[[0,1]]
Why are RNA virus genomes `~10–30 kb` while bacterial dsDNA chromosomes span `~2–7 Mb` (`>100×` larger)? Manfred Eigen proved that **replication error rate $\mu$ sets a hard physical ceiling on genome size**:

### Eigen's Error Catastrophe ($G \cdot \mu \lesssim 1$)
- If a polymerase averages **`> 1` lethal error per genome copy ($G\mu > 1$)**, genetic information dissolves into a non-viable mutant swarm (**error catastrophe**).
- **Unproofread `RdRp` (Ebola, Influenza, Polio):** Lacks a $3'\to 5'$ exonuclease ($\mu \sim 10^{-4}\text{–}10^{-5}/\text{nt}$) $\implies$ genomes stall below **`~15–20 kb`**, existing as rapidly adapting **quasispecies clouds**!

### How SARS-CoV-2 Broke the RNA Size Wall (`nsp14 ExoN`)
- **Coronaviruses are the giants of the RNA virus world (`~30 kb`):** They encode a dedicated **$3'\to 5'$ exoribonuclease (`nsp14 ExoN`)** that lowers error rate $\sim 30\text{–}100\times$ ($\mu \sim 10^{-6}/\text{nt}$) — rescuing `29.9 kb` SARS-CoV-2 well below Eigen's threshold *(Rybicki, 7th Ed., Ch. 8)*!
- **Bioinformatics consequence:** Rapid viral mutation means `k = 21` shatters into mismatches across outbreak variants — Practice 1 uses **shorter $k$-mers (`k = 11–15`)** for viral sketches!
:::

---
# Reverse Transcription: Converting Viral RNA to Sequenceable `ds-cDNA`

Standard Illumina and PacBio DNA polymerases **cannot read RNA templates** — so sequencing RNA pathogens like **Ebola** or **SARS-CoV-2** (and every RNA-seq experiment in Lectures 4–6!) requires **Reverse Transcriptase (`RT`)**:

:::matrix { cols="0.98fr 1.02fr" gap="28px" }
[[0,0]]
![HIV-1 Reverse Transcriptase showing Polymerase and RNase H two-metal active sites](lecture_01_the_molecular_blueprint/images/tb_flint_fig7_11_rt.png){ width=94 center }
<p class="credit">Dual active sites of retroviral Reverse Transcriptase: Palm/Fingers/Thumb DNA polymerase ($\ce{Me^{2+}}$) + RNase H ($\ce{Me^{2+}}$) degrading the RNA template (Flint et al., 4th Ed., Fig. 7.11).</p>

[[0,1]]
### Three Enzymatic Steps from `ssRNA` $\to$ `ds-cDNA`
1. **Priming (`Random Hexamers` or `Oligo(dT)`):** Like DNA Pol, `RT` requires a $3'\text{-}\ce{OH}$ primer annealed onto the viral RNA (random `N₆` primers capture non-polyadenylated `-ssRNA` like **Ebola**; oligo(dT) captures poly-A `+ssRNA` like **SARS-CoV-2**).
2. **First-Strand `cDNA` Synthesis + `RNase H` Cleavage:** `RT`'s polymerase domain uses two $\ce{Mg^{2+}}$ ions to copy `RNA → RNA:DNA hybrid`; its coupled **`RNase H`** domain digests away the original RNA strand.
3. **Second-Strand Synthesis $\to$ `ds-cDNA`:** DNA polymerase converts single-stranded cDNA into stable **`ds-cDNA`**, which enters the exact same Y-adapter ligation &amp; Illumina SBS workflow as bacterial DNA *(Part 2)*!
- **Exception (`Direct RNA Nanopore`):** Oxford Nanopore can translocate native viral `+ssRNA` directly without `RT` — preserving RNA modifications (`m6A`), at higher raw error.
:::

---
# Pillar 5: Genome Size Scaling, Coding Density &amp; Repetitive DNA

:::matrix { cols="40/60" gap="24px" }
[[0,0]]
Across the tree of life, genome size $G$ spans **over five orders of magnitude** — driven not simply by gene count, but by **introns and repetitive transposable elements**:

![Comparative 200 kb genome architecture across Human, Yeast, Drosophila, and Maize](lecture_01_the_molecular_blueprint/images/tb_brown_fig7_15_euk_genomes.png){ width=100 }
<p class="credit">Identical 200 kb genomic windows comparing gene density (green exons, gray introns) and transposable repeats (LINE, SINE, LTR, DNA transposons) across Eukaryotes (Brown, Genomes, 5th Ed., 2023, Fig. 7.15).</p>

[[0,1]]
### From Ultra-Dense Viruses &amp; Bacteria to Repeat-Rich Eukaryotes
- **RNA Viruses (`10–30 kb`):** `> 95%` coding, overlapping reading frames &amp; polyproteins (zero wasted space under Eigen's ceiling).
- **Bacteria (`1.5–7 Mb`, e.g. *E. coli* `4.64 Mb`):** **`~88–90%` protein-coding**, intron-free genes packed into polycistronic **operons**; scarce repeats (`IS` elements, `rRNA` operons).
- **Human (`3.1 Gb`):** Only **`~1.5%` protein-coding exons**; `~25%` introns and **`~50%` repetitive elements** (`LINEs`, `SINEs`/`Alu`, `LTRs`, satellites) — explaining why short `150 bp` reads cannot span repeats and require long reads (`PacBio HiFi`/`ONT`) for telomere-to-telomere assembly!

### Direct Mathematical Bridge to Parts 2–4
- **Sequencing budget (`Lander–Waterman`):** Reaching $30\times$ coverage ($N = C G / L$) costs `~6,000` reads for SARS-CoV-2 (`30 kb`), `~930,000` reads for *E. coli* (`4.64 Mb`), and **`~620 million`** reads for human (`3.1 Gb`)!
- **Goldilocks $k$-mer floor (`Part 3`):** Random $k$-mer collisions stay below $p$ only when $k > \log_4(G / p) \implies$ `k = 11–15` for viruses, **`k = 21`** for bacteria (`4^{21} \approx 4.4 \times 10^{12} \gg 4.6 \times 10^6`), and `k = 31` for human!
- **Contamination alarm (`mash` $\hat{G}$):** If an *E. coli* sample reports $\hat{G} \approx 3\text{ Gb}$ (or `10 Mb`), suspect host human DNA or mixed-species contamination immediately!
:::

---
# Bacterial Chromosomes, Plasmids, `GC%` Skew &amp; Homopolymers


:::matrix { cols="30/70" gap="26px" }
[[0,0]]
![Circular 4642 kb E. coli K-12 genome map](lecture_01_the_molecular_blueprint/images/tb_brown_fig8_8_ecoli_circle.png){ width=100 center }
![Bacterial nucleoid and extrachromosomal plasmids](lecture_01_the_molecular_blueprint/images/tb_brown_fig8_6_plasmids.png){ width=100 }

[[0,1]]
Unlike linear histone-wrapped human chromosomes, our **6 Practice 1 bacteria** store their core blueprint on a **supercoiled circular dsDNA chromosome** accompanied by mobile **plasmids**:

### Prokaryotic Architecture &amp; Downstream Pitfalls
- **Circular nucleoid &amp; supercoiling:** A single bidirectional origin (*oriC*) and terminus (*Ter*) replicate the entire `4.64 Mb` chromosome in `~40 min`; negative supercoiling compacts `~1.5 mm` of DNA into a `2 µm` cell *(Snyder 4th Ed., Ch. 1)*.
- **Plasmids &amp; resistance cassettes (`MRSA`):** Small circular plasmids (`2–200 kb`) and mobile islands (like *S. aureus* **`SCCmec` / `mecA`** conferring methicillin resistance) transfer horizontally across strains — **creating the unequal-size containment problem ($|A| \ll |B|$):** comparing a `50 kb` plasmid against a `5 Mb` chromosome gives low Jaccard ($J \le 0.01$) even at `100%` containment!
- **Compositional extremes &amp; homopolymers:** Bacterial `GC%` spans `32.8%` (*S. aureus*) to `66.6%` (*P. aeruginosa*); long homopolymer runs (`AAAAAAA...`) cause polymerase slippage and **Oxford Nanopore dwell-time indels** *(Part 2)*!

<p class="credit">Top: Circular 4,642 kb E. coli K-12 chromosome (oriC, clockwise/counterclockwise strands; Brown 5th Ed., Fig. 8.8). Bottom: Nucleoid + extrachromosomal plasmids (Brown, Fig. 8.6).</p>

:::

---
# Pillar 6: Sequence Divergence, `95% ANI`

As bacterial lineages diverge from a common ancestor, point substitutions accumulate across the genome. Surprisingly, pairwise **Average Nucleotide Identity (`ANI`)** across prokaryotes is not uniform — it exhibits a sharp **natural species discontinuity at `~95% ANI`**:

![](lecture_01_the_molecular_blueprint/images/part1_practice1_organisms_ani.png){ width=82 }

:::matrix { cols="1fr" margin-top: 4px; }
[[0,0]]{ .dense .smaller-table }
| Practice 1 Organism | Domain / Class | Genome Size $G$ | `GC%` | Key Biological / Genomic Feature | Expected `Mash D` vs. *E. coli* |
| :--- | :--- | :---: | :---: | :--- | :---: |
| ***Escherichia coli* (Ref)** | Gram− bacterium | `4.64–5.2 Mb` | `50.8%` | Model enteric rod; circular chromosome + open pan-genome | **`< 0.04` (`ANI > 96%`)** |
| ***Salmonella enterica*** | Gram− bacterium | `~4.86 Mb` | `52.2%` | Closest relative to *E. coli* (`~100 Myr` split; **`~91%` ANI**) | **`~0.08–0.09` (nearest neighbor!)** |
| ***Pseudomonas aeruginosa*** | Gram− bacterium | `~6.26 Mb` | **`66.6%`** | Opportunistic pathogen; large versatile genome, **high-GC PCR stress** | `> 0.25` (distinct family) |
| ***Bacillus subtilis*** | Gram+ bacterium | `~4.22 Mb` | `43.5%` | Model spore-forming soil bacterium; thick peptidoglycan wall | `> 0.25` (distinct phylum) |
| ***Listeria monocytogenes*** | Gram+ bacterium | `~2.94 Mb` | `38.0%` | Foodborne intracellular pathogen; compact low-GC chromosome | `> 0.25` (distinct phylum) |
| ***Staphylococcus aureus* (MRSA)** | Gram+ bacterium | `~2.82 Mb` | **`32.8%`** | Hospital pathogen; **`SCCmec` (`mecA`)** resistance, **low-GC AT-rich** | `> 0.25` (distinct phylum) |
| **SARS-CoV-2** | `+ssRNA` virus | `29.9 kb` | `38.0%` | Coronavirus; **`nsp14 ExoN`** proofreading; requires `RT → ds-cDNA` | Unrelated (`k = 11–15` viral) |
| **Ebola virus** | `-ssRNA` virus | `18.9 kb` | `41.1%` | Filovirus; packaged error-prone `RdRp`; requires `RT → ds-cDNA` | Unrelated (`k = 11–15` viral) |
:::

---
# Biology-to-Digital Traceability Map (Part 1 $\to$ Parts 2–4)

Every physical sequencing choice in **Part 2** and every computational rule in **Parts 3 &amp; 4** solves a specific molecular mechanism introduced in **Part 1**:

:::matrix { cols="1fr" margin-top: 6px; }
[[0,0]]{ .dense }
| Molecular / Biological Mechanism (Part 1) | Instrument Exploitation or Constraint (Part 2) | Downstream Algorithm &amp; Tool (Parts 3–4) |
| :--- | :--- | :--- |
| **Free $3'\text{-}\ce{OH}$ + two-$\ce{Mg^{2+}}$ $\ce{PP_i}$ release** | Sanger `ddNTP`, Illumina reversible $3'$-block, PacBio $\gamma$-dye $\ce{PP_i}$ | SBS cyclic basecalling &amp; Phred $Q$ calibration |
| **DNA lacks $2'\text{-}\ce{OH}$ (vs. fragile RNA)** | Acoustic shotgun shearing of dsDNA; immediate `RT` needed for RNA | `RNA → ds-cDNA` preprocessing for Ebola &amp; SARS-CoV-2 |
| **Antiparallel dsDNA symmetry ($5'\to 3'$ / $3'\to 5'$)** | Symmetric Y-adapter ligation samples both strands `50/50` | **Canonical $k$-mers** $\min(x, \overline{x}^{\text{rev}})$ in `mash` |
| **Thermal $T_m(\text{GC}\%, [\ce{Na^+}])$ &amp; base stacking** | Primer annealing, bridge amplification, extreme-GC PCR dropout | `fastp` GC-content profile &amp; per-base composition QC |
| **Native `5mC`/`6mA` major-groove methylation** | Erased by PCR; directly shifts Oxford Nanopore ionic current | Neural modified-base calling on raw `POD5` squiggles |
| **In vivo fidelity ($10^{-10}$) vs. sequencer error ($10^{-3}\text{–}10^{-2}$)** | Clonal clusters &amp; multi-pass `HiFi` reduce raw optical/pore noise | `fastp --cut_right` trimming &amp; **`mash -r -m 2`** Bloom filter |
| **Viral `RdRp` error threshold vs. bacterial `4.6 Mb` $G$** | Shotgun read depth scales as $N = C G / L$ (`Lander–Waterman`) | Goldilocks $k$ (`k=11–15` viral vs. `k=21` bacterial) &amp; `mash` $\hat{G}$ |
| **Circular chromosomes + mobile plasmids (`MRSA`)** | Homopolymers cause ONT indels; plasmids have $|A| \ll |B|$ | Containment sketches vs. Jaccard; long-read repeat resolution |
| **Prokaryotic `ANI ≥ 95%` species discontinuity** | Whole-genome shotgun reads from outbreak isolates | **`mash dist < 0.05`** separates *E. coli* from *S. enterica* (`~0.085`) |
:::

> **Unifying Principle:** Bioinformatics never treats DNA as an abstract ASCII string — every parameter (`k = 21`, `-m 2`, canonical hashing, `D < 0.05`) is anchored in covalent bond chemistry, enzyme fidelity, and evolutionary genomics.

---
# Summary &amp; Bridge to Part 2 (Instrumental Methods)

:::matrix { .summary cols="1fr 1fr 1fr" gap="20px" }
[[0,0]]{ .blue }
### Chemistry &amp; Helix
#### Structural Blueprint
- Pentose $1'\text{–}5'$, purines vs. pyrimidines, $5'\to 3'$ phosphodiester polarity
- Deleting $2'\text{-}\ce{OH}$ &amp; using Thymine make DNA archival (`10⁵×` stabler)
- Antiparallel Watson–Crick pairing + $\pi\text{–}\pi$ stacking $\implies$ canonical $k$-mers
- $T_m(\text{GC}\%, [\ce{Na^+}])$ spans `14 °C` across Practice 1; `5mC`/`6mA` mark native DNA

[[0,1]]{ .orange }
### Enzymes &amp; RNA Viruses
#### Copying &amp; Fidelity
- Two-$\ce{Mg^{2+}}$ $3'\text{-}\ce{OH}$ attack + irreversible $\ce{PP_i}$ hydrolysis
- Strictly $5'\to 3'$ enables $3'\to 5'$ proofreading $\to$ **`10⁻¹⁰`/bp** with MMR
- Replisome helicase, clamp &amp; ligase inspire ONT, PacBio &amp; Illumina hardware
- `+ssRNA` (SARS-CoV-2 `+ExoN`) vs. `-ssRNA` (Ebola `RdRp`) require `RT → ds-cDNA`

[[0,2]]{ .green }
### Genomes &amp; Microbial ANI
#### Scale &amp; Species
- $G$ spans `19 kb` (Ebola) $\to$ `4.6 Mb` (*E. coli*) $\to$ `3.1 Gb` (human, `~50%` repeats)
- Circular bacterial chromosomes + mobile resistance plasmids (`MRSA`)
- `ANI ≥ 95%` (`Mash D < 0.05`) cleanly separates *E. coli* from *S. enterica* (`~91%`)
- All **8 Practice 1 pathogens** now anchored by $G$, `GC%`, and nucleic-acid class
:::

> **Next up (Part 2 — Instrumental Methods):** Now that we understand the $3'\text{-}\ce{OH}$ nucleophile, reversible $T_m$ melting, polymerase $\ce{PP_i}$ catalysis, helicase unwinding, and viral `RT → ds-cDNA` conversion, **Part 2** shows how **Sanger**, **Illumina SBS**, **Oxford Nanopore**, and **PacBio HiFi** engineer these exact molecules into high-throughput digital sequencers producing `FASTQ` reads!

---
# Reference Textbooks &amp; Source Material

Conceptual explanations and textbook illustrations in Part 1 are drawn from the following standard university references:

:::matrix { cols="1fr" margin-top: 6px; }
[[0,0]]{ .dense }
| Reference Textbook | Edition / Publisher | Core Chapters Used | Topics &amp; Visuals Supplied to Part 1 |
| :--- | :--- | :--- | :--- |
| **Nelson D. L., Cox M. M., Hoskins A. A.** *Lehninger Principles of Biochemistry* | 8th Ed. (W. H. Freeman, 2021) | Ch. 8 (`Figs. 8-1, 8-2, 8-5, 8-7, 8-8, 8-11, 8-13, 8-29`), Ch. 25 (`Fig. 25-3`) | Nucleotide structure, phosphodiester polarity, RNA $2'\text{-}\ce{OH}$ hydrolysis vs. DNA stability, $\ce{C -> U}$ deamination, Watson–Crick H-bonding &amp; B-DNA grooves, `5mC`/`6mA` methylation, two-$\ce{Mg^{2+}}$ polymerase catalysis |
| **Berg J. M., Tymoczko J. L., Gatto G. J., Stryer L.** *Biochemistry* | 8th Ed. (W. H. Freeman, 2015) | Ch. 4, Ch. 28 (`Fig. 28.24`) | Two-metal-ion nucleotidyl transfer, minor-groove shape ruler, energetic rationale for $5'\to 3'$ synthesis, **trombone replisome** (`DnaB` helicase + $\beta_2$ sliding clamp) |
| **Lodish H., Berk A., Kaiser C. A., et al.** *Molecular Cell Biology* | 9th Ed. (W. H. Freeman, 2021) | Ch. 5 (`5.1–5.3`, `5.7`; `Figs. 5-10, 5-11`) | Double-helix geometry, palm/fingers/thumb **`Pol` $\leftrightarrow$ `Exo` proofreading**, leading vs. lagging **Okazaki fragment** synthesis, viral genetic parasites |
| **Brown T. A.** *Genomes* | 5th Ed. (CRC Press, 2023) | Ch. 7 (`Fig. 7.15`), Ch. 8 (`Figs. 8.6, 8.8`), Ch. 9, Ch. 15, Ch. 18 | Comparative eukaryotic vs. prokaryotic genome anatomy, coding density &amp; transposable repeats, circular *E. coli* K-12 chromosome map, plasmids &amp; pan-genomes |
| **Snyder L., Peters J. E., Henkin T. M., Champness W.** *Molecular Genetics of Bacteria* | 4th Ed. (ASM Press, 2013) | Ch. 1, Ch. 4, Ch. 11 | Bacterial circular chromosomes &amp; *oriC* replication, supercoiling, plasmids &amp; antibiotic resistance elements (`MRSA`), `Dam`/`Dcm` methylation, prokaryotic diversity across our 6 Practice 1 bacteria |
| **Flint J., Racaniello V. R., Rall G. F., Skalka A. M., Enquist L. W.** *Principles of Virology* | 4th Ed. (ASM Press, 2015) | Ch. 1 (`Fig. 1.11`), Ch. 3, Ch. 6, Ch. 7 (`Fig. 7.11`) | **Baltimore viral genome classification**, `+ssRNA` vs. `-ssRNA` replication by `RdRp` &amp; quasispecies error diversity, **Reverse Transcriptase** (`Pol` + `RNase H`) mechanism |
| **Rybicki E. P.** *Cann's Principles of Molecular Virology* | 7th Ed. (Academic Press, 2023) | Ch. 4, Ch. 8 | Modern viral genome replication schematics, filovirus (**Ebola**) &amp; coronavirus (**SARS-CoV-2**, `nsp14 ExoN` proofreading) biology bridging directly to Practice 1 outbreak samples |
:::

<!-- Read-only source library manifest (/data/BooksSorting/ — NEVER modify source files; copy/extract figures into lecture_01_the_molecular_blueprint/images/):
1. Хімія/Біохімія/Nelson D., Cox M., Lehninger principles of biochemistry, Ed.8.pdf
2. Хімія/Біохімія/Berg J., Tymoczko J., Gatto G., Stryer L., Biochemistry.pdf
3. Біологія/Молекулярна біологія/Lodish H., Berk A., Kaiser C., Krieger M., Bretscher A., Ploegh H., Martin K., Yaffe M., Amon A., Molecular Cell Biology.pdf
4. Біологія/Генетика/Brown T., Genomes.pdf
5. Біологія/Генетика/Snyder L., Peters J., Henkin T., Champness W., Molecular Genetics of Bacteria.pdf
6. Біологія/Вірусологія/Flint J., Racaniello V., Rall G., Skalka A., Enquist L., Principles of virology.pdf
7. Біологія/Вірусологія/Rybicki E., Cann's Principles of Molecular Virology.pdf
-->
