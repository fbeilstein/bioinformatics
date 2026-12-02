:::titlepage
[[top]]
Part 1

[[title]]
Biological Mechanisms

[[subcaption]]
DNA & RNA Chemistry · Base Pairing & $T_m$ · Replication Fidelity · Genome Architecture · Microbial ANI
:::

---
# Curriculum & Biological-to-Digital Roadmap

Every instrument mechanism in Part 2 (`Sanger`, `Illumina SBS`, `Nanopore`, `PacBio HiFi`) and every algorithm in Parts 3–4 (`fastp`, canonical $k$-mers, `mash`) is dictated by the **chemistry, enzymology, and genome biology of nucleic acids**:

:::matrix { .cards cols="1fr 1fr" gap="22px" margin-top: 8px; }
[[0,0]]{ .blue }
### 1. Nucleotide Chemistry & Backbone Stability
- Deoxyribose ($1'\text{–}5'$ carbon numbering), purines (`A, G`) vs. pyrimidines (`C, T, U`), nucleoside triphosphates ($\alpha,\beta,\gamma$-phosphates), and $3'\text{–}5'$ phosphodiester polarity ($5'\text{-}\ce{PO4^{2-}} \to 3'\text{-}\ce{OH}$).
- **DNA vs. RNA stability**: lack of $2'\text{-}\ce{OH}$ prevents intramolecular alkaline hydrolysis; thymine (`5`-methyluracil) exposes spontaneous cytosine deamination ($\ce{C -> U}$).
- *Bridge to Parts 2–4*: the free $3'\text{-}\ce{OH}$ nucleophile is the target blocked by Sanger `2',3'-ddNTP`s and Illumina reversible terminators; cleaved $\ce{PP_i}$ releases PacBio dyes; backbone stability permits shotgun shearing.

[[0,1]]{ .green }
### 2. Double Helix, Base Pairing & Thermal Melting
- Antiparallel strands, Watson–Crick H-bonds (`A=T` vs. `G≡C`), $\pi\text{–}\pi$ base stacking, and B-DNA helical geometry (major/minor grooves, `~10.5 bp/turn`).
- Reversible denaturation/annealing: melting temperature $T_m$ vs. `GC%`, UV hyperchromicity, and native base modifications (`5mC`, `6mA` methylation).
- *Bridge to Parts 2–4*: antiparallel dsDNA symmetry $\implies$ 50/50 strand sampling $\implies$ **canonical $k$-mers**; $T_m$/`GC%` drives primer annealing, bridge amplification, and PCR GC bias (`fastp`); native `5mC`/`6mA` perturb Nanopore ionic current.
:::

---
# Curriculum (Continued): Enzymology, Genomes & Species

:::matrix { .cards cols="1fr 1fr" gap="22px" margin-top: 8px; }
[[0,0]]{ .orange }
### 3. DNA Polymerase Catalysis & Replication Fidelity
- Template-directed $5'\to 3'$ synthesis onto a mandatory primer $3'\text{-}\ce{OH}$ via two-metal-ion ($\ce{Mg^{2+}}$) catalysis and irreversible $\ce{PP_i}$ hydrolysis.
- **Why strictly $5'\to 3'$?** Energetic requirement for $3'\to 5'$ exonuclease proofreading.
- Replisome mechanics (helicase, primase, leading vs. lagging Okazaki fragments, sliding-clamp processivity) and multi-layer fidelity ($\sim 10^{-9}\text{–}10^{-10}/\text{bp}$).
- *Bridge to Parts 2–4*: sequencing primers, Nanopore helicase ratchets, PacBio processive circular passes, and why sequencer errors ($10^{-3}\text{–}10^{-2}$) require Phred QC & `mash -m 2`.

[[0,1]]{ .purple }
### 4. Viral RNA Genomes & Reverse Transcription
- Baltimore viral genome classes: `+ssRNA` (**SARS-CoV-2**, `~30 kb`) vs. `-ssRNA` (**Ebola virus**, `~19 kb`).
- Viral `RdRp` error rates ($\sim 10^{-4}\text{–}10^{-5}/\text{nt}$) vs. coronavirus `ExoN` proofreading, and **reverse transcription** ($\text{RNA} \to \text{ds-cDNA}$).
- *Bridge to Parts 2–4*: explains why Practice 1's viral RNA pathogens require reverse transcription prior to sequencing and shorter $k$-mers (`k = 11–15`).

[[1,0]]{ .blue }
### 5. Genome Architecture Across the Tree of Life
- Genome size $G$ across 5+ orders of magnitude: RNA viruses (`~10–30 kb`), bacteria (`~1.5–7 Mb`, circular chromosomes + plasmids), eukaryotes (`~3 Gb`, repeat-rich).
- Real compositional structure: `GC%` range (*S. aureus* `33%` to *P. aeruginosa* `66%`), homopolymers, repeats, and plasmids/resistance cassettes (MRSA).
- *Bridge to Parts 2–4*: Lander–Waterman depth ($C = NL/G$), Goldilocks $k$-mer bounds, `mash` $\hat{G}$ contamination checks, Nanopore homopolymer indels, and unequal-size plasmid/phage containment ($|A| \ll |B|$).

[[1,1]]{ .green }
### 6. Sequence Divergence & Microbial Species (`ANI`)
- Point-substitution divergence across bacterial lineages and **Average Nucleotide Identity (ANI)** *(mutational spectra & molecular clocks follow in Lecture 2)*.
- Why $\text{ANI} \ge 95\\%$ ($\text{Mash } D \lesssim 0.05$) defines the bacterial species boundary (*E. coli* strains vs. *Salmonella enterica*, `~91%` ANI), anchoring all **8 Practice 1 organisms** (6 Gram± bacteria + 2 RNA viruses).
:::

---
# Reference Textbooks & Source Material

Conceptual explanations and textbook illustrations in Part 1 are drawn from the following standard university references:

:::matrix { cols="1fr" margin-top: 6px; }
[[0,0]]{ .dense }
| Reference Textbook | Edition / Publisher | Core Chapters Used | Topics & Visuals Supplied to Part 1 |
| :--- | :--- | :--- | :--- |
| **Nelson D. L., Cox M. M., Hoskins A. A.** *Lehninger Principles of Biochemistry* | 8th Ed. (W. H. Freeman, 2021) | Ch. 8, Ch. 24, Ch. 25 | Nucleotide structure, phosphodiester polarity, RNA $2'\text{-}\ce{OH}$ hydrolysis vs. DNA stability, Watson–Crick H-bonding & stacking, $T_m$/`GC%` denaturation, base methylation (`5mC`/`6mA`), DNA replication & repair |
| **Berg J. M., Tymoczko J. L., Gatto G. J., Stryer L.** *Biochemistry* | 8th Ed. (W. H. Freeman, 2015) | Ch. 4, Ch. 28 | Two-metal-ion ($\ce{Mg^{2+}}$) nucleotidyl-transfer mechanism, palm/fingers/thumb DNA polymerase active site, $3'\text{-}\ce{OH}$ attack & $\ce{PP_i}$ release, energetic rationale for $5'\to 3'$ synthesis |
| **Lodish H., Berk A., Kaiser C. A., et al.** *Molecular Cell Biology* | 9th Ed. (W. H. Freeman, 2021) | Ch. 5 (`5.1–5.3`, `5.7`) | Double-helix geometry, replication fork mechanics (helicase, primase, leading/lagging Okazaki synthesis, sliding clamp, ligase), replication fidelity, viral genetic parasites |
| **Brown T. A.** *Genomes* | 5th Ed. (CRC Press, 2023) | Ch. 7, Ch. 8, Ch. 9, Ch. 15, Ch. 18 | Comparative genome anatomy (viruses, prokaryotes, eukaryotes), genome size $G$ scaling, gene density, repetitive DNA & homopolymers, mobile elements, genome replication & evolution |
| **Snyder L., Peters J. E., Henkin T. M., Champness W.** *Molecular Genetics of Bacteria* | 4th Ed. (ASM Press, 2013) | Ch. 1, Ch. 4, Ch. 11 | Bacterial circular chromosomes & *oriC* replication, supercoiling, plasmids & antibiotic resistance elements (MRSA), Dam/Dcm methylation, prokaryotic diversity across our 6 Practice 1 bacteria |
| **Flint J., Racaniello V. R., Rall G. F., Skalka A. M., Enquist L. W.** *Principles of Virology* | 4th Ed. (ASM Press, 2015) | Ch. 3, Ch. 6, Ch. 7 | Baltimore viral genome classification, `+ssRNA` vs. `-ssRNA` replication by `RdRp` & error diversity, mechanism of reverse transcription ($\text{RNA} \to \text{ds-cDNA}$) |
| **Rybicki E. P.** *Cann's Principles of Molecular Virology* | 7th Ed. (Academic Press, 2023) | Ch. 4, Ch. 8 | Modern viral genome replication schematics, filovirus (**Ebola**) & coronavirus (**SARS-CoV-2**, `ExoN` proofreading) biology bridging directly to Practice 1 outbreak samples |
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
