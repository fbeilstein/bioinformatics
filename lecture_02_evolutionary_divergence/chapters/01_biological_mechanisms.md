:::titlepage
[[top]]
Part 1

[[title]]
Biological Mechanisms

[[subcaption]]
Mutation Chemistry · Replication Slippage · Repeats &amp; Chromatin · Selection &amp; Neutral Theory · Orthology · Molecular Clock
:::

---
# Curriculum & Biological-to-Digital Roadmap

Every experimental pipeline in Part 2 (`Hi-C`, `Optical Mapping`, `Polishing`, `Iso-Seq`, `LC-MS/MS`, `Radiometric Dating`) and every comparative algorithm in Parts 3–4 (`Gotoh DP`, `BLOSUM62`, `Poisson / JC69`, `Neighbor-Joining`, `Molecular Clock`) models a **concrete chemical, physical, or evolutionary mechanism**:

:::matrix { .cards cols="1fr 1fr" gap="22px" margin-top: 8px; }
[[0,0]]{ .blue }
### 1. Spontaneous Point Mutations &amp; `Ti/Tv` Bias
- **Tautomeric shifts** (keto $\rightleftharpoons$ enol of `G`/`T`; amino $\rightleftharpoons$ imino of `A`/`C`) produce non-canonical mispairs (`G*–T`, `A*–C`) during replication.
- **Spontaneous DNA chemistry**: hydrolytic deamination ($\ce{C -> U}$ and `CpG` methylation-driven $5\text{-methyl-}\ce{C -> T}$), depurination ($N$-$\beta$-glycosidic cleavage), and oxidative guanine damage (`8-oxoG` $\implies$ $\ce{G -> T}$).
- **Transition (`Pu↔Pu`, `Py↔Py`) vs. Transversion (`Pu↔Py`) bias** (`Ti/Tv ≈ 2:1`): double-helix steric compatibility plus `CpG` deamination.
- *Bridge to Parts 2–4*: motivates `K2P` / `JC69` multiple-hits models, back-mutation saturation at $p \to 0.75$ in 4-letter DNA, and DNA mismatch scoring.

[[0,1]]{ .orange }
### 2. Replication Slippage, Indels &amp; Frameshifts
- **Strand-slippage mutagenesis**: polymerase dissociation and misaligned re-annealing across tandem/homopolymer tracts creates **multi-base indels in a single physical event** (e.g., cystic fibrosis **CFTR $\Delta\text{F508}$**, `c.1521_1523delCTT`).
- **Triplet code &amp; frameshift catastrophism**: non-$3n$ indels scramble every downstream codon and introduce premature `STOP` codons, whereas $3n$ indels preserve reading frame.
- *Bridge to Parts 2–4*: justifies **Gotoh affine gap penalties** (`open = -10 ≫ extend = -1`) and Part 2's **`QV50` hybrid polishing requirement** ($P_{\text{intact}} = (1 - e_{\text{indel}})^L$) to keep translated orthologs frameshift-free.
:::

---
# Curriculum (Continued): Genomes, Selection, Homology & Clock

:::matrix { .cards cols="1fr 1fr" gap="20px" margin-top: 8px; }
[[0,0]]{ .purple }
### 3. Eukaryotic Genes, Repeats &amp; Chromatin Physics
- **Gene anatomy**: long introns ($10\text{–}100\times$ exons), `GT–AG` splicing, conserved `CDS`, and variable poorly conserved `5'`/`3'` UTRs *(Pol II kinetics &amp; splicing regulation follow in Lecture 4)*.
- **Repetitive DNA (`~50%` of vertebrate genomes)**: `Alu` SINEs (`~300 bp`), `LINE-1` (`~6 kb`), ERVs, segmental duplications, and centromeric satellites.
- **DNA/Chromatin biophysics**: chromosome territories, fractal-globule contact decay ($P_{\text{contact}}(s) \propto s^{-1}$), and dsDNA persistence length ($\ell_p \approx 50\text{ nm}$).
- *Bridge to Parts 2–4*: short-read repeat collapse (`L > R`, `N50`, `T2T`), **Hi-C** scaffolding, **`45 nm` Bionano nanochannels**, and **local Smith–Waterman** on mRNAs (`NM_`/`XM_`).

[[0,1]]{ .green }
### 4. Genetic Code, Amino-Acid Chemistry &amp; Selection
- **Synonymous (3rd-codon wobble) vs. Non-synonymous** substitutions: why silent DNA sites saturate past `~100 MYA` while 20-letter proteins stay readable past `400+ MYA`.
- **Amino-acid physicochemical classes** (hydrophobic, polar, charged, aromatic, `Cys` disulfides; *3D folding physics follows in Lecture 7*): conservative vs. radical swaps (`L↔I` vs. `W↔G`, rare `W`/`C` anchors).
- **Selection &amp; Neutral Theory ($d_N/d_S = \omega$)**: purifying ($\omega < 1$), neutral ($\omega \approx 1$, Kimura's $k = \mu$), and positive ($\omega > 1$) selection; among-site rate heterogeneity ($\Gamma$ model).
- *Bridge to Parts 2–4*: **BLOSUM62 / PAM** log-odds blocks, protein vs. DNA saturation, and varying clock slopes.

[[1,0]]{ .blue }
### 5. Homology, Orthology &amp; Three Benchmark Proteins
- **Orthologs (speciation) vs. Paralogs (gene duplication)**: vertebrate $\alpha$-globin (`HBA1`) vs. $\beta$-globin (`HBB`, duplicated `~450 MYA`), plus `BUSCO` universal single-copy orthologs.
- **Practice 2's 3-speed functional constraint hierarchy**:
  - **Cytochrome c (`CYCS`)**: mitochondrial respiratory electron carrier — extreme constraint (**slowest**).
  - **Haemoglobin $\alpha$ (`HBA1`)**: erythrocyte $\ce{O2}$ tetramer — heme pocket fixed, surface tolerant (**medium**).
  - **Fibrinogen $\alpha$ (`FGA`)**: cleaved &amp; discarded fibrinopeptide — weak constraint (**fastest**, strongest saturation!).
- *Bridge to Parts 2–4*: `RefSeq`/`Swiss-Prot`/`Ensembl Compara` orthology curation, MS/MS cleavage verification, and Homework Tasks 1–5.

[[1,1]]{ .orange }
### 6. Molecular Clock, Vertebrates &amp; Geochronology
- **Zuckerkandl–Pauling / Kimura clock ($d = 2rt$)**: per-lineage rate $r = f_0 \mu$ scales with neutral site fraction $f_0$.
- **Vertebrate divergence framework (Practice 2 taxa)**: jawless **sea lamprey** (*Petromyzon marinus*, `~563–600 MYA` outgroup) $\to$ ray-finned fish (*Danio*) $\to$ Devonian tetrapod transition (***Tiktaalik***, `~375 MYA`) $\to$ amphibians, birds, marsupials, placental mammals, primates.
- **Clock overdispersion &amp; fossil physics**: generation-time effect (fast rodents breaking ultrametric UPGMA $\implies$ **Neighbor-Joining**!), episodic selection, radiometric decay ($\ce{^{238}U -> ^{206}Pb}$, $\ce{^{40}K -> ^{40}Ar}$, $D/P = e^{\lambda t}-1$), and ghost-lineage minimum bounds.
:::

---
# Reference Textbooks & Source Material

Conceptual explanations and textbook illustrations in Part 1 are drawn from the following standard university references:

:::matrix { cols="1fr" margin-top: 6px; }
[[0,0]]{ .dense }
| Reference Textbook | Edition / Publisher | Core Chapters Used | Topics & Visuals Supplied to Part 1 |
| :--- | :--- | :--- | :--- |
| **Futuyma D. J., Kirkpatrick M.** *Evolution* | 4th Ed. (Sinauer Associates, 2017) | Ch. 2, 4, 7, 14, 16, 17 | Kimura neutral theory ($k=\mu$), $d_N/d_S$ selection regimes, molecular clocks &amp; rate variation, orthologs/paralogs &amp; globin duplication, replication slippage, outgroup phylogeny, radiometric dating &amp; *Tiktaalik* vertebrate history |
| **Brown T. A.** *Genomes* | 5th Ed. (CRC Press, 2023) | Ch. 7 (`7.1–7.3`), Ch. 17 (`17.1–17.2`), Ch. 18 (`18.1–18.4`) | Chemical mutagenesis (tautomeric shifts, deamination, depurination, oxidative damage), `Ti/Tv` bias, strand-slippage indels, eukaryotic genome repeat classes (`Alu`, `LINE-1`, satellites), genome evolution |
| **Strachan T., Read A.** *Human Molecular Genetics* | 5th Ed. (CRC Press / Garland Science, 2019) | Ch. 9, Ch. 11, Ch. 13 | Vertebrate exon/intron/`5'`–`3'` UTR organization, repetitive DNA landscape (`Alu`, `LINE-1`, segmental duplications, centromeres), `CpG` methylation-driven $5\text{-methyl-}\ce{C -> T}$ hypermutability, **CFTR $\Delta\text{F508}$** slippage vs. frameshifts, comparative genomics |
| **Berg J. M., Tymoczko J. L., Gatto G. J., Stryer L.** *Biochemistry* | 8th Ed. (W. H. Freeman, 2015) | Ch. 6, Ch. 7, Ch. 10, Ch. 18, Ch. 28 | Ortholog vs. paralog protein evolution, globin superfamily &amp; **sea lamprey (*Petromyzon*)** phylogeny, biochemical basis of `BLOSUM62`, hemoglobin (`HBA1`) structure, thrombin cleavage of **fibrinopeptides (`FGA`)**, cytochrome c |
| **Voet D., Voet J. G.** *Biochemistry* | 4th Ed. (John Wiley &amp; Sons, 2011) | Ch. 7 (`7-3`), Ch. 10, Ch. 30 | Classic Dickerson / Zuckerkandl–Pauling **3-protein molecular clock comparison** (**cytochrome c** vs. **hemoglobin** vs. **fibrinopeptides**), vertebrate cytochrome c phylogeny with lamprey, hemoglobin constraints |
| **Nelson D. L., Cox M. M., Hoskins A. A.** *Lehninger Principles of Biochemistry* | 8th Ed. (W. H. Freeman, 2021) | Ch. 3 (`3.1`, `3.4`), Ch. 5 (`5.1`), Ch. 8 (`8.3`), Ch. 19 (`19.1`), Ch. 25 (`25.2`), Ch. 26 (`26.2`) | Nucleic-acid damage &amp; repair chemistry, 20 amino-acid side-chain classes, mitochondrial **cytochrome c (`CYCS`)** electron transport, **hemoglobin** $\ce{O2}$ transport, pre-mRNA `GT–AG` splicing |
| **Phillips R., Kondev J., Theriot J., Garcia H.** *Physical Biology of the Cell* | 2nd Ed. (Garland Science, 2013) | Ch. 8, Ch. 21 | Polymer biophysics of dsDNA stiffness (**persistence length $\ell_p \approx 50\text{ nm}$** for `45 nm` Bionano nanochannels), chromatin polymer scaling ($P_{\text{contact}}(s) \propto s^{-1}$ for **Hi-C**), quantitative sequence evolution |
:::

<!-- Read-only source library manifest (/data/BooksSorting/ — NEVER modify source files; copy/extract figures into lecture_02_evolutionary_divergence/images/):
1. Біологія/Еволюція/Futuyma D., Kirkpatrick M., Evolution.pdf
2. Біологія/Генетика/Brown T., Genomes.pdf
3. Біологія/Генетика/Strachan T., Read A., Human Molecular Genetics.pdf
4. Хімія/Біохімія/Berg J., Tymoczko J., Gatto G., Stryer L., Biochemistry.pdf
5. Хімія/Біохімія/Voet D., Voet J., Biochemistry.pdf
6. Хімія/Біохімія/Nelson D., Cox M., Lehninger principles of biochemistry, Ed.8.pdf
7. Біологія/Системна біологія/Phillips R., Kondev J., Theriot J., Garcia H., Physical Biology of the Cell.pdf
-->
