:::titlepage
[[top]]
Part 1

[[title]]
Biological Mechanisms

[[subcaption]]
Cellular RNA Budget &amp; Chemistry · Pol II &amp; TF Kinetics · Splicing &amp; Poly(A) · mRNA Turnover · Biological Variance · Yeast Heat Shock
:::

---
# Curriculum & Biological-to-Digital Roadmap

Every wet-lab safeguard in Part 2 (`Poly-A / rRNA Depletion`, `RIN`, $\ce{Mg^{2+}}$ fragmentation, `dUTP/UNG`, `ERCC`, `Replicates > Depth`) and every statistical model in Parts 3–4 (`kallisto EM`, `Median-of-Ratios`, `Negative Binomial GLM`, `EB Shrinkage`) reflects the **biochemistry, kinetics, and stochastic physics of gene expression**:

:::matrix { .cards cols="1fr 1fr" gap="22px" margin-top: 8px; }
[[0,0]]{ .purple }
### 1. Cellular RNA Classes, Mass Budget &amp; Chemistry
- **Eukaryotic RNA Polymerases &amp; mass proportions**: Pol I (`28S`/`18S`/`5.8S`) + Pol III (`5S`, tRNAs) dominate **`80–85%` rRNA** and **`10–15%` tRNA**, leaving only **`1–5%` Pol II mRNA**; non-poly(A) exceptions (prokaryotes, histones, circRNAs, nascent introns) and **`20–30%` overlapping antisense transcription**.
- **Ribonucleotide chemical lability**: nucleophilic $2'\text{-}\ce{OH}$ intramolecular transesterification via $2',3'$-cyclic phosphate — accelerated by **divalent cations ($\ce{Mg^{2+}}$, $\ce{Zn^{2+}}$ at $94^\circ\text{C}$)** and ubiquitous heat-stable **RNases**.
- *Bridge to Parts 2–4*: answers Homework Q2 (**why Poly-A selection / rRNA depletion is mandatory**), explains `RIN` `28S:18S` degradation &amp; 3' bias, $\ce{Mg^{2+}}$ fragmentation $\to$ `eff_length`, and `dUTP`/`UNG` strandedness (`--rf-stranded`).

[[0,1]]{ .blue }
### 2. Pol II Transcription &amp; Promoter Initiation Kinetics
- **Core promoter &amp; Pre-Initiation Complex (PIC)**: `TATA`/`Inr`, general TFs (`TFIID/TBP`, `TFIIB–H`), **Mediator**, and **Pol II CTD** phosphorylation (`Ser5-P` initiation/capping $\to$ `Ser2-P` elongation/splicing/polyadenylation).
- **TF recruitment &amp; promoter kinetics**: activators/repressors at yeast `UAS` / enhancers, chromatin opening, metazoan pause-release, and thermodynamic/Hill occupancy driving initiation rates $k_{\text{syn}}([\text{TF}])$ across **$10^5\times$ dynamic range**.
- **Global amplifiers (e.g., oncogenic *MYC*)**: boosting Pol II output across `>70%` of expressed genes simultaneously.
- *Bridge to Parts 2–4*: `YIL100W` (`5` reads) vs. `SSA1` (`310k` reads), why global shifts break Median-of-Ratios (**ERCC spike-ins**), and yeast `Hsf1`/`Msn2/4` induction.
:::

---
# Curriculum (Continued): Processing, Turnover, Variance & Yeast Stress

:::matrix { .cards cols="1fr 1fr" gap="20px" margin-top: 8px; }
[[0,0]]{ .green }
### 3. Capping, Alternative Splicing &amp; Polyadenylation
- **Co-transcriptional maturation**: 5' `m7G` cap (exonuclease shield; PacBio Iso-Seq template switching), `U1–U6` spliceosome two-step transesterification (`5' GU`, branch `A`, `3' AG`), and 3' cleavage/`AAUAAA` polyadenylation (`50–250 nt` poly-A tail).
- **Alternative splicing &amp; epitranscriptomics**: exon skipping, alternative 5'/3' sites, intron retention (`SR`/`hnRNP` regulation); native RNA modifications (`m6A`, pseudouridine `Ψ`).
- **Yeast vs. Human contrast**: *S. cerevisiae* is intron-poor (`~5%` of genes, **`1 transcript ≈ 1 gene`**) vs. human (`~4+` isoforms/gene).
- *Bridge to Parts 2–4*: Oligo(dT) capture, `kallisto` colored dBG &amp; equivalence-class EM (`{T1, T2}`), `tx2gene`, and Part 2's **Iso-Seq / ONT Direct RNA**.

[[0,1]]{ .orange }
### 4. mRNA Turnover Kinetics &amp; Steady-State Abundance
- **Birth–death mass-action kinetics**:
  $$\frac{dm}{dt} = k_{\text{syn}} - \gamma m \implies m_{\text{ss}} = \frac{k_{\text{syn}}}{\gamma}, \qquad t_{1/2} = \frac{\ln 2}{\gamma}$$
- **Critical interpretation rule**: bulk RNA-seq measures **steady-state abundance** ($k_{\text{syn}}/\gamma$), not transcription rate alone — and **response speed** to an acute 20-min stress is set by the decay rate $\gamma$ ($t_{1/2} \sim 5\text{–}20\text{ min}$ in yeast)!
- **Decay machinery**: `CCR4–NOT` deadenylation $\to$ `Dcp1/2` decapping $\to$ $5'\to 3'$ `Xrn1` vs. $3'\to 5'$ **exosome** decay, 3' UTR `ARE` elements, and `22 nt` `miRNA`/`RISC` silencing.
- *Bridge to Parts 2–4*: rapid `20 min` clearance of ribosomal mRNAs in `GSE135568` and SPRI `< 200 bp` miRNA blind spot.

[[1,0]]{ .purple }
### 5. Stochastic Expression: Biological vs. Technical Variance
- **Intrinsic vs. Extrinsic noise**: stochastic two-state promoter switching ($k_{\text{on}}/k_{\text{off}}$ bursting — *expanded in Lecture 5*) vs. culture-to-culture extrinsic fluctuations (growth phase, Pol II/ribosome pool, temperature micro-gradients).
- **Origin of Quadratic Overdispersion ($\operatorname{Var} = \mu + \alpha\mu^2$)**: multiplicative biological rate variation ($\Lambda_{ij} = \mu_{ij}\eta_{ij}$, $\operatorname{Var}(\eta)=\alpha$) compounded with Poisson sequencing shot noise ($\operatorname{Var} = \mu$) yields the **Gamma–Poisson / Negative Binomial** law ($\operatorname{CV}^2 = 1/\mu + \alpha$).
- *Bridge to Parts 2–4*: answers Homework Task 5 Q5, explains `88%` overdispersed yeast genes (`α ≈ 0.014` $\implies$ `12%` CV), and proves why **biological replicates beat deeper sequencing**.

[[1,1]]{ .blue }
### 6. Case Study: *S. cerevisiae* Heat Shock (`GSE135568`)
- **Compact model eukaryote**: `12 Mb`, 16 chromosomes (`A–P`), systematic ORF names (`YLL026W` = Chr XII, Left arm, ORF 26, Watson strand), `~38%` GC, `7,126` ORFs.
- **Thermal proteostasis crisis (`39 °C`, `20 min`)**: heat unfolds proteins exposing hydrophobic cores $\implies$ lethal aggregation.
- **Dual Environmental Stress Response (ESR)**:
  - **`Hsf1` (`HSE`) &amp; `Msn2/4` (`STRE`) induction**: `HSP12` (`560×`), `HSP26` (`~175×`), `SSA4` (`89×`), `HSP104` (`11×` AAA+ disaggregase), `HSP82` (Hsp90), `SSA1` (`6×` to `310k` reads!).
  - **Growth shutdown**: rapid repression of ribosomal protein/biogenesis (`RP`/`RiBi`) &amp; amino-acid (`LEU1`) transcripts to save ATP.
- *Bridge to Parts 2–4*: positive controls (`HSP104`, `SSA1`), `HS_1` compositional size-factor reversal, and natural `SSA1` coordinate collisions (**no `markdup`**!).
:::

---
# Reference Textbooks & Source Material

Conceptual explanations and textbook illustrations in Part 1 are drawn from the following standard university references:

:::matrix { cols="1fr" margin-top: 6px; }
[[0,0]]{ .dense }
| Reference Textbook | Edition / Publisher | Core Chapters Used | Topics & Visuals Supplied to Part 1 |
| :--- | :--- | :--- | :--- |
| **Lodish H., Berk A., Kaiser C. A., et al.** *Molecular Cell Biology* | 9th Ed. (W. H. Freeman, 2021) | Ch. 3, Ch. 8 (`8.1–8.5`, `8.7`), Ch. 9 (`9.1–9.2`, `9.4–9.5`) | Pol I/II/III promoters &amp; PIC/Mediator, TF activation &amp; pause-release, 5' capping, spliceosome &amp; alternative splicing, 3' polyadenylation, cytoplasmic mRNA turnover (`CCR4–NOT`, `Xrn1`, exosome, `miRNAs`), `Hsp70`/`Hsp90` chaperones |
| **Nelson D. L., Cox M. M., Hoskins A. A.** *Lehninger Principles of Biochemistry* | 8th Ed. (W. H. Freeman, 2021) | Ch. 4 (`4.4`), Ch. 8 (`8.3`), Ch. 26, Ch. 28 | RNA $2'\text{-}\ce{OH}$ intramolecular hydrolysis ($\ce{Mg^{2+}}$ &amp; RNase catalysis), Pol II CTD &amp; spliceosome chemistry, `RNase H` &amp; reverse transcriptase biochemistry, **`HSF1`** heat-shock regulation, protein folding &amp; `Hsp70`/`Hsp90` proteostasis |
| **Brown T. A.** *Genomes* | 5th Ed. (CRC Press, 2023) | Ch. 12 (`12.1–12.6`) | Cellular transcriptome mass budget (rRNA/tRNA/mRNA/lncRNA), transcriptomics overview, RNA synthesis, impact of alternative splicing (yeast vs. human), epitranscriptomic RNA modifications (`m6A`, `Ψ`), transcriptome degradation |
| **Cooper G. M.** *The Cell: A Molecular Approach* | 8th Ed. (Sinauer Associates / Oxford, 2019) | Ch. 8 (`8.2–8.3`), Ch. 9 (`9.2–9.3`) | Eukaryotic RNA polymerases &amp; GTF assembly, yeast `UAS` &amp; chromatin opening by TFs, co-transcriptional RNA processing, exon/intron splicing, mRNA stability &amp; turnover |
| **Phillips R., Kondev J., Theriot J., Garcia H.** *Physical Biology of the Cell* | 2nd Ed. (Garland Science, 2013) | Ch. 19 (`19.2–19.3`) | Statistical-mechanical &amp; kinetic models of TF promoter occupancy, RNA polymerase initiation dynamics, and **mRNA count distributions** (Poisson shot noise vs. super-Poisson / Negative-Binomial transcriptional variance) |
| **Alon U.** *An Introduction to Systems Biology: Design Principles of Biological Circuits* | 2nd Ed. (CRC Press, 2020) | Ch. 1 (`1.4`), Appendix D (`D.2`) | Mass-action mRNA birth–death ODE ($\dot{m} = k_{\text{syn}} - \gamma m$, steady state &amp; response timescale $t_{1/2} = \ln 2/\gamma$), Hill promoter kinetics, and **intrinsic vs. extrinsic biological noise** |
:::

<!-- Read-only source library manifest (/data/BooksSorting/ — NEVER modify source files; copy/extract figures into lecture_04_transcribing_the_message/images/):
1. Біологія/Молекулярна біологія/Lodish H., Berk A., Kaiser C., Krieger M., Bretscher A., Ploegh H., Martin K., Yaffe M., Amon A., Molecular Cell Biology.pdf
2. Хімія/Біохімія/Nelson D., Cox M., Lehninger principles of biochemistry, Ed.8.pdf
3. Біологія/Генетика/Brown T., Genomes.pdf
4. Біологія/Молекулярна біологія/Cooper G., The Cell. A Molecular Approach.pdf
5. Біологія/Системна біологія/Phillips R., Kondev J., Theriot J., Garcia H., Physical Biology of the Cell.pdf
6. Біологія/Системна біологія/Alon U., An Introduction to Systems Biology. Design Principles of Biological Circuits.pdf
-->
