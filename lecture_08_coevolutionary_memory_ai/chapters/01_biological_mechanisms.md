:::titlepage
[[top]]
Part 1

[[title]]
Biological Mechanisms

[[subcaption]]
Thermodynamic Folding Cliffs &amp; Global Epistasis · 3D Compensatory Co-Evolution · Purifying Selection &amp; Boltzmann Ensembles · `avGFP`, `GB1` &amp; `BRCA1` · Mutagenesis &amp; Display Biology · Microbial Metagenomes
:::

---
# Curriculum &amp; Biological-to-Digital Roadmap

Every experimental engine in Part 2 (`epPCR`, `NNK`, silicon oligo pools, `PacBio HiFi` barcoding, `FACS-seq`, `Phage`/`Yeast Display`, `Mega-Scale` proteolysis, `BRCA1 SGE`, `MGnify`/`UniRef50`) and every protein-AI algorithm in Parts 3–4 (`Potts J_{ij}`, `RoPE`, `Multi-Head Self-Attention`, `MLM` + `APC`, zero-shot log-odds, `ESMFold`) decodes **evolutionary genetics, folding thermodynamics, and molecular biology**:

:::matrix { .cards cols="1fr 1fr" gap="22px" margin-top: 8px; }
[[0,0]]{ .purple }
### 1. Marginal Stability, Folding Cliffs &amp; Global Epistasis
- **Marginal stability of natural folds ($\Delta G_{\text{wt}} \approx -2\text{ to }-10\text{ kcal/mol}$)**: purifying selection stops rewarding excess stability once `~95–99%` of chains fold properly, leaving most enzymes only a few H-bonds above unfolding.
- **Two-state Boltzmann sigmoid ($f(\Delta G) = [1 + \exp(\Delta G / RT)]^{-1}$, $RT = 0.592\text{ kcal/mol}$)**: because typical missense substitutions add $\Delta\Delta G \approx +1\text{ to }+2\text{ kcal/mol}$, wild-type stability buffers single mutations on the bright plateau — yet stacking **two distant non-contacting hits ($\Delta\Delta G_{\text{int}} = 0$)** pushes $\Delta G > 0$ over the **cooperative unfolding cliff**, generating **global (nonspecific) epistasis** and bimodal bright/dark DMS distributions!
- *Bridge to Parts 2–4*: Sarkisyan `avGFP`'s bimodal cliff, why **Spearman rank $\rho$** beats Pearson $r$ on `ProteinGym`, and direct stability profiling (`VAMP-seq` proteasome clearance &amp; `Mega-Scale` proteolysis).

[[0,1]]{ .blue }
### 2. Specific 3D Epistasis &amp; Compensatory Co-Evolution
- **Direct spatial coupling ($d(C\beta_i, C\beta_j) < 8\text{ Å}$)**: inside tightly packed cores (e.g., Protein G `GB1` `1PGA` `Tyr3–Leu5–Phe30–Trp43–Val54`) or salt bridges, mutating site $i$ reshapes the steric/electrostatic microenvironment of touching partner $j$ ($\Delta\Delta G_{\text{int}} \ne 0$).
- **Compensatory mutations across geological time**: a lethal bulky clash (`Gly → Trp`) or broken charge pair is rescued over millions of years by a complementary swap (`Leu → Ala`) at its 3D neighbor — creating positive **reciprocal epistasis** invisible to column-independent PSSMs (Practice 8 Q4).
- **Direct vs. transitive correlations**: physical contacts ($1 \leftrightarrow 2$, $2 \leftrightarrow 3$) induce indirect correlations ($1 \cdots 3$) even when $1$ and $3$ never touch — motivating global **Potts $J_{ij}$** couplings, **`ESM-2` multi-head attention**, and **`APC`** denoising.
:::

---
# Curriculum (Continued): Selection, Model Proteins, Assays &amp; Metagenomes

:::matrix { .cards cols="1fr 1fr" gap="20px" margin-top: 8px; }
[[0,0]]{ .orange }
### 3. Purifying Selection, Conservation &amp; the Boltzmann Bridge
- **3.8 billion years of natural mutagenesis**: across trillions of organisms, purifying selection removes destabilizing and catalytically dead variants while tolerating neutral substitutions on solvent-exposed loops — sculpting a **sequence conservation landscape** (rigid cores &amp; active sites vs. tolerant loops).
- **Evolutionary likelihood $\leftrightarrow$ physical stability (Practice 8 Q2)**: under mutation–selection balance ($N_e s$ equilibrium), surviving sequences across homologs form an effective **Boltzmann ensemble** over folding free energy: $\log\bigl[P(\mathbf{x}^{\text{mut}}) / P(\mathbf{x}^{\text{wt}})\bigr] \propto -\Delta\Delta G_{\text{fold}}$.
- **Natural vs. engineered goals**: explains why zero-shot `ESM-2` excels at stability and clinical VUS triage yet needs experimental DMS (`DBTL`) for non-natural catalysis or drug binding.

[[0,1]]{ .green }
### 4. Hero Proteins &amp; Post-Translational Blind Spots (`avGFP`, `GB1`, `BRCA1`)
- **`avGFP` (`1EMA`, *Aequorea victoria*, 238 aa)**: rigid 11-strand $\beta$-barrel protecting an autocatalytic internal chromophore (`Arg96`/`Glu222`-assisted cyclization &amp; oxidation, plus `Met1` cleavage):
  $$\text{Ser65–Tyr66–Gly67} + \ce{O2} \xrightarrow{\text{Arg96, Glu222}} \text{CRO 66} + \ce{H2O} + \ce{H2O2}$$
  Explains why barrel-core hits extinguish fluorescence (`Sarkisyan DMS`) **and** why single-sequence `ESMFold` fails at `1EMA`'s cyclized core (Practice 8 Part 7!).
- **`GB1` (`1PGA`, 56 aa) &amp; clean folds (`1UBQ`, `1CRN`)**: `536,944` `GB1` doubles prove `< 8 Å` epistasis recovers 3D folds, while unmodified Ubiquitin &amp; Crambin fold cleanly in `ESMFold`.
- **Human `BRCA1` (`SGE` in haploid `HAP1`)**: endogenous locus essentiality detects **both** RING/BRCT misfolding and cryptic RNA splicing defects for clinical `ClinVar` VUS reclassification.

[[1,0]]{ .blue }
### 5. Genetic Code Skew, Mutagenesis &amp; Genotype–Phenotype Links
- **Combinatorial scale &amp; codon degeneracy**: $19L$ singles (`4,522` for `avGFP`) and $\binom{L}{2}\cdot 19^2$ (`>10⁷`) doubles crush one-by-one cloning; `NNN` (`64` codons) suffers `6:1` redundancy skew &amp; `4.7%` premature stops (`TAA`/`TAG`/`TGA`), halved by `NNK`/`NNS` (`3:1`, `3.1%`) and eliminated (`1:1`, `0%`) by silicon oligo synthesis.
- **Polymerase fidelity chemistry (`epPCR`)**: substituting **$\ce{Mn^{2+}}$** for catalytic **$\ce{Mg^{2+}}$** relaxes *Taq* polymerase geometry, creating Poisson mutation loads ($\lambda = 1.0 \implies 36.8\%$ singles max; $\lambda = 3.7 \implies 88.4\%$ multi-mutants for epistasis).
- **Physical genotype–phenotype coupling**: single-plasmid cells (`Growth`/`FACS-seq`), filamentous **phage coat fusions (`10¹⁰`)**, yeast wall display (`10⁸`), covalent cDNA-protein fusions (`Mega-Scale` trypsin/chymotrypsin), and `CRISPR-Cas9` HDR (`SGE`).

[[1,1]]{ .purple }
### 6. Microbial Dark Matter, Metagenomes &amp; Clade Redundancy
- **Unculturable biosphere (`> 99%` of Earth's microbes)**: environmental shotgun metagenomics (deep-sea hydrothermal vents, `Tara Oceans`, soil, gut microbiomes) harvests natural evolutionary diversity invisible to Petri dishes — driving the **`> 10,000×` sequence-to-structure gap** (`> 2.4B` sequences in `MGnify`/`BFD` vs. `~225k` PDB structures).
- **Phylogenetic tree skew &amp; redundancy**: historical databases heavily oversample clinical pathogens (*E. coli*, SARS-CoV-2) and model mammals; shared ancestry induces non-physical background correlations unless removed by **`50%` identity clustering (`UniRef50`, `~65M` clusters)** before `ESM-2` pretraining and **`APC`** during contact extraction.
:::

---
# Reference Textbooks &amp; Source Material

Conceptual explanations and textbook illustrations in Part 1 are drawn from the following standard university references:

:::matrix { cols="1fr" margin-top: 6px; }
[[0,0]]{ .dense }
| Reference Textbook | Edition / Publisher | Core Chapters Used | Topics &amp; Visuals Supplied to Part 1 |
| :--- | :--- | :--- | :--- |
| **Futuyma D. J., Kirkpatrick M.** *Evolution* | 4th Ed. (Sinauer Associates, 2017) | Ch. 4, Ch. 5, Ch. 7, Ch. 14, Ch. 16 | **Epistasis**, Sewall Wright **fitness/adaptive landscapes**, **purifying selection** &amp; mutation–selection equilibrium ($N_e s$), molecular sequence conservation landscapes, and phylogenetic clade non-independence |
| **Nelson D. L., Cox M. M., Hoskins A. A.** *Lehninger Principles of Biochemistry* | 8th Ed. (W. H. Freeman, 2021) | Ch. 4 (`4.3–4.4`), Ch. 9 (`9.1–9.2`), Ch. 27 (`27.1`) | Marginal protein stability ($\Delta G_{\text{fold}}$) &amp; cooperative denaturation cliffs, **Green Fluorescent Protein (`avGFP`)** $\beta$-barrel &amp; autocatalytic `Ser65–Tyr66–Gly67` chromophore chemistry, site-directed mutagenesis, and **64-codon genetic code degeneracy** |
| **Voet D., Voet J. G.** *Biochemistry* | 4th Ed. (Wiley, 2011) | Ch. 8 (`8.4`), Ch. 9 (`9.1, 9.3, 9.6`) | Quantitative protein stability thermodynamics, buried hydrophobic core vs. tolerant surface conservation, **compensatory structural co-evolution**, GFP chromophore architecture, and protein structure prediction / design |
| **Phillips R., Kondev J., Theriot J., Garcia H.** *Physical Biology of the Cell* | 2nd Ed. (Garland Science, 2013) | Ch. 6 (`6.1`), Ch. 7 (`7.1–7.2`) | Statistical mechanics of the **Boltzmann distribution** &amp; **Maximum Entropy (`MaxEnt`)** — physically grounding both the **two-state cooperative folding sigmoid** ($f(\Delta G) = [1 + e^{\Delta G/RT}]^{-1}$) and the **Potts / DCA** evolutionary Hamiltonian |
| **Brown T. A.** *Genomes* | 5th Ed. (CRC Press, 2023) | Ch. 6 (`6.2–6.3`), Ch. 8 (`8.2`), Ch. 13 (`13.2`), Ch. 18 | Site-directed mutagenesis &amp; CRISPR editing, **environmental metagenomics** of unculturable microbial communities (`MGnify` dark matter), **phage display** genotype–phenotype linkage (`13.2`), and long-term genome evolution |
| **Lodish H., Berk A., Kaiser C. A., et al.** *Molecular Cell Biology* | 9th Ed. (W. H. Freeman, 2021) | Ch. 3 (`3.4`), Ch. 4 (`4.1–4.2`), Ch. 6 (`6.6`) | **Ubiquitin–proteasome clearance** of destabilized/misfolded variants (`VAMP-seq`), **FACS flow cytometry** (`FACS-seq`/`Sort-seq`) &amp; fluorescent protein reporters (`GFP`), and `CRISPR-Cas9` precision genome editing |
| **Strachan T., Read A.** *Human Molecular Genetics* | 5th Ed. (CRC Press / Garland Science, 2019) | Ch. 8 (`8.3–8.4`), Ch. 13, Ch. 16 (`16.3–16.4`), Ch. 19 | `CRISPR-Cas9` homology-directed repair (`HDR` for endogenous **Saturation Genome Editing `SGE`**), comparative conservation, clinical **missense `VUS`** classification (`ClinVar`/`ACMG`), and **`BRCA1`** loss-of-function &amp; cryptic splicing pathology |
:::

<!-- Read-only source library manifest (/data/BooksSorting/ — NEVER modify source files; copy/extract figures into lecture_08_coevolutionary_memory_ai/images/):
1. Біологія/Еволюція/Futuyma D., Kirkpatrick M., Evolution.pdf
2. Хімія/Біохімія/Nelson D., Cox M., Lehninger principles of biochemistry, Ed.8.pdf
3. Хімія/Біохімія/Voet D., Voet J., Biochemistry.pdf
4. Біологія/Системна біологія/Phillips R., Kondev J., Theriot J., Garcia H., Physical Biology of the Cell.pdf
5. Біологія/Генетика/Brown T., Genomes.pdf
6. Біологія/Молекулярна біологія/Lodish H., Berk A., Kaiser C., Krieger M., Bretscher A., Ploegh H., Martin K., Yaffe M., Amon A., Molecular Cell Biology.pdf
7. Біологія/Генетика/Strachan T., Read A., Human Molecular Genetics.pdf
-->
