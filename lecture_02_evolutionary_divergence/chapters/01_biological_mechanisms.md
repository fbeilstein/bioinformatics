:::titlepage
[[top]]
Part 1

[[title]]
Biological Mechanisms

[[subcaption]]
Mutation Chemistry · Replication Slippage · Repeats &amp; Chromatin · Selection &amp; Neutral Theory · Orthology · Molecular Clock
:::

---
# Biological Roadmap

Every sequencing protocol in **Part 2** and every comparative algorithm in **Parts 3–4** (`Gotoh`, `BLOSUM62`, `Poisson/JC69`, `Neighbor-Joining`, `Molecular Clock`) models a concrete biological mechanism:

:::static-diagram { width=96% center }
{
  "nodes": [
    { "id": "p1", "label": "1. Point Mutations\n& Ti/Tv Bias",     "x": 15,  "y": 55, "width": 175, "height": 68, "style": "fill: #2563eb; color: #fff;" },
    { "id": "p2", "label": "2. Slippage, Indels\n& Frameshifts",    "x": 215, "y": 55, "width": 175, "height": 68, "style": "fill: #ea580c; color: #fff;" },
    { "id": "p3", "label": "3. Genes, Repeats\n& Chromatin",        "x": 415, "y": 55, "width": 175, "height": 68, "style": "fill: #7c3aed; color: #fff;" },
    { "id": "p4", "label": "4. Codons, AA Classes\n& Selection",    "x": 615, "y": 55, "width": 175, "height": 68, "style": "fill: #16a34a; color: #fff;" },
    { "id": "p5", "label": "5. Orthologs & 3\nBenchmark Proteins",  "x": 815, "y": 55, "width": 180, "height": 68, "style": "fill: #0284c7; color: #fff;" },
    { "id": "p6", "label": "6. Molecular Clock\n& Vertebrate Fossils","x": 1020,"y": 55, "width": 185, "height": 68, "style": "fill: #d97706; color: #fff;" }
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
### Mutation &amp; Genome Structure
DNA damage chemistry, strand slippage, introns/UTRs, repeats, and chromatin physics explain **local Gotoh gaps**, **Hi-C**, **Bionano**, and **`QV50` polishing**.

[[0,1]]{ .green }
### Selection &amp; Protein Chemistry
Codon wobble, 20 amino-acid side chains, and Kimura's neutral theory ($d_N/d_S$) explain **`BLOSUM62`** and why proteins stay readable past `400 MYA`.

[[0,2]]{ .orange }
### Orthology &amp; Vertebrate Clocks
Gene duplication, **`CYCS` / `HBA1` / `FGA`** constraints, generation-time rate shifts, and fossils anchor **Neighbor-Joining** and **Practice 2**.
:::

---
# Pillar 1: Spontaneous Point Mutations &amp; DNA Damage

Even with `10⁻¹⁰` replication fidelity *(Lecture 1)*, DNA sits in warm, aqueous, oxygenated nuclei — constantly suffering **tautomeric shifts** and **nonenzymatic chemical lesions** that generate single-nucleotide substitutions:

:::matrix { cols="0.88fr 1.12fr" gap="26px" }
[[0,0]]
:::matrix { cols="36/64" gap="10px" align-items: center; }
[[0,0]]
![Tautomeric shifts causing non-canonical base pairing](lecture_02_evolutionary_divergence/images/tb_brown_fig17_3_tautomerism.png){ width=96 center }
[[0,1]]
![Spontaneous deamination and depurination reactions of DNA bases](lecture_02_evolutionary_divergence/images/tb_lehninger_fig8_29_damage.png){ width=98 }
<p class="credit">Left: Rare enol/imino tautomers mispair during replication (Brown, Genomes, 5th Ed., Fig. 17.3). Right: Hydrolytic deamination and depurination (Lehninger, 8th Ed., Fig. 8-29).</p>
:::

[[0,1]]
### Four Spontaneous Chemical Sources of Substitutions
1. **Tautomeric shifts (`~10⁻⁴–10⁻⁵` equilibrium):** Rare proton shifts (`keto` $\rightleftharpoons$ `enol` in `G`/`T`; `amino` $\rightleftharpoons$ `imino` in `A`/`C`) transiently mimic the wrong H-bond partner (`G*–T`, `A*–C`), fixing **transitions** at the next fork!
2. **Hydrolytic deamination (`~100–500` events/cell/day):**
   - Unmethylated $\ce{C -> U}$ is recognized as foreign and excised by `UNG` glycosylase *(Lecture 1)*.
   - **`CpG` methylation hotspot ($5\text{-methyl-}\ce{C -> T}$):** Vertebrate `CpG` dinucleotides carry `5mC`; deamination yields natural **Thymine**, escaping `UNG` repair $\implies$ **`~10–30×` elevated $\ce{C -> T}$ rate** and vertebrate `CpG` depletion!
3. **Depurination (`~5,000–10,000` purines lost/cell/day):** Thermal cleavage of the $N$-$\beta$-glycosidic bond leaves an abasic (`AP`) site; error-prone translesion bypass inserts `A` ("A-rule").
4. **Oxidative stress (`ROS`):** Guanine oxidizes to **`8-oxoG`**, which flips to *syn* conformation and pairs with `A` $\implies$ classic **$\ce{G -> T}$ transversion**!
:::

---
# Transition vs. Transversion Bias (`Ti/Tv ≈ 2:1`) &amp; Saturation

Not all point substitutions are chemically equal — **Transitions** (`Pu↔Pu`: $\ce{A <-> G}$; `Py↔Py`: $\ce{C <-> T}$) vastly outnumber **Transversions** (`Pu↔Py`) across vertebrate genomes:

:::matrix { cols="46/54" gap="26px" }
[[0,0]]
![Why 4-letter DNA saturates faster than 20-letter proteins](lecture_02_evolutionary_divergence/images/part1_titv_saturation.png){ width=96 center }

[[0,1]]
### Why `Ti/Tv ≈ 2:1` (Instead of Random `1:2`)
- **Combinatorial expectation:** From any base, `1` change is a transition and `2` are transversions $\implies$ pure chance gives `Ti/Tv = 0.5`.
- **Two biochemical causes of the `~4×` transition excess:**
  1. **Helical steric fit:** Purine–pyrimidine mispairs (`G*–T`, `A*–C`) preserve the `~10.8 Å` B-DNA width far better than bulky `Pu–Pu` bulges or pinched `Py–Py` transversion intermediates.
  2. **`CpG` deamination asymmetry:** $5\text{-methyl-}\ce{C -> T}$ (and $\ce{G -> A}$ on the opposite strand) exclusively produces **transitions**!
- **Multiple-hits saturation (`Back-mutations`):** Because DNA has only **4 letters**, independent substitutions repeatedly strike the same site (`A → G → A` or `A → G → T`), driving raw pairwise DNA identity toward a **`25%` random floor** (`p → 0.75`) past `~120 MYA`!
- **Bridge to Part 3:** Motivates **`JC69`** (equal rates) vs. **`K2P`** ($\kappa = \text{Ti}/\text{Tv}$) multiple-hits distance corrections — and why Practice 2 switches to **20-letter proteins** (`~6%` floor) for `400+ MYA` clocks!
:::

---
# Pillar 2: Replication Slippage, Indels &amp; `CFTR ΔF508`

Insertions and deletions (**indels**) do not arise one base at a time like independent coin flips — they occur via **slipped-strand mispairing** in a single physical replication event:

:::matrix { cols="46/54" gap="26px" }
[[0,0]]
![Replication slippage across a CA tandem repeat creating an insertion](lecture_02_evolutionary_divergence/images/tb_brown_fig17_5_slippage.png){ width=96 center }
<p class="credit">Slipped-strand mispairing during replication of a (CA)n tandem repeat inserts an entire repeat unit in one event (Brown, Genomes, 5th Ed., Fig. 17.5).</p>

[[0,1]]
### Mechanism of Slipped-Strand Mispairing
1. **Pause &amp; melt:** DNA polymerase briefly dissociates while copying a **homopolymer** (`AAAAA`) or **tandem repeat** (`CACACACA`, `CTT`).
2. **Misaligned re-annealing:** The nascent $3'$ strand slips backward (looping out an extra repeat $\implies$ **insertion**) or forward on the template (looping out template bases $\implies$ **deletion**).
3. **Permanent fixation:** One additional round of replication locks the multi-base indel into one granddaughter duplex!
- **Classic clinical example (`CFTR ΔF508`):** A single **3-bp slippage deletion (`c.1521_1523delCTT`)** removes Phe508 from the chloride channel — causing `~70%` of cystic fibrosis cases!
- **Direct bridge to Part 3 (`Gotoh Affine Gaps`):** Initiating a slippage loop is rare (**high gap open `= -10`**), but once looped out, extending it by several bases costs very little extra energy (**low gap extend `= -1`**) $\implies$ affine penalty $W(k) = g_{\text{open}} + (k - 1)\,g_{\text{ext}}$!
:::

---
# Triplet Code Fragility: In-Frame Indels vs. Frameshifts

:::matrix { cols="44/56" gap="24px" }
[[0,0]]
![Three-nucleotide in-frame deletion versus one-nucleotide frameshift deletion](lecture_02_evolutionary_divergence/images/tb_brown_fig17_4_frameshift.png){ width=91 center }
<p class="credit">In-frame 3-nt deletion vs. 1-nt frameshift scrambling every downstream codon (Brown, Genomes, 5th Ed., Fig. 17.4).</p>
![Frameshift-free probability versus CDS length across assembly error rates](lecture_02_evolutionary_divergence/images/part1_indel_frameshift_survival.png){ width=93 }

[[0,1]]
Inside protein-coding exons, the **non-overlapping triplet reading frame** creates an extreme evolutionary asymmetry between $3n$ and non-$3n$ indels:.

### Why Evolution (and Sequencers!) Fear Single-Base Indels
- **In-frame indels (`Δ3, Δ6, Δ9 nt`):** Add or delete whole codons while leaving every downstream amino acid untouched — frequently tolerated in surface loops!
- **Frameshift indels (`Δ1, Δ2 nt`):** Shift the reading frame for **every remaining codon** — immediately scrambling the protein sequence and hitting a random premature **`STOP`** codon (`3/64 ≈ 1` every `~21` codons) $\implies$ purged by intense purifying selection!
- **Direct bridge to Part 2 (`The Frameshift Trap`):** A sequencing assembly with per-base indel error $e_{\text{indel}}$ keeps a coding gene of length $L$ frameshift-free with probability:
  $$P_{\text{intact}}(L) = (1 - e_{\text{indel}})^L$$
  - At raw ONT homopolymer error (`0.5%`), **`< 1%`** of `1 kb` genes survive intact — shattering `BUSCO` completeness and `FGA` (`2,601 bp`) translation!
  - **Hybrid consensus polishing to `QV50` (`e = 10⁻⁵`)** rescues `P_intact > 97%` even across full-length `FGA`!
:::

---
# Pillar 3: Eukaryotic Genes — Introns, `GT–AG` Splicing &amp; UTRs

Unlike compact circular bacterial genomes *(Lecture 1)*, vertebrate protein-coding genes are **split across long non-coding introns** and flanked by **untranslated regions (`UTRs`)**:

:::matrix { cols="52/48" gap="26px" }
[[0,0]]
![Eukaryotic gene structure from DNA exons and GT-AG introns through RNA splicing to mature mRNA with 5-prime and 3-prime UTRs](lecture_02_evolutionary_divergence/images/tb_strachan_fig1_18_splicing.png){ width=98 center }
<p class="credit">Vertebrate gene anatomy: GT–AG splice junctions, intron excision, mature mRNA (5' UTR + CDS + 3' UTR), and translation (Strachan &amp; Read, Human Molecular Genetics, 5th Ed., Fig. 1.18).</p>

[[0,1]]
### Three Evolutionary Compartments of One Gene
1. **Introns (`10–100×` longer than exons):** Marked by conserved **`5' GT … AG 3'`** dinucleotides (transcribed as `GU…AG`) and excised by the spliceosome *(Pol II kinetics &amp; alternative splicing follow in Lecture 4)*. Intron interiors drift rapidly under weak constraint.
2. **Coding Sequence (`CDS`, `AUG → STOP`):** Under intense purifying selection — the homologous anchor shared across vertebrates!
3. **`5'` and `3'` Untranslated Regions (`UTRs`):** Retained in mature mRNA (`NM_` / `XM_` RefSeq transcripts), yet **wildly variable in length and sequence** across fish, birds, and mammals!
- **Direct bridge to Part 4 (`Practice 2 Local Alignment`):** Running **global** Needleman–Wunsch across vertebrate `NM_` mRNAs piles up massive penalties on diverged UTR flanks — so Practice 2 uses **local Smith–Waterman (`mode='local'`)** to lock strictly onto the conserved `CDS`!
:::

---
# Vertebrate Repetitive DNA &amp; The Short-Read Repeat Barrier

Why did assembling a gapless human genome (`T2T-CHM13`) take 20 years longer than assembling *E. coli*? Because **nearly half of every vertebrate genome consists of identical repetitive DNA**:

:::matrix { cols="46/54" gap="24px" }
[[0,0]]
![Human 3100 Mb genome breakdown showing 1.5 percent exons versus 48.5 percent genome-wide repeats](lecture_02_evolutionary_divergence/images/tb_brown_fig7_13_repeats.png){ width=95 center }
![Interspersed repeats versus tandemly repeated satellite DNA on chromosomes](lecture_02_evolutionary_divergence/images/tb_brown_fig7_20_repeat_types.png){ width=95 center }
<p class="credit">Human genome composition (48 Mb exons vs. 1,500 Mb repeats; Brown, Genomes, 5th Ed., Fig. 7.13) and interspersed vs. tandem repeats (Fig. 7.20).</p>

[[0,1]]
### Two Major Repeat Architectures (`~48–54%` of Genome)
- **Interspersed repeats (Mobile transposable elements, `~45%`):**
  - **`LINE-1` (`675 Mb`, `~6 kb` full-length):** Autonomous retrotransposons encoding their own reverse transcriptase (`RT`).
  - **`SINEs / Alu` (`430 Mb`, `~300 bp`, `>1 million` copies!):** Non-autonomous elements hijacking `LINE-1` machinery — longer than `150 bp` Illumina reads!
  - **`LTR` retroviruses (`280 Mb`) &amp; DNA transposons (`115 Mb`)**.
- **Tandem &amp; segmental repeats (`~8–10%`):**
  - **Centromeric $\alpha$-satellites** (`171 bp` monomers in multi-Mb arrays), telomeric `(TTAGGG)n`, microsatellites (`90 Mb`), and **segmental duplications** (`>10–100 kb`, `>95%` identical).
- **Direct bridge to Part 2 (`Repeat Collapse: L_repeat > L_read`):** Whenever a repeat is longer than the sequencing read (`300 bp Alu > 150 bp` Illumina; `6 kb LINE-1` breaks mate-pairs), de Bruijn graphs collapse copies together and shatter contigs — demanding **`15–100 kb` HiFi/ONT ultra-long reads**!
:::

---
# Chromatin &amp; DNA Biophysics: `Hi-C` &amp; Optical Mapping

:::matrix { cols="46/54" gap="24px" }
[[0,0]]
:::matrix { cols="1fr 1fr" gap="10px" align-items: center; }
[[0,0]]
![Fluorescently stained human chromosome territories chr 18 and chr 19](lecture_02_evolutionary_divergence/images/tb_phillips_fig8_8_territories.png){ width=83 }
[[0,1]]
![DNA persistence length 50 nm illustrated along bacterial genomic DNA](lecture_02_evolutionary_divergence/images/tb_phillips_fig8_5_persistence.png){ width=60 }
:::
<p class="credit">Left: Interphase chromosome territories (Phillips et al., Physical Biology of the Cell, 2nd Ed., Fig. 8.8). Right: dsDNA persistence length ξp ≈ 50 nm (Fig. 8.5).</p>
![Chromatin fractal globule contact probability scaling s to the minus 1](lecture_02_evolutionary_divergence/images/part1_chromatin_contact_decay.png){ width=76 }

[[0,1]]
How do Part 2's scaffolding technologies link contigs across multi-megabase centromeres without sequencing through every base? They exploit **two physical polymer laws of chromosomes and dsDNA**:

### 1. Interphase Chromatin Physics $\implies$ **`Hi-C` Scaffolding**
- **Chromosome territories:** Interphase chromosomes do **not** mix like random spaghetti — each occupies a discrete nuclear territory, so **intra-chromosomal (`cis`) contacts vastly exceed `trans` contacts**.
- **Fractal globule scaling ($P_{\text{contact}}(s) \propto s^{-1}$):** Because chromatin folds into a knot-free fractal globule, 3D contact frequency decays monotonically with 1D genomic distance $s$ across `100 kb – 50 Mb` — allowing **Hi-C proximity ligation** to cluster, order, and orient contigs into full chromosome scaffolds!

### 2. dsDNA Bending Stiffness $\implies$ **`Bionano` Optical Mapping**
- **Persistence length ($\xi_p \approx 50\text{ nm} \approx 150\text{ bp}$):** Tangent correlations decay as $\langle \mathbf{t}(s)\cdot\mathbf{t}(u) \rangle = e^{-|s-u|/\xi_p}$.
- Forced into a `45 nm` silicon nanochannel ($d < \xi_p$), ultra-long `>250 kb` NA cannot fold back on itself — stretching linearly like a ruler so fluorescent `DLE-1` tags map exact kilobase spacing across huge repeats!
:::

---
# Pillar 4: Genetic Code Degeneracy, Wobble &amp; Synonymous Clocks

:::matrix { cols="42/58" gap="26px" }
[[0,0]]
![Empirical molecular clocks for synonymous dS versus amino acid dA and nonsynonymous dN across 4198 vertebrate loci](lecture_02_evolutionary_divergence/images/tb_futuyma_fig7_18_ds_dn_clock.png){ width=86 }
<p class="credit">Substitutions/site across 4,198 loci vs. human: 1=chimp, 2=orangutan, 3=macaque, 4=mouse, 5=cow, 6=opossum, 7=chicken, 8=frog, 9=zebrafish (Futuyma &amp; Kirkpatrick, Evolution, 4th Ed., Fig. 7.18).</p>

[[0,1]]
With `64` triplet codons encoding just `20` amino acids (`+ 3 STOP`), the **genetic code is built-in error buffering** — splitting nucleotide substitutions into two radically different evolutionary speeds.

### Synonymous (`d_S`) vs. Non-Synonymous (`d_N`) Rates
- **3rd-codon wobble (`~70%` synonymous):** Base-pairing flexibility at the 3rd codon position (`5'` anticodon wobble) makes most 3rd-position transitions **silent** (e.g., `CCU/CCC/CCA/CCG` all code Proline).
- **1st &amp; 2nd codon positions (`~96–100%` non-synonymous):** Changes here alter the amino acid — especially position 2, which controls side-chain **hydrophobicity** (`U` = hydrophobic core `F/L/I/M/V`; `A` = polar/charged `Y/H/Q/N/K/D/E`)!
- **Look at Futuyma Fig. 7.18 (exact Practice 2 vertebrate taxa!):**
  - Synonymous changes (**$d_S$, blue**) race upward **`~5×` faster** than non-synonymous changes (**$d_N$, green**) — surpassing `1.0` subs/site by frog/zebrafish (`~350–435 MYA`, deep multiple-hit saturation!).
  - Amino-acid divergence (**$d_A$, red**) stays cleanly linear across `0 → 450 MYA` — **the exact reason Practice 2 Homework switches from DNA to UniProt proteins!**
:::

---
# The 20 Amino Acids: Biochemical Architecture of `BLOSUM62`

Why does `BLOSUM62` reward `I ↔ V` (`+3`) and `D ↔ E` (`+2`), penalize `W ↔ G` (`-2`) or `D ↔ L` (`-4`), and give `W ↔ W` **`+11`** while `A ↔ A` gets only **`+4`**? Look straight at their **side-chain chemistry**:

:::matrix { cols="47/50" gap="24px" }
[[0,0]]
![The 20 common amino acids grouped by physicochemical R-group class](lecture_02_evolutionary_divergence/images/tb_lehninger_fig3_5_amino_acids.png){ width=98 center }
<p class="credit">The 20 standard proteinogenic amino acids grouped by R-group polarity, aromaticity, and pH 7.0 charge (Lehninger Principles of Biochemistry, 8th Ed., Fig. 3-5).</p>

[[0,1]]
### Five Physicochemical Classes Govern Substitution Acceptance
1. **Nonpolar aliphatic (`G, A, P, V, L, I, M`):** Buried hydrophobic core *(3D folding physics follows in Lecture 7)*. Swapping `I ↔ L ↔ V` preserves core packing (**conservative** $\implies$ positive BLOSUM block!), whereas rigid **Proline (`P`)** breaks $\alpha$-helices and tiny **Glycine (`G`)** permits tight turns.
2. **Aromatic (`F, Y, W`):** Bulky $\pi$-stacking rings (`F ↔ Y = +3`). **Tryptophan (`W`)** is the largest, rarest residue (single codon `UGG`) $\implies$ self-match **`W–W = +11`**!
3. **Polar uncharged (`S, T, C, N, Q`):** Surface H-bonding. **Cysteine (`C`)** forms covalent disulfide bridges (`-S-S-`) &amp; heme thioethers (`CYCS`) $\implies$ rare conserved anchor **`C–C = +9`**!
4. **Positively charged (`K, R, H`) &amp; Negatively charged (`D, E`):** Salt bridges and active-site catalysis (`K ↔ R = +2`, `D ↔ E = +2`; charge reversal `K ↔ D = -1` / `R ↔ D = -2`).
- **Direct bridge to Part 3:** `BLOSUM62`'s diagonal blocks are literally the evolutionary imprint of Lehninger Fig. 3-5!
:::

---
# Kimura's Neutral Theory ($k = \mu$) &amp; Selection Regimes ($d_N/d_S$)

In 1968, **Motoo Kimura** proved a startling mathematical law: at strictly neutral sites, **population size $N_e$ cancels completely** from the long-term substitution rate!

:::matrix { cols="39/61" }
[[0,0]]
![Relative evolutionary rates across pseudogenes, intergenic regions, introns, and coding DNA](lecture_02_evolutionary_divergence/images/tb_futuyma_fig7_19_genomic_rates.png){ width=94 center }
![Empirical distribution of dN/dS ratios across 15,350 human-mouse orthologs](lecture_02_evolutionary_divergence/images/tb_futuyma_fig7_21_dnds_dist.png){ width=94 center }
<p class="credit">Top: Faster evolution in unconstrained DNA (Futuyma 4th Ed., Fig. 7.19). Bottom: dN/dS across 15,350 human–mouse genes (Fig. 7.21).</p>

[[0,1]]
### Kimura's Cancellation Proof ($k = \mu$)
- In a diploid population of size $N$, each generation introduces **$2N\mu$** new neutral mutations at a site, and each has fixation probability **$P_{\text{fix}} = \frac{1}{2N}$** by genetic drift:
  $$k = (2N\mu)/{2N} = \mu \qquad \text{(or } r = f_0\,\mu \text{ with neutral fraction } f_0\text{)}$$
- **Direct prediction confirmed (Fig. 7.19):** Unconstrained **pseudogenes** evolve fastest (`f₀ ≈ 1`), followed by intergenic/intron DNA, while **coding exons** evolve slowest (`f₀ ≪ 1`)!

### Quantifying Selection via $\omega = d_N / d_S$ (Fig. 7.21)
- **$\omega < 1$ (Purifying / Negative Selection):** Dominates **`>98%`** of vertebrate genes — deleterious amino-acid mutations are purged (`CYCS`, `HBA1`, `BUSCO`).
- **$\omega \approx 1$ (Neutral Drift):** Pseudogenes, cleaved fibrinopeptides (`FGA`), and silent sites.
- **$\omega > 1$ (Positive / Adaptive Selection):** Rapid amino-acid innovation (immune MHC, viral receptors, `BRCA1`).
- **Rate heterogeneity ($\Gamma$ model):** Even within one protein, buried active-site cores stay invariant ($\omega \approx 0$) while exposed loops drift — modeled by a **Gamma ($\Gamma$) rate distribution** across sites!
:::

---
# Pillar 5: Homology &amp; Globin Duplication

Before aligning two sequences to build a species tree or molecular clock, you MUST know whether they split by **speciation** or **gene duplication** — mixing them destroys phylogeny!

:::matrix { cols="46/54" gap="24px" }
[[0,0]]
:::matrix { cols="42/58" gap="10px" align-items: center; }
[[0,0]]
![Orthologs from speciation versus paralogs from gene duplication](lecture_02_evolutionary_divergence/images/tb_futuyma_fig2_14_orthologs.png){ width=98 center }
[[0,1]]
![Phylogenetic tree of the vertebrate globin family showing lamprey before the alpha-beta split](lecture_02_evolutionary_divergence/images/tb_voet_fig7_25_globin_tree.png){ width=98 center }
:::
<p class="credit">Left: Duplication vs. speciation (Futuyma 4th Ed., Fig. 2.14). Right: Globin gene family tree — numbered circles mark duplications (Voet &amp; Voet, Biochemistry, 4th Ed., Fig. 7-25).</p>

[[0,1]]
### Two Kinds of Homology (Common Ancestry)
- **Orthologs (Speciation, e.g., Human `HBA1` $\leftrightarrow$ Cow `HBA1`):** Separated when species diverged — typically retain the **same function** and faithfully track the **species tree**!
- **Paralogs (Gene Duplication, e.g., Human `HBA1` $\leftrightarrow$ Human `HBB`):** Separated by an ancestral duplication inside one genome — free to diverge in function (sub-/neofunctionalization).
- **The Globin Duplication Lesson (Voet Fig. 7-25):**
  1. Primordial globin duplicated into **myoglobin** vs. **hemoglobin** (`~600–800 MYA`, node `2`).
  2. Jawless **sea lamprey (*Petromyzon*)** diverged **BEFORE** the $\alpha$/$\beta$-globin duplication (`~450 MYA`, node `3`) — so lamprey hemoglobin is a single polypeptide (`U03460`), making it the ideal **outgroup root** in Practice 2!
  3. **Fatal trap:** Aligning Human `HBA1` to Mouse `HBB` measures the `450 MYA` duplication instead of the `90 MYA` primate–rodent split!
- **Bridge to Part 2:** `BUSCO` uses universal single-copy **orthologs**, and `RefSeq` / `Swiss-Prot` / `Ensembl Compara` prevent paralog contamination!
:::

---
# Three Benchmark Proteins: Three Structural Constraints

Why do **CYCS**, **HBA1**, and **FGA** evolve at radically different speeds inside the same vertebrates? Each reflects **3D functional constraint ($f_0$)**:

:::matrix { .cards .compact cols="33/33/33" gap="12px" margin-top: 6px; }
[[0,0]]{ .green }
#### 1. Cytochrome c (`CYCS`) — **Slowest**
![3D ribbon diagram of Cytochrome c with covalently bound heme](lecture_02_evolutionary_divergence/images/tb_voet_fig9_14_cytc.png){ width=48 center }
<p class="credit">Cytochrome c + heme Fe, M80, W59, H26/H33 (Voet 4th Ed., Fig. 9-14).</p>

- **Role:** Tiny (`105 aa`) mitochondrial electron shuttle docking against **both Complex III &amp; Complex IV**.
- **Constraint:** Nearly its **entire surface** is a binding interface plus invariant heme ligands (`His18`, `Met80`, `Cys14/17`) $\implies$ tiny neutral fraction $f_0 \approx 0.05$!

[[0,1]]{ .blue }
#### 2. Haemoglobin $\alpha$ (`HBA1`) — **Medium**
![Hemoglobin alpha2 beta2 tetramer showing four heme pockets](lecture_02_evolutionary_divergence/images/tb_lehninger_fig5_8_hemoglobin.png){ width=96 center }
<p class="credit">Hemoglobin α₂β₂ T-state tetramer with red heme groups (Lehninger 8th Ed., Fig. 5-8).</p>

- **Role:** Soluble erythrocyte $\ce{O2}$ carrier (`142 aa` $\alpha$-chain in $\alpha_2\beta_2$ tetramer).
- **Constraint:** Heme-binding pocket (`His87`, `His58`) &amp; $\alpha_1\beta_2$ allosteric switch are locked, but **outer hydrophilic surface loops tolerate neutral drift** $\implies$ intermediate $f_0 \approx 0.2$!

[[0,2]]{ .orange }
#### 3. Fibrinogen $\alpha$ (`FGA`) — **Fastest**
![Thrombin cleaving off fibrinopeptides to trigger fibrin clot polymerization](lecture_02_evolutionary_divergence/images/tb_stryer_fig10_30_clot.png){ width=96 center }
<p class="credit">Thrombin cleaves and discards fibrinopeptides A/B to trigger fibrin clot polymerization (Berg/Stryer 8th Ed., Fig. 10.30).</p>

- **Role:** Soluble blood-clotting precursor (`866 aa`).
- **Constraint:** **Thrombin literally chops off and discards its N-terminal fibrinopeptide** (plus disordered C-terminal $\alpha$C repeats) — minimal sequence constraint $\implies$ $f_0 \approx 0.8\text{–}1.0$, fastest clock &amp; earliest saturation!
:::

---
# The 3-Speed Molecular Clock

In 1962–1971, **Zuckerkandl, Pauling &amp; Dickerson** discovered that when Poisson-corrected protein divergence is plotted against fossil time $t$, each protein ticks as a **linear molecular clock ($d = 2rt$)** whose slope is governed by $f_0$:

:::matrix { cols="46/54" gap="26px" }
[[0,0]]
![Classic Dickerson-Geis molecular clock comparing Fibrinopeptides, Hemoglobin, Cytochrome c, and Histone H4](lecture_02_evolutionary_divergence/images/tb_voet_fig7_23_molecular_clock.png){ width=86 }
<p class="credit">Rates of evolution of four proteins across geological time — Unit Evolutionary Period (MY per 1% change) shown on each line (Voet &amp; Voet, Biochemistry, 4th Ed., Fig. 7-23; Irving Geis).</p>

[[0,1]]{.dense}
### One Underlying Mutation Rate $\mu$, Four Clock Speeds
- **Crucial insight:** The DNA of `CYCS`, `HBA1`, and `FGA` mutates at virtually the **same** background rate $\mu$ inside every vertebrate cell — their clocks differ **`>500×`** purely because **purifying selection filters out different fractions $(1 - f_0)$** of amino-acid mutations!
- **Unit Evolutionary Period (`UEP` — MY for `1%` divergence):**

| Protein | `UEP` (`1%` change) | Accepted fraction $f_0$ | Best Evolutionary Window |
| :--- | :---: | :---: | :--- |
| **Fibrinopeptides (`FGA`)** | **`1.1 MY`** | `~1` (near-neutral) | Recent splits (`5–100 MYA`; saturates deep!) |
| **Haemoglobin (`HBA1`)** | **`5.8 MY`** | `~1/5` | Vertebrates (`25–500 MYA`) |
| **Cytochrome c (`CYCS`)** | **`20 MY`** | `~1/18` | Deep metazoans &amp; eukaryotes (`100–1,200 MYA`) |
| **Histone H4** | **`600 MY`** | `~1/550` | Ancient kingdoms (`>1,000 MYA` — only 2 diffs pea vs. cow!) |

- **Direct bridge to Part 4 (`Practice 2 Homework Tasks 1–5`):** Students align **UniProt** `CYCS`, `HBA1`, and `FGA` across vertebrates with `BLOSUM62`, compute Poisson $d = -\ln(1 - p)$, and reproduce **Voet Fig. 7-23 live with `scipy.stats.linregress`**!
:::

---
# Mutation Chemistry, Selection &amp; 3-Protein Clock

<div style="float: right; width: 65%; margin: 4px 0 12px 26px;">
  <iframe src="lecture_02_evolutionary_divergence/demo/mutation_selection_clock_lab.html" title="Mutation Chemistry, Frameshifts and 3-Protein Molecular Clock Lab" style="width: 100%; height: 600px; border: 1px solid var(--border-color); border-radius: 10px; background: var(--secondary-bg); display: block;"></iframe>
</div>

**Tab 1 (`Mutation Chemistry, Slippage & Frameshift Lab`):**
  - Click **`Synonymous Wobble`**: two 3rd-position transitions alter DNA by `6.7%` yet leave all `10` `HBA1` amino acids (`MVLSPADKTN`) **100% unchanged**!
  - Compare **`3-nt In-Frame Del`** (`ΔP5` only, codons 6–10 intact!) against **`1-nt Slippage Del`** (catastrophic downstream **frameshift**!) — seeing physically why Gotoh affine gaps and `QV50` polishing exist.
  - Slide **$\omega = d_N/d_S$** from `0.05` (`CYCS`) to `0.25` (`HBA1`) to `1.00` (`FGA` neutral) and watch how fast 4-letter DNA hits its `25%` saturation floor while 20-letter protein stays linear!

**Tab 2 (`3-Protein Clock & Generation-Time Lab`):**
<button class="demo-btn" style="float:right; top:0px" onclick="window.open('lecture_02_evolutionary_divergence/demo/mutation_selection_clock_lab.html', '_blank')">Open Fullscreen ↗</button>
  - Drag **`Rodent Gen-Time Speedup`** from `1.0× → 2.5×`: watch *Mus musculus* break off the strict clock line — violating **UPGMA** ultrametricity and requiring **Neighbor-Joining**!
  - Drag **`Fossil Ghost-Lineage Lag`** up to `40 MYA`: see how minimum-bound $x$-underestimation biases the apparent OLS clock slope!

---
# Pillar 6: Clock Overdispersion &amp; Practice 2 Vertebrate Taxa

:::matrix { cols="55/45"}
[[0,0]]{.smaller-table .dense}
![Generation-time effect showing fast rodent substitution rates breaking strict ultrametric clocks](lecture_02_evolutionary_divergence/images/part1_generation_time_clock.png){width=75}

### Vertebrate Taxa (`divergence_mya` vs. *Homo sapiens*)
| Species (Common Name) | Clade | Split (`MYA`) | Biological Role in Practice 2 |
| :--- | :--- | :---: | :--- |
| ***Homo sapiens*** / ***Pan troglodytes*** | Hominoid primates | `0` / `6` | Reference anchor (`P99999`, `P69905`, `P02671`); slow clock |
| ***Macaca mulatta*** (Rhesus) | Old World monkey | `25–29` | Primate calibration (`NM_001266776.2`) |
| ***Mus musculus*** (Mouse) | Rodent | `90` | **Fast generation-time branch** (breaks UPGMA!) |
| ***Bos taurus*** (Cow) | Laurasiatheria | `96` | Medium mammal (`XM_003585575.4` predicted mRNA) |
| ***Gallus gallus*** (Chicken) | Birds / Reptiles | `312–320` | Amniote deep node (`CYCS` still ~90% identical!) |
| ***Xenopus tropicalis*** (Frog) | Amphibians | `352–360` | Tetrapod node; DNA synonymous sites saturated |
| ***Danio rerio*** (Zebrafish) | Ray-finned fish | `430–435` | Deep jawed vertebrate; `FGA` near saturation |
| ***Petromyzon marinus*** (Sea lamprey) | Jawless outgroup | **`~600`** | Pre-$\alpha$/$\beta$ single globin (`U03460`); **roots NJ tree!** |

[[0,1]]
Real molecular clocks are **overdispersed** (variance $>$ Poisson expectation) because evolutionary rates shift across lineages — most famously via the **generation-time effect**:

### Why UPGMA Breaks $\implies$ Neighbor-Joining (`Part 3`)
- **Generation-time effect:** Short-lived rodents (*Mus*, *Rattus*, `~0.3 yr`/gen) undergo far more germline DNA replications per million years than long-lived hominoids (*Homo*, *Pan*, `~20–25 yr`/gen) $\implies$ **`~2–2.5×` faster neutral substitution rate**!
- **Episodic selection &amp; metabolic rate:** Bursts of adaptation or shifting body temperature further stretch individual tree branches.
- **Algorithmic impact:** Unequal root-to-tip distances violate **ultrametricity** (causing **UPGMA** to mis-group slow lineages!), which is why Practice 2 reconstructs trees with **Neighbor-Joining (`Bio.Phylo`)**!

:::

---
# Fossil Calibration, *Tiktaalik* &amp; Radiometric Geochronology

:::matrix { cols="46/54" gap="26px" }
[[0,0]]
Sequences alone yield only **relative branch lengths** (substitutions/site) — turning genetic distance into **absolute time (`MYA`)** requires physical **fossils** and **nuclear decay**:

![Devonian transitional fossil series from lobe-finned fish Eusthenopteron through Tiktaalik to early tetrapods Acanthostega and Ichthyostega](lecture_02_evolutionary_divergence/images/tb_futuyma_fig17_16_tiktaalik.png){ width=94 center }
<p class="credit">Devonian fish-to-tetrapod fossil series bracketing the ~375 MYA tetrapod origin via Tiktaalik (Futuyma &amp; Kirkpatrick, Evolution, 4th Ed., Fig. 17.16A).</p>

[[0,1]]
### 1. Physical Isotope Clocks (`Part 2` Geochronology)
- Sedimentary fossil beds are bracketed by **volcanic ash (tuff)** layers containing **zircon ($\ce{ZrSiO4}$)** crystals that lock in radioactive parent isotopes while excluding initial daughter atoms.
- Exponential nuclear decay ($\ce{^{238}U -> ^{206}Pb}$, $t_{1/2} = 4.47\text{ Gyr}$; $\ce{^{40}K -> ^{40}Ar}$, $t_{1/2} = 1.25\text{ Gyr}$) gives exact rock age via daughter/parent ratio:
  $$\frac{D}{P} = e^{\lambda t} - 1 \quad \Longleftrightarrow \quad t = \frac{1}{\lambda}\ln\!\left(1 + \frac{D}{P}\right)$$

### 2. Why Fossils Set Only Hard Minimum Bounds (`Ghost Lineages`)
- Because fossilization is vanishingly rare, the oldest known transitional fossil (like Devonian ***Tiktaalik roseae*** at `~375 MYA`, bridging fish fins to tetrapod wrists) always postdates the true genetic speciation split!
- Every fossil calibration therefore supplies a **hard minimum age** plus a **soft older uncertainty tail** — and fossil $x$-error causes **OLS attenuation bias** in Part 3's regression!
- Meanwhile, jawless **agnathan** fossils confirm ***Petromyzon marinus*** diverged before all jawed vertebrates (`~563–600 MYA`), anchoring Practice 2's **outgroup root**!
:::

---
# Biology-to-Digital Traceability Map (`Part 1` $\to$ `Parts 2–4`)

Every experimental workflow in **Part 2** and every alignment, distance, and phylogenetic algorithm in **Parts 3–4** solves a concrete biological mechanism from **Part 1**:

:::matrix { cols="1fr" margin-top: 6px; }
[[0,0]]{ .dense }
| Biological / Physical Mechanism (`Part 1`) | Experimental &amp; Data Consequence (`Part 2`) | Algorithm &amp; Practice 2 Tool (`Parts 3–4`) |
| :--- | :--- | :--- |
| **Tautomers, `CpG` $5\text{-methyl-}\ce{C -> T}$ &amp; `Ti/Tv ≈ 2:1`** | Point substitutions accumulate with multiple hits | `JC69` / `K2P` / `Poisson` distance correction ($d = -\ln(1-p)$) |
| **Slipped-strand mispairing (`CFTR ΔF508`)** | Multi-base indels arise in one replication event | **Gotoh affine gap penalties** (`open = -10 ≫ extend = -1`) |
| **Triplet reading frame &amp; frameshift lethality** | $P_{\text{intact}} = (1-e_{\text{indel}})^L$ demands **`QV50` polishing** | Preserves unbroken `CDS` translations &amp; `BUSCO` scores |
| **Long `GT–AG` introns + variable `5'`/`3'` UTRs** | `Iso-Seq` / `RefSeq` curated `NM_` vs. predicted `XM_` | **Local Smith–Waterman (`mode='local'`)** ignores UTR flanks |
| **`~50%` repeats (`Alu` `300 bp`, `LINE-1` `6 kb`)** | Short-read repeat collapse ($L > R$) $\implies$ `HiFi`/`T2T` | `N50` assembly continuity &amp; complete locus recovery |
| **Fractal globule $P(s) \propto s^{-1}$ &amp; dsDNA $\xi_p \approx 50\text{ nm}$** | **Hi-C** proximity scaffolding &amp; **`45 nm` Bionano** maps | Orders Mb-scale contigs into chromosome (`NC_`) scaffolds |
| **Codon wobble &amp; 20 amino-acid R-group chemistry** | Orbitrap `LC-MS/MS` &amp; `Swiss-Prot` protein confirmation | **`BLOSUM62`** log-odds scoring; protein clocks past `400 MYA` |
| **Orthology vs. `450 MYA` globin paralogy** | `Ensembl Compara` / `RefSeq` / `BUSCO` orthology | Compares true orthologs (`HBA1–HBA1`), roots on **lamprey** |
| **Functional constraint $f_0$ (`CYCS` &lt; `HBA1` &lt; `FGA`)** | 3-speed vertebrate protein clock (`UEP` `20 / 5.8 / 1.1 MY`) | Homework `linregress` comparing 3 protein slopes &amp; saturation |
| **Generation-time speedup &amp; radiometric fossils** | `U-Pb`/`K-Ar` ash dating + *Tiktaalik* ghost-lineage bounds | **Neighbor-Joining** (replaces broken UPGMA) + outgroup root |
:::

---
# Summary &amp; Bridge to Part 2 (Instrumental Methods)

:::matrix { .summary cols="1fr 1fr 1fr" gap="20px" }
[[0,0]]{ .blue }
### Mutations &amp; Genomes
#### Molecular Raw Material
- Tautomers, `CpG` $5\text{-methyl-}\ce{C -> T}$, depurination, &amp; `8-oxoG` drive `Ti/Tv ≈ 2:1`
- Slippage creates multi-base indels (`Gotoh`); non-`$3n$` frameshifts demand `QV50`
- Introns + variable UTRs force **local** mRNA alignment (`NM_`/`XM_`)
- `~50%` repeats (`Alu`, `LINE-1`), $P(s)\propto s^{-1}$, &amp; $\xi_p\approx 50\text{ nm}$ power `Hi-C` &amp; `Bionano`

[[0,1]]{ .green }
### Selection &amp; Proteins
#### Why `BLOSUM62` Works
- Synonymous 3rd-codon DNA saturates at `25%` past `~120 MYA`; 20-aa proteins stay linear past `400+ MYA`
- Five R-group classes explain conservative swaps &amp; `W`/`C` anchors
- Kimura neutral theory ($k = \mu$, $r = f_0\mu$) + $d_N/d_S$ ($\omega < 1, \approx 1, > 1$) quantify selection across genes

[[0,2]]{ .orange }
### Orthology &amp; Clocks
#### Practice 2 Blueprint
- Orthologs track species; lamprey (`U03460`) pre-dates the `450 MYA` $\alpha/\beta$-globin split
- Three proteins, three speeds: **`CYCS`** (slow) &lt; **`HBA1`** (med) &lt; **`FGA`** (fast cleaved fibrinopeptide)
- Rodent generation-time speedup breaks UPGMA $\implies$ **Neighbor-Joining** + fossil calibration (`Tiktaalik`, `U-Pb`)
:::

> **Next up (Part 2 — Instrumental Methods):** Now that we understand repeat collapse, chromatin $s^{-1}$ scaling, $\xi_p = 50\text{ nm}$ DNA stiffness, frameshift fragility, protein cleavage, and nuclear isotope decay, **Part 2** shows how **`Hi-C`**, **`Bionano`**, **`QV50` polishing**, **`Orbitrap LC-MS/MS`**, and **`TIMS/ICP-MS` radiometric dating** physically generate the curated sequences and `MYA` dates powering Parts 3 and 4!

---
# Reference Textbooks &amp; Source Material

Conceptual explanations and textbook illustrations in Part 1 are drawn from the following standard university references:

:::matrix { cols="1fr" margin-top: 6px; }
[[0,0]]{ .dense }
| Reference Textbook | Edition / Publisher | Core Chapters Used | Topics &amp; Visuals Supplied to Part 1 |
| :--- | :--- | :--- | :--- |
| **Futuyma D. J., Kirkpatrick M.** *Evolution* | 4th Ed. (Sinauer Associates, 2017) | Ch. 2 (`Fig. 2.14`), Ch. 7 (`Figs. 7.18, 7.19, 7.21`), Ch. 17 (`Fig. 17.16`) | Orthologs vs. paralogs, synonymous vs. nonsynonymous vertebrate clocks, Kimura neutral theory, genome-wide $d_N/d_S$ selection distribution, *Tiktaalik* Devonian transition |
| **Brown T. A.** *Genomes* | 5th Ed. (CRC Press, 2023) | Ch. 7 (`Figs. 7.13, 7.20`), Ch. 17 (`Figs. 17.3–17.5`), Ch. 18 | Tautomeric mispairing, frameshift vs. 3-nt in-frame deletions, slipped-strand replication slippage, human `3,100 Mb` repeat landscape (`LINE`, `SINE`, `LTR`, satellites) |
| **Strachan T., Read A.** *Human Molecular Genetics* | 5th Ed. (CRC Press / Garland Science, 2019) | Ch. 1 (`Fig. 1.18`), Ch. 9, Ch. 11 | Vertebrate gene exon/intron/`GT–AG` splicing &amp; `5'`/`3'` UTR architecture, `CpG` methylation-driven $5\text{-methyl-}\ce{C -> T}$ hypermutability, `CFTR ΔF508` clinical slippage |
| **Berg J. M., Tymoczko J. L., Gatto G. J., Stryer L.** *Biochemistry* | 8th Ed. (W. H. Freeman, 2015) | Ch. 6, Ch. 10 (`Figs. 10.28, 10.30`) | Protein homology &amp; `BLOSUM62` rationale, **fibrinogen (`FGA`)** structure and **thrombin cleavage** of discarded fibrinopeptides A &amp; B |
| **Voet D., Voet J. G.** *Biochemistry* | 4th Ed. (John Wiley &amp; Sons, 2011) | Ch. 7 (`Figs. 7-23, 7-25`), Ch. 9 (`Fig. 9-14`) | Iconic **Dickerson / Geis 4-protein molecular clock** (`FGA`, `HBA1`, `CYCS`, Histone H4), vertebrate **globin family tree with lamprey**, 3D **Cytochrome c** structure |
| **Nelson D. L., Cox M. M., Hoskins A. A.** *Lehninger Principles of Biochemistry* | 8th Ed. (W. H. Freeman, 2021) | Ch. 3 (`Fig. 3-5`), Ch. 5 (`Fig. 5-8`), Ch. 8 (`Fig. 8-29`) | Nonenzymatic deamination &amp; depurination chemistry, **20 amino-acid R-group classes**, **Hemoglobin $\alpha_2\beta_2$** tetramer &amp; heme pockets |
| **Phillips R., Kondev J., Theriot J., Garcia H.** *Physical Biology of the Cell* | 2nd Ed. (Garland Science, 2013) | Ch. 8 (`Figs. 8.5, 8.8`), Ch. 10 | Interphase **chromosome territories**, chromatin polymer contact scaling ($P(s)\propto s^{-1}$ for `Hi-C`), dsDNA **persistence length $\xi_p \approx 50\text{ nm}$** (`45 nm` Bionano) |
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
