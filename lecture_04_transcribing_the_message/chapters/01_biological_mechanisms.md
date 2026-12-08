:::titlepage
[[top]]
Part 1

[[title]]
Biological Mechanisms

[[subcaption]]
RNA Chemistry &amp; Mass Budget · Pol II Initiation &amp; CTD Code · Splicing &amp; Maturation · mRNA Turnover ODE · Transcriptional Bursting · Yeast Heat-Shock ESR
:::

---
# Biological Roadmap

Every wet-lab protocol in **Part 2** (`RIN`, `oligo-dT` vs. `Ribo-Zero`, dUTP strandedness, no `markdup`, biological replicates) and every model in **Parts 3–4** (`kallisto` EM, Median-of-Ratios, `PyDESeq2` Negative Binomial GLM) is dictated by cellular RNA biology:

:::static-diagram { width=96% center }
{
  "nodes": [
    { "id": "p1", "label": "1. RNA Chemistry &\nMass Budget",         "x": 15,  "y": 55, "width": 175, "height": 68, "style": "fill: #2563eb; color: #fff;" },
    { "id": "p2", "label": "2. Pol II PIC,\nCTD & Promoters",        "x": 215, "y": 55, "width": 175, "height": 68, "style": "fill: #16a34a; color: #fff;" },
    { "id": "p3", "label": "3. 5' Cap, Splicing\n& 3' Poly(A) Tail", "x": 415, "y": 55, "width": 175, "height": 68, "style": "fill: #7c3aed; color: #fff;" },
    { "id": "p4", "label": "4. Turnover ODE\n& mRNA Decay",          "x": 615, "y": 55, "width": 175, "height": 68, "style": "fill: #ea580c; color: #fff;" },
    { "id": "p5", "label": "5. Bursting &\nNegative Binomial",       "x": 815, "y": 55, "width": 180, "height": 68, "style": "fill: #0284c7; color: #fff;" },
    { "id": "p6", "label": "6. Yeast Heat Shock\n(GSE135568)",       "x": 1020,"y": 55, "width": 185, "height": 68, "style": "fill: #dc2626; color: #fff;" }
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
#### 1. What Is In the Tube?
RNA's **$2'\text{-}\ce{OH}$** makes it chemically fragile, while **`>95%`** of cellular RNA mass is structural `rRNA`/`tRNA`—dictating `RIN` QC and poly(A) vs. rRNA-depletion choices.

[[0,1]]{ .orange }
#### 2. Why Do Counts Fluctuate?
Steady-state stock equals $k_{\text{syn}}/\gamma$, response speed depends solely on $\gamma$, and promoter bursting plus replicate variability make bulk counts **Negative Binomial**.

[[0,2]]{ .green }
#### 3. What Moves at `39 °C`?
In Practice 4 (`GSE135568`), acute `20 min` heat shock fires `Hsf1`/`Msn2/4` chaperones (`HSP12` `560×`, `HSP104` `11×`, `SSA1` `6×`) while crashing growth (`LEU1` `-2.80`).
:::

---
# Pillar 1: Why RNA Is Chemically Transient ($2'\text{-}\ce{OH}$ Hydrolysis)

:::matrix { cols="60/40" gap="24px" }
[[0,0]]
![Alkaline hydrolysis of RNA via nucleophilic attack by the ribose 2'-hydroxyl group](lecture_04_transcribing_the_message/images/tb_lehninger_fig8_8_rna_hydrolysis.png){ width=96 center }
<p class="credit">Base-catalyzed intramolecular transesterification of RNA via its ribose 2'-OH group (Lehninger 8th Ed., Fig. 8-8).</p>

[[0,1]]
### The Chemical Origin of `RIN` &amp; `3'` Coverage Bias
- **Built-in self-destruct trigger:** Unlike DNA ($2'\text{-}\ce{H}$), every ribonucleotide carries a nucleophilic **$2'\text{-}\ce{OH}$** positioned directly opposite the phosphodiester bond.
- **Intramolecular cleavage:** Slight alkalinity, divalent cations ($\ce{Mg^{2+}}$, $\ce{Zn^{2+}}$), heat, or ubiquitous ribonucleases (**RNase A/T1**, which refold even after autoclaving!) deprotonate $2'\text{-}\ce{OH}$, attacking phosphorus to form a **$2',3'$-cyclic monophosphate** and sever the backbone.
- **Biological advantage:** Chemical lability lets cells erase obsolete transcripts within minutes so gene-expression programs stay responsive.
- **Direct wet-lab consequence (Part 2):**
  - Samples must be snap-frozen (`-80 °C`), handled RNase-free, and audited via **RNA Integrity Number (`RIN`, 1–10)**.
  - Strand breaks sever `5'` exons from the `3'` poly(A) tail $\implies$ **`oligo-dT` capture recovers only `3'` fragments**, creating steep **`3'` coverage bias**!
:::

---
# Cellular RNA Mass Budget: The `1–5%` Needle in the Haystack

:::matrix { cols="60/40" gap="10px" }
[[0,0]]
![Cellular RNA mass budget across rRNA, tRNA, mRNA, and non-polyA classes](lecture_04_transcribing_the_message/images/part1_rna_mass_budget.png){ width=98 center }
<p class="credit">Eukaryotic cellular RNA mass distribution across Pol I, Pol II, and Pol III transcripts (Lodish 9th Ed., Ch. 9; Brown 5th Ed., Ch. 12).</p>


| Polymerase | Major Transcripts | Mass Share | Poly(A) Tail? |
| :--- | :--- | :---: | :---: |
| **Pol I** | `28S`, `18S`, `5.8S` rRNA | **$80\text{--}85\\%$** | No |
| **Pol III** | tRNAs, `5S` rRNA, `U6` snRNA | **$10\text{--}15\\%$** | No |
| **Pol II** | mRNAs, lncRNAs, miRNAs, snRNAs | **$1\text{--}5\\%$** | Mostly Yes |

[[0,1]]
### Three Nuclear Polymerases &amp; Poly(A) Blindspots

- **Why enrichment is mandatory:** Sequencing unenriched total RNA wastes **`>95%`** of sequencing reads on structural `rRNA`/`tRNA` instead of protein-coding mRNAs.
- **What `oligo-dT` poly(A) selection misses (`Homework Q2`):**
  - **Replication-dependent histone mRNAs** (terminate in a conserved `3'` stem-loop, not a poly(A) tail!).
  - **Bacterial mRNAs** (polyadenylation marks bacterial RNA for *degradation*!), **circular RNAs (`circRNAs`)**, small ncRNAs, and **degraded FFPE transcripts** (`RIN < 5`).
  - For those targets, wet-lab pipelines must switch to **rRNA depletion (`Ribo-Zero`)**!
:::

---
# Pillar 2: Pol II Core Promoters &amp; Pre-Initiation Complex (`PIC`)

:::matrix { cols="55/45" gap="24px" }
[[0,0]]
![Structures of eukaryotic RNA Pol I, Pol II, and Pol III promoters](lecture_04_transcribing_the_message/images/tb_brown_fig12_19_promoters.png){ width=96 center }
<p class="credit">Core promoter architectures for eukaryotic RNA Polymerases I, II, and III (Brown 5th Ed., Fig. 12.19).</p>
![Assembly of pre-initiation complex at an enhancer followed by Mediator transfer to TBP](lecture_04_transcribing_the_message/images/tb_brown_fig12_29_enhancer_mediator.png){ width=96 center }
<p class="credit">Enhancer-bound transcription factors recruit Pol II via the Mediator complex to the TATA/TBP platform (Brown 5th Ed., Fig. 12.29).</p>

[[0,1]]
### Decoding Where Transcription Starts (`+1` TSS)
- **Pol II core motifs:** Combinatorial recognition of **`BRE`**, **`TATA` box** (`-30` in metazoans; `-40` to `-120` in yeast), **Initiator (`Inr`, `+1`)**, and **`DPE`** (`+28` to `+32`).
- **Two promoter archetypes:**
  - **TATA-containing (`SAGA`-dominated):** Sharp single TSS driving inducible stress-response genes (e.g., yeast **`HSP12`**, **`HSP26`**, **`SSA4`**) with huge fold changes!
  - **TATA-less (`TFIID`-dominated / CpG-island):** Broad dispersed TSS clusters driving steady constitutive housekeeping expression.
- **Enhancers &amp; Mediator bridge:**
  - In *S. cerevisiae*, **Upstream Activating Sequences (`UAS`)** sit compactly `100–400 bp` upstream of the TSS (`HSE` for `Hsf1`, `STRE` for `Msn2/4`).
  - In mammals, distal enhancers lie `10–1,000 kb` away and loop physically to the core promoter via **Mediator** + cohesin.
:::

---
# Pol II Promoter Escape &amp; The `CTD` Phosphorylation Code

:::matrix { cols="35/65" gap="10px" }
[[0,0]]
![RNA Polymerase II pre-initiation complex assembly, open complex, CTD phosphorylation, and elongation cycle](lecture_04_transcribing_the_message/images/tb_lehninger_fig26_9_pol2_pic.png){ width=100 }
<p class="credit">Pol II PIC assembly, TFIIH-driven promoter melting, CTD phosphorylation, and elongation cycle (Lehninger 8th Ed., Fig. 26-9).</p>

[[0,1]]
### The `CTD` Tail Couples Transcription to RNA Processing
- **Closed $\to$ Open PIC:** `TFIID/TBP`, `TFIIA/B/F`, Pol II, `TFIIE`, and **`TFIIH`** assemble at the promoter; `TFIIH` helicase melts ~14 bp of dsDNA around `+1` ($\ce{ATP}$-dependent).
- **CTD heptad repeats (`YSPTSPS`):** The C-terminal domain of Pol II (`Rpb1`) carries **`26` repeats in yeast** and **`52` in humans**, acting as a mobile docking scaffold:
  - **Initiation (`Ser5-P` by `TFIIH`/Kin28):** Triggers promoter escape and recruits the **`5'` capping enzyme** directly to emerging nascent RNA (~25 nt).
  - **Elongation (`Ser2-P` by `P-TEFb`/Cdk9):** Releases promoter-proximal pausing (`+30–60 nt` in metazoans) and recruits the **spliceosome** and **`3'` cleavage/polyadenylation factors**.
![Pol II CTD phosphorylation state transitions from Initiation to Elongation and Termination](lecture_04_transcribing_the_message/images/tb_lehninger_fig26_10_ctd.png){ width=80 }
<p class="credit">Dynamic Ser5 / Ser2 phosphorylation code along Pol II CTD heptad repeats (Lehninger 8th Ed., Fig. 26-10).</p>
:::

---
# Promoter Kinetics, Dynamic Range &amp; Compositional Traps

:::matrix { cols="50/50" gap="10px" }
[[0,0]]
![Cooperative Hill input function for transcriptional activator](lecture_04_transcribing_the_message/images/tb_alon_fig1_6_hill.png){ width=50 center }
<p class="credit">Hill promoter activation curves for cooperativity n = 1, 2, 4 vs. step switch (Alon 2nd Ed., Fig. 1.6).</p>
![GSE135568 five-order-of-magnitude transcript dynamic range](lecture_04_transcribing_the_message/images/part1_promoter_hill_dynamic_range.png){ width=94 }
<p class="credit">GSE135568 mean gene counts span from YIL100W (5 reads) to SSA1 (310,697 reads).</p>

[[0,1]]
### From Nonlinear TF Binding to Sequencing Artifacts
- **Cooperative Hill switch:** Active transcription factor concentration $X^*$ (e.g., trimeric **`Hsf1`** binding repeated `HSE` motifs) drives synthesis rate:
$$
  k\_{\text{syn}}(X^\*) = \beta \frac{(X^\*)^n}{K^n + (X^\*)^n}
$$
generating switch-like induction across **5+ orders of magnitude** ($10^0$ to $10^5$ transcripts/cell).
- **Consequence 1 — Natural coordinate collisions (`NEVER markdup!`):** At `310,697` reads on a single `1.9 kb` ORF (`SSA1` at `39 °C`), independent mRNA molecules inevitably start at identical coordinates. Running DNA-style PCR deduplication (`samtools markdup`) **destroys true high-expression signal**!
- **Consequence 2 — Compositional constraint &amp; global shifts:** A fixed sequencing lane samples *relative fractions*, not absolute counts. `DESeq2`'s **Median-of-Ratios** assumes most genes stay unchanged; if global Pol II output doubles (e.g., *MYC* oncogenic amplification), **external `ERCC` spike-ins** are mandatory!
:::

---
# Pillar 3: End Maturation — `5'` Cap &amp; `3'` Poly(A) Tail

:::matrix { .cards .compact cols="52/48" gap="18px" }
[[0,0]]{ .blue }
#### 1. Inverted `5'` $m^7\text{G}$ Cap (`Ser5-P` Initiation)
![Chemical structure and enzymatic synthesis of the 5' m7G cap on Pol II CTD](lecture_04_transcribing_the_message/images/tb_lehninger_fig26_13_5cap.png){ width=85 }
<p class="credit">5' 7-methylguanosine cap via unusual 5',5'-triphosphate linkage &amp; CTD-bound guanylyltransferase (Lehninger 8th Ed., Fig. 26-13).</p>

- Added co-transcriptionally when nascent RNA hits `~25 nt`; blocks `5' → 3'` exonucleases (`Xrn1`) because no exposed `5'` monophosphate exists.
- Recruits nuclear cap-binding complex (`CBC`) for export and cytoplasmic **`eIF4E`** for translation initiation.

[[0,1]]{ .orange }
#### 2. `3'` Cleavage &amp; Polyadenylation (`Ser2-P` Termination)
![Co-transcriptional 3' endonuclease cleavage at AAUAAA and poly(A) tail synthesis](lecture_04_transcribing_the_message/images/tb_lehninger_fig26_18_polya.png){ width=54 center }
<p class="credit">Cleavage downstream of AAUAAA and template-independent poly(A) addition by PAP (Lehninger 8th Ed., Fig. 26-18).</p>

- `CPSF` recognizes `AAUAAA` (`10–30 nt` upstream), endonuclease cuts, and **poly(A) polymerase (`PAP`)** adds `~60–90 A` (yeast) or `~200–250 A` (mammals).
- **`PABPC`** coats the tail and bridges **`eIF4G`–`eIF4E`** into a **closed-loop mRNA**—and anchors `oligo-dT` capture in Part 2!
:::

---
# Pre-mRNA Splicing: Spliceosome Catalysis &amp; `GU–AG` Introns

:::matrix { cols="50/45"}
[[0,0]]
![Two-step lariat splicing reaction of eukaryotic pre-mRNA](lecture_04_transcribing_the_message/images/tb_cooper_fig8_17_splicing.png){width=60}
<p class="credit">Two-step transesterification removing a GU–AG intron as a 2'–5' branched lariat (Cooper 8th Ed., Fig. 8.17).</p>
![3D spliceosome structure, U1 snRNA pairing to 5' splice site, and snRNP assembly cycle](lecture_04_transcribing_the_message/images/tb_lehninger_fig26_16_spliceosome.png){width=55}
<p class="credit">U1 snRNA base-pairing with the 5' GU donor and catalytic U2/U5/U6 spliceosome cycle (Lehninger 8th Ed., Fig. 26-16).</p>

[[0,1]]
### Why Intron Excision Redefines Read Alignment
- **Two-step transesterification (isoenergetic chemistry; $\ce{ATP}$ drives snRNP helicases):**
  1. The $2'\text{-}\ce{OH}$ of the intronic **branch-point adenosine (`A`)** attacks the **`5' GU`** donor, forming a `2'–5'` **lariat intermediate**.
  2. The freed `3'-OH` of Exon 1 attacks the **`3' AG`** acceptor, ligating Exon 1–Exon 2 and releasing the lariat intron.
- **Computational impact — Split reads:** Mature mRNA joins exons located `100 bp` to `>100 kb` apart in genomic DNA. DNA aligners (`BWA-MEM`) fail on junction-spanning reads $\implies$ RNA-seq requires **splice-aware aligners (`STAR`, `HISAT2`)** or **transcriptome pseudoaligners (`kallisto`, Part 3)**.
- **Yeast vs. Human structural contrast (`Practice 4`):**
  - **Human:** `>95%` of protein-coding genes contain introns (median `8` introns, `~4+` isoforms/gene).
  - ***S. cerevisiae*:** Only **`~5%` of genes** (`~290` of `7,126` ORFs, mostly ribosomal proteins!) contain an intron $\implies$ **`1` transcript $\approx$ `1` gene**, making yeast a razor-clean benchmark!
:::

---
# Alternative Splicing, Backsplicing (`circRNA`), Epitranscriptome

:::matrix { cols="30/70" gap="22px" }
[[0,0]]
![Backsplicing mediated by inverted Alu repeats generating circular RNAs](lecture_04_transcribing_the_message/images/tb_brown_fig12_36_backsplicing.png){ width=72 center }
<p class="credit">Backsplicing joining a downstream donor to an upstream acceptor to form exonuclease-resistant circRNAs (Brown 5th Ed., Fig. 12.36).</p>

[[0,1]]
![Alternative splicing and alternative polyadenylation yielding distinct mature mRNA isoforms](lecture_04_transcribing_the_message/images/tb_lehninger_fig26_20_alt_splicing.png){ width=94 center }
<p class="credit">Alternative 3' splice-site choice (a) and alternative polyadenylation sites A1/A2 (b) generate multiple mRNAs from one gene (Lehninger 8th Ed., Fig. 26-20).</p>

- **Isoform ambiguity motivates `kallisto` EM (Part 3):** Combinatorial **SR activators** and **hnRNP repressors** generate cassette exons, intron retention, and alternative `3'` UTRs (`APA`). A `100–150 bp` short read landing on a shared constitutive exon cannot uniquely name its parent isoform $\implies$ requires **transcript equivalence classes &amp; Expectation–Maximization**!
- **Nonsense-Mediated Decay (`NMD`):** Aberrant splicing introducing a premature stop codon (`>50 nt` upstream of an exon-junction complex) triggers rapid cytoplasmic degradation.
- **Backsplicing (`circRNA`):** Lacks free `5'`/`3'` ends and a poly(A) tail—exonuclease-resistant yet **invisible to `oligo-dT` RNA-seq**.
- **Epitranscriptome ($m^6\text{A}$, $m^5\text{C}$, $\Psi$):** Reversible internal chemical marks (`METTL3/14` writer, `YTHDF` readers) tune mRNA stability and translation without changing canonical base-pairing in standard cDNA reads.
:::

---
# Pillar 4: mRNA Turnover Kinetics

:::matrix { cols="46/54" gap="24px" }
[[0,0]]
![Effect of synthesis rate and degradation rate on steady-state RNA abundance](lecture_04_transcribing_the_message/images/tb_brown_fig12_14_steady_state.png){ width=65 }
<p class="credit">Steady-state RNA pool size equals the balance of synthesis inflow and degradation outflow (Brown 5th Ed., Fig. 12.14).</p>
![Birth-death ODE trajectories showing decay rate gamma sets response speed](lecture_04_transcribing_the_message/images/part1_mrna_turnover_kinetics.png){ width=85 }
<p class="credit">Birth–death ODE step repression: fast yeast turnover (t₁/₂ = 8 min) clears 74% within 20 min, whereas stable mammalian mRNA (4 h) barely moves.</p>

[[0,1]]
### Why Bulk RNA-Seq Measures Standing Stock, Not Transcription Rate
Every transcript pool $m(t)$ obeys the **first-order birth–death ODE**:
$$\frac{dm}{dt} = k_{\text{syn}} - \gamma m \quad\Longrightarrow\quad m_{\text{ss}} = \frac{k_{\text{syn}}}{\gamma}$$
After an abrupt shift to a new synthesis rate $k_{\text{syn}}'$ (new target $m_{\text{ss}}' = k_{\text{syn}}'/\gamma$):
$m(t) = m_{\text{ss}}' + (m_0 - m_{\text{ss}}')\,e^{-\gamma t}$, $t_{1/2} = {\ln 2}/{\gamma}$.
- **Alon's Response-Time Theorem:** Whether a gene is turning **ON** or **OFF**, the half-time to reach its new steady state depends **strictly on the decay rate $\gamma$**, *never* on $k_{\text{syn}}$!
- **Crucial RNA-seq interpretation caveat:**
  - A `2×` increase in bulk RNA-seq counts can reflect **either** `2×` faster Pol II transcription **or** `2×` slower decay (mRNA stabilization)!
  - In **`GSE135568` (`20 min` heat shock)**, repressing growth genes (`LEU1`, ribosomal proteins) by `>4×` within `20 min` is physically possible *only* because yeast mRNAs turn over rapidly ($t_{1/2} \approx 8-20\text{ min}$, vs. $2-8$ h in mammals)!
:::

---
# mRNA Decay Machinery: Deadenylation, Decapping &amp; Exosome

:::matrix { .cards .compact cols="1fr 1fr 1fr" gap="14px" }
[[0,0]]{ .blue }
#### 1. Deadenylation &amp; `5' → 3'` Decay
![Eukaryotic mRNA degradation via deadenylation, decapping, and exonucleases](lecture_04_transcribing_the_message/images/tb_cooper_fig8_25_mrna_decay.png){ width=78 center }
<p class="credit">Poly(A) shortening bifurcates into decapping + 5'→3' decay or 3'→5' decay (Cooper 8th Ed., Fig. 8.25).</p>

- **Rate-limiting step:** `CCR4–NOT` &amp; `Pan2–Pan3` shorten the poly(A) tail, breaking the `PABPC`–`eIF4G` closed loop.
- **`Lsm1–7` + `Dcp1/Dcp2`** strip the `5'` $m^7\text{G}$ cap, exposing a `5'-P` for processive **`Xrn1`** (`5' → 3'`) exonuclease digestion.
- Dominates bulk yeast &amp; mammalian mRNA turnover.

[[0,1]]{ .orange }
#### 2. `3' → 5'` Exosome &amp; Surveillance
![3D structure and cartoon schematic of eukaryotic RNA exosome barrel threading RNA](lecture_04_transcribing_the_message/images/tb_lehninger_fig26_28_exosome.png){ width=72 center }
<p class="credit">Eukaryotic exosome helicase/ATPase cap threading unfolded RNA into its 3'→5' nuclease core (Lehninger 8th Ed., Fig. 26-28).</p>

- **Barrel architecture:** A 9-subunit central ring channels unfolded RNA from `Ski`/`TRAMP` helicases into catalytic `Dis3`/`Rrp6` (`3' → 5'`).
- **Nuclear &amp; cytoplasmic QC:** Destroys unspliced pre-mRNAs, cryptic unstable transcripts (`CUTs`), and `NMD` / nonstop-decay targets.
- Balances `Xrn1` whenever decapping is blocked.

[[0,2]]{ .purple }
#### 3. Metazoan `miRNA / RISC` Control
![miRNA-loaded RISC binding 3' UTR to inhibit translation and trigger deadenylation](lecture_04_transcribing_the_message/images/tb_cooper_fig10_15_mirna.png){ width=64 center }
<p class="credit">RISC–miRNA annealing to 3' UTR represses initiation and recruits deadenylases (Cooper 8th Ed., Fig. 10.15).</p>

- **Seed pairing (`nt 2–8`):** `Ago2`/`RISC` docks on `3'` UTRs, blocks `eIF4A`, and recruits **`CCR4–NOT`** to accelerate deadenylation &amp; decay.
- **`AU`-rich elements (`AREs`):** Motifs (`AUUUA`) in `3'` UTRs bind `TTP`/`HuR` to tune half-life by `>10×`.
- **Yeast note:** *S. cerevisiae* evolutionarily lost RNAi/miRNAs—relying on `RBP`s and `CCR4–NOT`/`Xrn1` directly!
:::

---
# Pillar 5: Transcription — Bursting &amp; Two-State Promoters

:::matrix { cols="65/35" gap="5px" }
[[0,0]]

:::matrix{cols="70/30"}
[[0,0]]
![Two-state telegraph promoter states and transition weights](lecture_04_transcribing_the_message/images/tb_phillips_fig19_36_twostate.png){ width=100}
<p class="credit">Two-state telegraph promoter switching between active and inactive states at rates k₊ and k₋ (Phillips et al., 2nd Ed., Fig. 19.36).</p>
[[0,1]]
![Single-cell transcriptional bursts and yeast MDN1 vs PDR5 mRNA distributions](lecture_04_transcribing_the_message/images/tb_phillips_fig19_33_bursting.png){ width=100 }
<p class="credit">Bursting dynamics &amp; yeast single-cell mRNA counts: constitutive MDN1 fits Poisson (D), whereas bursty PDR5 is super-Poisson Gamma/NB (E) (Phillips 2nd Ed., Fig. 19.33).</p>
:::

### Why Gene Expression Is Rarely Pure Poisson ($F > 1$)
- **Constitutive (1-state) promoter:** If Pol II initiated at a strictly constant rate $k_{\text{syn}}$, steady-state mRNA counts would follow a **Poisson distribution** with variance equal to the mean:
  $$\text{Fano factor } F = {\sigma^2}/{\mu} = 1$$
- **Two-state telegraph model:** Real eukaryotic promoters stochastically toggle between chromatin-closed (`OFF`) and TF-bound (`ON`) states at rates $k_{\text{on}}$ and $k_{\text{off}}$:

[[0,1]]
  $$\text{OFF} \underset{k_{\text{off}}}{\overset{k_{\text{on}}}{\rightleftharpoons}} \text{ON} \xrightarrow{\;k_{\text{syn}}\\;} \text{mRNA} \xrightarrow{\\;\gamma\\;} \varnothing$$
- **Transcriptional bursts:** During each `ON` window, Pol II fires a train of $b = k_{\text{syn}} / k_{\text{off}}$ transcripts (**mean burst size**), inflating variance into a **super-Poisson / Negative Binomial** distribution:
  $$F = 1 + \frac{k_{\text{syn}}\\,k_{\text{off}}}{(k_{\text{on}} + k_{\text{off}})(k_{\text{on}} + k_{\text{off}} + \gamma)}$$
  $$\xrightarrow{\\;k_{\text{off}} \gg k_{\text{on}}, \gamma\\;}\\; 1 + b > 1$$
- **Real yeast proof (`Fig. 19.33 D–E`):** Constitutive yeast **`MDN1`** matches Poisson, whereas regulated **`PDR5`** exhibits heavy right-tail bursting fit only by a **Gamma / Negative Binomial**!
:::

---
# Intrinsic vs. Extrinsic Noise: Bulk RNA-Seq Is Negative Binomial

:::matrix { cols="46/54" gap="24px" }
[[0,0]]
![Two-color YFP/CFP Elowitz experiment decomposing intrinsic and extrinsic noise](lecture_04_transcribing_the_message/images/tb_alon_figd2_noise.png){ width=75 }
<p class="credit">Elowitz two-color reporter assay separating gene-specific intrinsic noise from global cell/culture extrinsic noise (Alon 2nd Ed., Fig. D.2).</p>
![Negative Binomial CV squared decomposition for GSE135568 yeast replicates](lecture_04_transcribing_the_message/images/part1_nb_variance_decomposition.png){ width=83 }
<p class="credit">GSE135568 variance decomposition (α = 0.014): above μ* = 1/α ≈ 71 reads, biological dispersion dominates technical Poisson shot noise.</p>

[[0,1]]
### Deriving the `PyDESeq2` Variance Law (`Homework Q5`)
- **Why pooling millions of cells still leaves large variance:** Single-cell intrinsic bursting averages out across $10^7$ yeast cells in a bulk tube, but **macroscopic extrinsic variation** between biological replicate flasks (cell-cycle phase, dissolved $\ce{O_2}$, temperature micro-gradients, extraction efficiency) introduces a **multiplicative Gamma fluctuation** in true expression rate:
  $$\Lambda_{ij} = \mu_{ij}\,\eta_{ij}, \qquad \mathbb{E}[\eta_{ij}] = 1, \quad \operatorname{Var}(\eta_{ij}) = \alpha_i$$
- **Compounding with sequencing shot noise** ($K_{ij} \mid \Lambda_{ij} \sim \operatorname{Poisson}(\Lambda_{ij})$) yields the exact **Gamma–Poisson = Negative Binomial** quadratic variance law:
  $$\operatorname{Var}(K_{ij}) = \mu_{ij} + \alpha_i\\,\mu_{ij}^2 \quad\Longleftrightarrow\quad \operatorname{CV}^2 = \alpha_i + {1}/{\mu_{ij}}$$
- **Practice 4 `GSE135568` proof (`88%` overdispersed!):**
  - Median yeast dispersion $\alpha \approx 0.014$ ($\sqrt{\alpha} \approx 11.8\\%$ biological CV) $\implies$ crossover $\mu^* = 1/\alpha \approx 71$ reads!
  - Below `71` reads (`YIL100W`, $\mu=5$), deeper sequencing cuts shot noise; **above `71` reads (`HSP104`, `SSA1`), doubling depth barely shrinks error—ONLY adding biological replicates cuts $\operatorname{SE} \propto 1/\sqrt{n}$!**
:::

---
# mRNA Turnover Kinetics &amp; Negative Binomial Noise

<div style="float: right; width: 67%; margin: 4px 0 12px 24px;">
  <iframe src="lecture_04_transcribing_the_message/demo/transcription_turnover_noise_lab.html" title="mRNA Turnover Kinetics and Negative Binomial Overdispersion Lab" style="width: 100%; height: 700px; border: 1px solid var(--border-color); border-radius: 10px; background: var(--secondary-bg); display: block;"></iframe>
</div>

### Guided Exploration
- **Tab 1 (`Birth–Death mRNA Kinetics`):**
  - Click **`HSP12 (560×)`** vs. **`LEU1 / RP ↓`**: see how fast yeast decay ($t_{1/2} = 8\text{–}12\text{ min}$) enables huge shifts within **`20 min`**.
  - Click **`Stable Mammalian` ($t_{1/2} = 4\text{ h}$)**: even with a `94%` transcription shutoff, only `5.6%` of the transition completes in `20 min` (`log₂FC = -0.08`)!
  - Verify **Alon's Theorem**: sliding $k_{\text{syn}}$ changes steady state, *never* the half-time $t_{1/2} = \ln 2 / \gamma$.
<button class="demo-btn" style="position:absolute; top:700px;  left:500px" onclick="window.open('lecture_04_transcribing_the_message/demo/transcription_turnover_noise_lab.html', '_blank')">Open Fullscreen ↗</button>
- **Tab 2 (`Negative Binomial vs. Poisson Noise`):**
  - Compare **`YIL100W` ($\mu = 5$, shot-noise dominated)** against **`HSP104` ($\mu = 7{,}000$, Fano $\approx 99\times$)** and **`SSA1` ($\mu = 40{,}000$)**!
  - Check the right bar chart (**Homework Q5**): at $\mu = 7{,}000$, doubling sequencing depth trims SE by **`< 0.5%`**, while doubling biological replicates cuts SE by **`29.3%`**!

---
# Pillar 6: *S. cerevisiae* Genome &amp; Proteotoxic Heat Stress (`30 °C → 39 °C`)

:::matrix { cols="42/58" gap="24px" }
[[0,0]]
![Hsp70 and Hsp40 ATP-driven molecular chaperone folding preventing lethal protein aggregates](lecture_04_transcribing_the_message/images/tb_lehninger_fig4_28_hsp70.png){ width=84 center }
<p class="credit">ATP-driven Hsp70/Hsp40 chaperone cycle rescuing unfolding intermediates from lethal hydrophobic aggregates (Lehninger 8th Ed., Fig. 4-28).</p>

[[0,1]]
### Model Organism Anatomy &amp; Biophysics of Thermal Shock
- **Why *S. cerevisiae* is the ideal bulk RNA-seq benchmark:**
  - Compact **`12 Mb`** genome across **`16` chromosomes (`A–P`)**, `~38%` GC, **`7,126` ORFs**, and only **`~5%` intron-containing genes** $\implies$ virtually zero isoform ambiguity (`1` transcript $\approx$ `1` gene).
  - **Decoding systematic ORF IDs (`Practice 4`):** e.g., **`YLL026W`** (`HSP104`) = **Y**east, Chr XII (**L**), **L**eft arm, ORF **`026`**, **W**atson (`+`) strand (`C` = Crick `-` strand).
- **The Proteotoxic Trigger (`30 °C` $\to$ `39 °C`):**
  - Marginal folding stability ($\Delta G_{\text{fold}} \approx -5\text{ to }-15\text{ kcal/mol}$) means a `+9 °C` shift partially unfolds nascent and thermolabile proteins, exposing sticky hydrophobic cores that nucleate **toxic, irreversible aggregates**.
- **The Molecular Thermostat (`Hsp70`–`Hsf1` Titration Switch):**
  - At `30 °C`, constitutive **`Hsp70` (`Ssa1`)** binds and inhibits nuclear **Heat Shock Factor 1 (`Hsf1`)**.
  - At `39 °C`, misfolded client proteins **titrate `Ssa1` off `Hsf1`** $\implies$ freed `Hsf1` trimers bind **Heat Shock Elements (`HSE`)** and fire massive chaperone transcription within **`< 5 min`**!
:::

---
# The Yeast Dual Environmental Stress Response (`GSE135568`, `20 min`)

:::matrix { cols="48/52" gap="24px" }
[[0,0]]
![GSE135568 yeast acute heat-shock PyDESeq2 log2 fold-change profile](lecture_04_transcribing_the_message/images/part1_yeast_hs_esr_profile.png){ width=98 center }
<p class="credit">Actual Practice 4 (GSE135568) PyDESeq2 results: 2,425 DE genes (34% of yeast ORFs, padj &lt; 0.05; 355 up, 283 down at |log₂FC| &gt; 1).</p>

> **Low-Count Shrinkage Warning (`YIL100W`):** With `baseMean = 5` reads, raw `log₂FC = +1.16` (`lfcSE = 1.07`) is pure Poisson shot noise—`PyDESeq2` Empirical Bayes shrinks it to **`+0.21`**!

[[0,1]]
### Two Coordinated Arms Reallocate `~60%` of Cellular Capacity
1. **Arm 1 — Rapid Proteostasis &amp; Membrane Defense (UP):**
   - **`Hsf1` (`HSE` promoters):** Fires core $\ce{ATP}$-dependent chaperones—**`SSA4`** (`+6.47`, `89×`, inducible Hsp70), **`HSP104`** (`+3.47`, `11×`, `AAA+` disaggregase threading aggregates apart—**Practice 4 Control #1**), **`HSP82`** (`+3.45`, `11×`, Hsp90), and **`SSA1`** (`+2.59`, `6×`, constitutive Hsp70—**Control #2**).
   - **`Msn2 / Msn4` (`STRE` promoters):** Triggered via PKA inactivation, unleashing membrane-stabilizing **`HSP12`** (`+9.12`, **`560×`**!) and holdase **`HSP26`** (`+7.45`, **`175×`**) plus trehalose synthesis.
2. **Arm 2 — Acute Growth &amp; Biosynthesis Shutdown (DOWN):**
   - **`TORC1` / `PKA` inhibition** halts **ribosomal protein (`RP`)**, **ribosome biogenesis (`RiBi`)**, and **amino-acid biosynthesis** (**`LEU1`**, `-2.80`, `0.14×`), freeing Pol II and $\ce{ATP}$ for emergency refolding.
   - Only yeast's rapid mRNA turnover ($t_{1/2} \approx 8\text{--}15\text{ min}$) lets these transcripts drop `4–7×` within **`20 min`**!
:::

---
# Traceability Map: Biological Mechanisms $\to$ Bulk RNA-Seq Engineering

:::matrix {cols="1fr"}
[[0,0]]{ .dense }
| Part 1 Biological Mechanism | Part 2 Wet-Lab Consequence | Part 3 Algorithmic / Statistical Model | Practice 4 (`GSE135568`) Proof |
| :--- | :--- | :--- | :--- |
| **Ribose $2'\text{-}\ce{OH}$ self-hydrolysis** | `-80 °C`, RNase-free workflow, **`RIN` QC**; degraded RNA causes `3'` bias | Length &amp; fragment-bias modeling (`eff_length` in `kallisto`) | High-`RIN` poly(A) yeast libraries yield uniform ORF coverage |
| **Mass budget (`80–85%` rRNA, `1–5%` mRNA)** | Mandatory **`oligo-dT` poly(A) capture** or **Ribo-Zero rRNA depletion** | `kallisto` indexes Pol II transcriptome (`7,126` ORFs) | Poly(A) captures mRNA cleanly; misses histones &amp; `circRNAs` (**HW Q2**) |
| **Antisense &amp; overlapping Pol II transcription** | **dUTP / TruSeq stranded** library prep preserves template strand | Strand-specific k-mer matching (`--rf-stranded`) | Distinguishes `W` (Watson) vs. `C` (Crick) dense yeast ORFs |
| **Splicing (`GU–AG`) &amp; alternative isoforms** | Short `100–150 bp` reads span exon junctions &amp; shared exons | **Transcriptome de Bruijn graph (`kallisto`) + EM** across equivalence classes | Yeast has `~5%` intron genes (`1` transcript $\approx$ `1` gene) vs. human `>95%` |
| **$10^5\times$ dynamic range (`SSA1` `310k` reads)** | **NEVER run `samtools markdup`** (destroys true expression!) | **Median-of-Ratios** size factors (`ERCC` spike-ins if global shift) | `SSA1` (`310k` reads) collides naturally; `YIL100W` (`5`) needs LFC shrinkage |
| **Birth–death turnover ($t_{1/2} = \ln 2/\gamma$)** | Bulk RNA-seq captures **standing stock** ($k_{\text{syn}}/\gamma$), not nascent rate | `log₂FC` at `20 min` reflects both synthesis &amp; decay speed | Fast yeast turnover clears **`LEU1` (`-2.80`)** &amp; `RP`s within `20 min` |
| **Bursting + extrinsic flask variation** | **Biological replicates (`n ≥ 3`) beat deeper sequencing** (**HW Q5**) | **Negative Binomial GLM** ($\operatorname{Var} = \mu + \alpha\mu^2$) + **Empirical Bayes** | **`88%`** of WT yeast genes overdispersed ($\alpha \approx 0.014$, $\mu^* \approx 71$) |
| **`Hsp70`–`Hsf1` &amp; `Msn2/4` heat-shock switch** | `30 °C` WT vs. `39 °C, 20 min` HS (`3 vs. 3` paired design) | Wald test + Benjamini–Hochberg `padj < 0.05` | **`HSP12` (`560×`), `HSP104` (`11×`), `SSA1` (`6×`)**, `2,425` DE genes (`34%`) |
:::

---
# Summary: Biological Foundations of Bulk RNA-Seq

:::matrix { .cards cols="1fr 1fr 1fr" gap="16px" }
[[0,0]]{ .blue }
#### 1. Transient, Spliced &amp; Skewed Pools
- Ribose **$2'\text{-}\ce{OH}$** makes RNA labile (`RIN` QC &amp; `3'` bias).
- Pol I/III **`rRNA`/`tRNA` occupy `>95%`** of mass $\implies$ poly(A) capture or rRNA depletion is mandatory.
- Pol II **CTD phosphorylation** couples initiation to `5'` capping, `GU–AG` splicing, and `3'` polyadenylation.
- **$10^5\times$ dynamic range** forbids DNA-style PCR deduplication and creates compositional normalization traps.

[[0,1]]{ .orange }
#### 2. Turnover Speed &amp; Overdispersion
- Steady-state mRNA equals **$k_{\text{syn}}/\gamma$**, while response speed $t_{1/2} = \ln 2/\gamma$ depends **exclusively on decay rate $\gamma$**.
- `CCR4–NOT` deadenylation $\to$ `Dcp1/2` + `Xrn1` (`5'→3'`) and Exosome (`3'→5'`) control half-lives.
- Promoter **bursting** + **extrinsic replicate variation** yield **Negative Binomial** counts ($\operatorname{Var} = \mu + \alpha\mu^2$) $\implies$ **biological replicates beat depth** once $\mu > 1/\alpha$.

[[0,2]]{ .green }
#### 3. Yeast Heat Shock (`GSE135568`)
- Compact *S. cerevisiae* (`12 Mb`, `7,126` ORFs, `~5%` introns) eliminates metazoan isoform clutter.
- Acute `39 °C` proteotoxicity titrates `Ssa1` off **`Hsf1`**, firing **`HSP12` (`560×`), `HSP26` (`175×`), `SSA4` (`89×`), `HSP104` (`11×`), `SSA1` (`6×`)**.
- Simultaneous `TORC1`/`PKA` shutdown clears **`LEU1` (`-2.80`)** and ribosomal mRNAs in **`20 min`**.
:::

> **Transition to Part 2 (Instrumental Methods):** Knowing that `mRNA` is `1–5%` of total RNA, chemically fragile, polyadenylated at its `3'` end, stranded, and spans `5` orders of magnitude, how do we **purify, preserve strand orientation, convert to cDNA, and sequence it without destroying quantitative accuracy**?

---
# Reference Textbooks &amp; Primary Sources (Part 1)

:::matrix { cols="1fr 1fr" gap="22px" }
[[0,0]]
### Core Textbooks (Figures &amp; Mechanisms)
1. **Nelson, D. L. &amp; Cox, M. M.** *Lehninger Principles of Biochemistry*, 8th Ed. (Macmillan / W. H. Freeman, 2021) — Ch. 4 (`Fig. 4-28` Hsp70/Hsp40), Ch. 8 (`Fig. 8-8` RNA hydrolysis), Ch. 26 (`Figs. 26-9, 26-10, 26-13, 26-16, 26-18, 26-20, 26-28`).
2. **Brown, T. A.** *Genomes*, 5th Ed. (CRC Press / Garland Science, 2023) — Ch. 12: *Transcriptomes* (`Figs. 12.14, 12.19, 12.29, 12.36`).
3. **Cooper, G. M.** *The Cell: A Molecular Approach*, 8th Ed. (Oxford University Press, 2019) — Ch. 8 (`Figs. 8.17, 8.25` splicing &amp; mRNA decay), Ch. 10 (`Fig. 10.15` miRNA/RISC).
4. **Lodish, H., Berk, A., Kaiser, C. A., et al.** *Molecular Cell Biology*, 9th Ed. (Macmillan, 2021) — Ch. 3 (Chaperones), Ch. 8–9 (Pol II Transcription &amp; Post-Transcriptional Gene Control).

[[0,1]]
### Systems Biology &amp; Primary Benchmark Literature
5. **Phillips, R., Kondev, J., Theriot, J. &amp; Garcia, H. G.** *Physical Biology of the Cell*, 2nd Ed. (Garland Science, 2013) — Ch. 19 (`Figs. 19.33, 19.36` two-state telegraph promoter &amp; yeast `MDN1`/`PDR5` bursting).
6. **Alon, U.** *An Introduction to Systems Biology: Design Principles of Biological Circuits*, 2nd Ed. (CRC Press, 2019) — Ch. 1 (`Fig. 1.6` Hill kinetics &amp; response time), Appendix D (`Fig. D.2` intrinsic vs. extrinsic noise).
- **Elowitz, M. B. et al.** (2002). Stochastic gene expression in a single cell. *Science*, 297, 1183–1186.
- **Zenklusen, D., Larson, D. R. &amp; Singer, R. H.** (2008). Single-RNA counting reveals alternative modes of gene expression in yeast. *Nat. Struct. Mol. Biol.*, 15, 1263–1271.
- **Gasch, A. P. et al.** (2000). Genomic expression programs in the response of yeast cells to environmental changes. *Mol. Biol. Cell*, 11, 4241–4257 (`GSE135568` benchmark).
:::

<!--
VERIFIED READ-ONLY TEXTBOOK MANIFEST (/data/BooksSorting/ — DO NOT MODIFY):
1. Хімія/Біохімія/Nelson D., Cox M., Lehninger principles of biochemistry, Ed.8.pdf
2. Біологія/Генетика/Brown T., Genomes.pdf
3. Біологія/Молекулярна біологія/Cooper G., The Cell. A Molecular Approach.pdf
4. Біологія/Молекулярна біологія/Lodish H., Berk A., Kaiser C., Krieger M., Bretscher A., Ploegh H., Martin K., Yaffe M., Amon A., Molecular Cell Biology.pdf
5. Біологія/Системна біологія/Phillips R., Kondev J., Theriot J., Garcia H., Physical Biology of the Cell.pdf
6. Біологія/Системна біологія/Alon U., An Introduction to Systems Biology. Design Principles of Biological Circuits.pdf
-->
