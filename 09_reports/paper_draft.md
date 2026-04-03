# Paper Draft: Coral Transcriptomic Responses to Alkalinization and Ca²⁺ Supplementation

---

## Candidate Titles

1. **Calcium ions drive a distinct transcriptional program in reef-building corals beyond pH elevation: implications for ocean alkalinity enhancement**

2. **Decoupling pH and Ca²⁺ effects on coral gene expression reveals independent biomineralization pathways suppressed by ocean acidification**

3. **Ca²⁺-specific transcriptomic reprogramming in *Acropora millepora* under ocean alkalinity enhancement: a mechanistic study using CaOH₂ vs. NaOH treatments**

---

## Abstract (~230 words)

Ocean alkalinity enhancement (OAE) is a proposed carbon dioxide removal strategy that may simultaneously mitigate ocean acidification and promote coral calcification. However, alkalinity can be raised through chemically distinct pathways — for example, by adding NaOH (pH only) or Ca(OH)₂ (pH + Ca²⁺ elevation) — that may produce fundamentally different biological effects. Here, we characterize the transcriptomic responses of the reef-building coral *Acropora millepora* to CO₂ acidification, NaOH alkalinization, CaOH₂ alkalinization, and their combinations using a balanced design with six treatment groups (n = 4 each) and a joint-reference RNA-seq approach. We find that CaOH₂ and NaOH produce **profoundly different transcriptomic outcomes** despite targeting the same pH elevation. Direct comparison revealed **7,144 differentially expressed genes** between CaOH₂ and NaOH conditions — a larger contrast than any treatment-vs-control comparison. Ca²⁺-specific effects included upregulation of nucleoside metabolic processes, Rho GTPase signaling, and glycosaminoglycan biosynthesis, alongside selective attenuation of the ion transport and ECM remodeling overshoot induced by NaOH. Critically, the Ca²⁺-specific transcriptional signature was **nearly abolished under CO₂ acidification background** (126 vs. 7,144 Ca²⁺-effect DEGs), suggesting that prior acidification suppresses coral capacity to respond to Ca²⁺ availability. The symbiont (*Cladocopium goreaui*) transcriptome showed no significant treatment response, likely reflecting lower sequencing coverage. These results indicate that Ca²⁺ provision — beyond pH neutralization — is a biologically distinct intervention in coral alkalinization, with implications for OAE deployment strategies.

---

## Introduction (Key Points)

1. Ocean acidification threatens coral reef ecosystems by reducing carbonate ion availability and impairing calcification
2. Ocean alkalinity enhancement (OAE) proposed as dual intervention: removes CO₂ and may restore carbonate chemistry
3. Different alkalinity sources (NaOH, CaOH₂, lime, olivine) have different chemical compositions — Ca²⁺ content varies
4. Prior work has not systematically disentangled pH effects from Ca²⁺ effects at the transcriptomic level
5. **Research question:** Does Ca²⁺ supplementation, beyond pH elevation, trigger a distinct and biologically meaningful transcriptional response in reef corals?

---

## Results

### Section 1: Experimental Design and Transcriptomic Quality

Twenty-four *Acropora millepora* samples from six treatment groups (n=4 each; Control, CO₂, Alk-NaOH, Alk-CaOH₂, CO₂+Alk-NaOH, CO₂+Alk-CaOH₂) were analyzed using joint-reference RNA-seq alignment against *A. millepora* (GCF_013753865.1) and *Cladocopium goreaui* (GCA_947184155.2). Principal component analysis of the host transcriptome (38,598 filtered genes) showed clear treatment-driven clustering along PC1 (42% variance), with no detectable batch effects between sequencing batches (ANOVA PC1~Batch, p = 0.62; Fig. 1A). Salmon quasi-mapping rates were consistent across samples (73–75%), and size factors showed low variation (CV = 7.7%).

### Section 2: Treatment-Specific DEG Profiles (Fig. 2)

[See result_text.md Section 2]

### Section 3: Ca²⁺ Independent Effects (Fig. 3)

[See result_text.md Section 3]

### Section 4: CO₂ and Remediation Responses

[See result_text.md Sections 4–5]

### Section 5: Functional Module Analysis (Fig. 4)

[See result_text.md Section 6]

---

## Discussion (Key Points)

### 5.1 Ca²⁺ as an independent biological signal
- The 7,144 DEGs between CaOH₂ and NaOH (same pH) cannot be explained by pH differences
- Ca²⁺ is a universal second messenger; its elevation would be expected to trigger widespread signaling
- Key pathways: Ca²⁺ → calmodulin → CaN/NFAT → gene expression changes in calcification, immunity, and metabolism
- ECM remodeling response is consistent with Ca²⁺ cofactor roles in procollagen processing (BMP1, PCPE)

### 5.2 The NaOH "overshoot" phenomenon
- NaOH-treated corals show 7.6× more DEGs than CaOH₂-treated corals at equivalent pH
- Hypothesis: NaOH alkalinization without Ca²⁺ creates a "Ca²⁺-depleted, high-pH" state that is physiologically abnormal for calcifying organisms
- This may represent a **cellular alarm response**: coral cannot deposit CaCO₃ despite high pH because Ca²⁺ is not bioavailable
- CaOH₂ resolves both components simultaneously, producing a more homeostatic response

### 5.3 Acidification suppresses Ca²⁺ responsiveness
- The near-zero Ca²⁺-specific signature under CO₂ background (126 vs. 7,144 DEGs) is the most surprising finding
- Possible mechanisms:
  a. CO₂ acidification may deplete intracellular Ca²⁺ stores, preventing signaling response to extracellular Ca²⁺
  b. Widespread transcriptional reprogramming under acidification may "use up" regulatory capacity
  c. pH-responsive gene networks may mask or override Ca²⁺-specific signals
- Implication for OAE: **corals already under acidification stress may benefit less from Ca²⁺ supplementation** than corals in ambient conditions

### 5.4 Symbiont transcriptomics: limitations and future directions
- 9.5% symbiont read fraction limits power for DE analysis
- Symbiont likely does respond — previous studies show Symbiodiniaceae pH sensitivity
- Recommend: (1) dedicated symbiont RNA enrichment, (2) higher sequencing depth, (3) cell-type specific methods

### 5.5 Implications for OAE deployment
- CaOH₂-based alkalinity (or similar Ca²⁺-releasing minerals) may produce fundamentally different biological outcomes than NaOH-based approaches
- From a coral perspective, Ca²⁺-delivering approaches may be preferable — or at minimum, distinct enough that biological testing of specific alkalinity sources is essential
- CO₂-acidified corals may need pH stabilization before Ca²⁺-dependent beneficial effects of OAE can be realized

---

## Figure Legends

**Figure 1.** Experimental design and transcriptome quality control.
(A) Principal component analysis of VST-normalized host transcriptome (A. millepora, 38,598 genes). Points colored by treatment condition; shapes indicate sequencing batch. PC1 explained 42% of variance and was significantly associated with Condition (ANOVA p = 0.001) but not Batch (p = 0.62).
(B) Sample-distance heatmap based on Euclidean distances of VST-transformed expression values. Column/row annotations indicate Condition and Batch. Samples cluster primarily by treatment group.

**Figure 2.** Transcriptome-wide differential expression overview.
(A) Number of significantly differentially expressed genes (|log2FC| ≥ 1, BH-adjusted p < 0.05) per contrast. Red: upregulated; blue: downregulated.
(B–C) Volcano plots for CO₂ vs. Control and Alk-NaOH vs. Control contrasts. Dashed lines indicate |log2FC| = 1 and padj = 0.05 thresholds. Top genes labeled by SwissProt description.

**Figure 3.** Ca²⁺-specific transcriptional effects.
(A) Volcano plot for Alk-CaOH₂ vs. Alk-NaOH (same pH target; Ca²⁺ effect). 7,144 DEGs identified.
(B) Volcano plot for CO₂+Alk-CaOH₂ vs. CO₂+Alk-NaOH (Ca²⁺ effect under acidification background). 126 DEGs identified.
(C) Gene set comparison: Ca²⁺-specific DEGs (present in A not B) vs. context-shared DEGs. 3,616 Ca²⁺-specific up, 3,491 Ca²⁺-specific down, 24 shared up, 13 shared down.
(D) DEG count comparison across all nine contrasts (lollipop plot).

**Figure 4.** Functional characterization of treatment responses.
(A) GO Biological Process enrichment bubble plot for key contrasts. Bubble size = gene ratio; color = -log10(padj).
(B) Functional module heatmap showing mean log2FC and DEG count (numbers in cells) across eight functional modules and seven contrasts. Color scale: blue = down, red = up.

**Figure 5.** Proposed mechanism of Ca²⁺-independent effects in coral under alkalinization (schematic diagram). Ca²⁺ addition activates ECM remodeling and calcification pathways; NaOH-only alkalinization triggers a broader stress/alarm response. CO₂ acidification suppresses Ca²⁺ responsiveness.

---

## Data Availability

- Raw count data: DESeq2 `dds_host.rds`, `dds_symb.rds` at `05_deseq2/`
- All DEG results: 9 contrasts × 2 organisms at `05_deseq2/host/` and `05_deseq2/symbiont/`
- Functional annotation: `07_annotation/host_annotation_full.tsv`
- Enrichment results: `07_annotation/enrichment/`
- Figures: `08_figures/` (PDF + PNG, 300 dpi)

---

## Methods (Key Points)

**Samples:** 24 *A. millepora* samples, 6 groups × 4 replicates (Scheme A balanced design, n=4 per group)

**Alignment:** Salmon v1.x quasi-mapping against joint *A. millepora* + *C. goreaui* reference transcriptome; `--validateMappings --gcBias --seqBias --numBootstraps 100`; mean mapping rate 73–75%

**Quantification:** tximport with `countsFromAbundance = "lengthScaledTPM"`, tx2gene from NCBI RefSeq GFF

**Differential expression:** DESeq2 v1.x; design `~ Batch + Condition`; pre-filter ≥5 counts in ≥4 samples; thresholds |log2FC| ≥ 1, BH-padj < 0.05

**Annotation:** NCBI gene2go (taxon 45264) providing GO terms for 65.4% of 41,860 transcripts; DIAMOND blastp against SwissProt for protein descriptions

**Enrichment:** clusterProfiler `enricher()` against GO BP and MF term sets; BH correction; pvalueCutoff = 0.05, qvalueCutoff = 0.2
