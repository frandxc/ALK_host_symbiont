# Results: Coral Host Transcriptome Under CO2 Acidification and Alkalinization
## A. millepora + C. goreaui Joint Reference Analysis

---

## 1. Host vs. Symbiont Transcriptomic Response

The bulk of the transcriptomic signal in this dataset originates from the **coral host (A. millepora)**. After joint-reference alignment, symbiont-mapped reads (C. goreaui) comprised a mean of **9.5%** of total mapped reads (range: 6.6–14.4%), with per-sample symbiont library sizes averaging ~1.5 million reads. While 27,788 symbiont genes passed the expression filter, no treatment effect was detected (0–2 DEGs across all contrasts at |LFC| ≥ 1, padj < 0.05). This likely reflects insufficient statistical power at the observed symbiont sequencing depth rather than a true biological lack of response; dedicated symbiont enrichment or higher sequencing depth would be needed to draw firm conclusions about symbiont transcriptomic responses.

In contrast, the **host transcriptome showed robust, treatment-specific differential expression** across all experimental contrasts (Table 1).

---

## 2. Host Transcriptome: Treatment-Specific DEG Profiles

A total of **38,598 host genes** passed the expression filter (≥5 counts in ≥4 samples). The number and directionality of differentially expressed genes (DEGs; |log2FC| ≥ 1, padj < 0.05) varied markedly across treatments (Fig. 2A):

- **CO2 acidification** (pH ~7.6): 1,356 DEGs (1,034 up / 322 down), representing a moderate transcriptomic response dominated by upregulation of pH-regulation, ion transport, and oxidative stress genes (mean LFC: CO2 vs Ctrl ion transport = +6.1)
- **Alk-NaOH** (pH ~8.6, NaOH only): **7,476 DEGs** — the largest response observed. Both up- (4,057) and down-regulated (3,419) genes contributed nearly equally, with broad involvement of ion transport (n=185), pH regulation (n=372), ECM remodeling (n=91), and immune pathways (n=86)
- **Alk-CaOH2** (pH ~8.6 + Ca²⁺ elevation): 980 DEGs — markedly fewer than Alk-NaOH despite an equivalent pH target, suggesting a fundamentally different cellular trajectory

The approximately **7.6-fold fewer DEGs in Alk-CaOH2 vs. Alk-NaOH** (both achieving equivalent pH ~8.6) is a central finding that motivated detailed dissection of the Ca²⁺-specific transcriptional program.

---

## 3. Ca²⁺ Exerts an Independent, Context-Specific Transcriptional Effect

### 3.1 Magnitude of the Ca²⁺-specific response

Direct comparison of **Alk-CaOH2 vs. Alk-NaOH** — controlling for the pH elevation that both treatments achieve — yielded **7,144 DEGs** (3,640 up / 3,504 down; Fig. 3A). This represents the largest pairwise contrast in the dataset, exceeding even the NaOH-vs-Control comparison in magnitude. The result demonstrates that Ca²⁺ supplementation (independent of pH per se) triggers a distinct and extensive transcriptional reprogramming of coral tissue.

Of these 7,144 Ca²⁺-effect DEGs, **3,616 were upregulated and 3,491 downregulated specifically in the NaOH-only context** (i.e., absent from the equivalent acidification background comparison). Only **24 upregulated and 13 downregulated genes were shared** with the CO2+Alk-CaOH2 vs. CO2+Alk-NaOH contrast — indicating that the Ca²⁺ transcriptional signature is fundamentally **context-dependent** and is largely suppressed in the context of prior CO2 acidification.

### 3.2 Functional modules activated by Ca²⁺

The Ca²⁺-effect DEGs (Alk-CaOH2 vs. Alk-NaOH) showed enrichment in several biologically coherent functional categories:

| Module | Ca vs NaOH DEGs | Mean LFC |
|--------|----------------|----------|
| Ion transport / Ca²⁺ signaling | 181 | -0.89 |
| ECM remodeling | 81 | -1.21 |
| pH regulation | 367 | -0.50 |
| Oxidative stress | 123 | +0.25 |
| Innate immunity | ~60 | mixed |

The negative mean LFC for ion transport and ECM modules reflects downregulation relative to NaOH-only conditions — that is, Ca²⁺ supplementation **attenuates the transcriptional overshoot** induced by NaOH alone (which raised pH without providing the Ca²⁺ substrate for biomineralization).

### 3.3 GO enrichment analysis

Upregulated genes in Alk-CaOH2 vs. Alk-NaOH were enriched for:
- **Nucleoside metabolic process** (GO:0009116; n=49, padj=2.1×10⁻¹⁹) — reflecting Ca²⁺-dependent nucleotide signaling and energy metabolism
- **Rho protein signal transduction** (GO:0007266; n=14, padj=0.030) — consistent with Ca²⁺-dependent cytoskeletal remodeling
- **Innate immune response** (GO:0045087; n=7, padj=0.034) — Ca²⁺ as immune second messenger
- **Glycosaminoglycan biosynthesis** (GO:0006024; n=7, padj=0.043) — ECM scaffold synthesis

These GO terms suggest Ca²⁺ activates a program of **cellular reorganization and matrix production** that is distinct from the stress-dominated transcriptional response to NaOH-only alkalinization.

---

## 4. CO2 Acidification Response

CO2 acidification (1,356 DEGs) activated a moderate but functionally coherent stress response:
- **pH regulation genes** (n=86, mean LFC=+5.0): dominated by carbonic anhydrases, v-type ATPases, and solute carriers — indicating active compensation for reduced pH
- **Ion transport** (n=41, mean LFC=+6.1): voltage-gated channels and Ca²⁺-ATPases upregulated, likely compensating for carbonate chemistry disruption
- **Oxidative stress** (n=25, mean LFC=+5.7): heat shock proteins, superoxide dismutases, and thioredoxins — consistent with metabolic stress and elevated ROS

Calcification genes were notably **downregulated** (n=4, mean LFC=-1.6), consistent with published observations of impaired biomineralization under ocean acidification.

---

## 5. Alkalinization vs. Acidification Remediation

When alkalinization was applied to CO2-acidified corals:
- **CO2+Alk-NaOH vs. Control**: 5,562 DEGs — a partial restoration, as some CO2-induced genes were reversed but others were further amplified
- **CO2+Alk-CaOH2 vs. CO2**: 286 DEGs — a more limited transcriptional shift compared to CO2+Alk-NaOH vs. CO2 (358 DEGs)

The **CO2+Alk-CaOH2 vs. CO2+Alk-NaOH** contrast (126 DEGs) — which isolates the Ca²⁺ effect against an acidification background — shows a markedly attenuated Ca²⁺ signature compared to the alkalinization-only context (7,144 DEGs). This **97% reduction in Ca²⁺-specific DEGs** under acidification conditions suggests that CO2 acidification fundamentally restructures the cellular state in a way that limits the transcriptional response to subsequent Ca²⁺ provision.

---

## 6. Functional Module Summary

The functional module analysis across all contrasts reveals several consistent patterns:

1. **Calcification genes are consistently downregulated** across all contrasts involving CO2 or NaOH-only alkalinization. CaOH2-treated corals show less calcification gene suppression, consistent with Ca²⁺ substrate availability for skeleton deposition.

2. **pH regulation is universally activated** — the magnitude is largest under CO2 (mean LFC=+5.0) and substantially attenuated under CaOH2 alkalinization (mean LFC=+1.3 vs. Control), suggesting Ca²⁺ helps restore acid-base homeostasis.

3. **ECM remodeling is specifically Ca²⁺-responsive** — 81 ECM genes are differentially expressed between CaOH2 and NaOH treatments. Ca²⁺ is a cofactor for multiple collagen-modifying enzymes, consistent with a role in skeletal matrix assembly.
