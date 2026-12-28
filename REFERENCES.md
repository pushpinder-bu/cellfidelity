# References

Verified against primary sources on 1 October 2026; NUDGE added 7 October 2026; CellGemma added 1 December 2026. Where a claim in the code or
docs rests on one of these, it is cited by name.

A prior-art search on 8-9 December 2026 added the entries marked *(Dec 2026)*.
Each carries its **read depth**, because several pages could only be read in
part: *full* means the whole text, *part* means roughly the first 40% verbatim
with the rest from a machine summary, *abstract* means the abstract only. Do not
cite a *part* or *abstract* entry for a claim about what a paper does **not**
contain without reading the rest.

## The pseudoreplication argument

- Dann E, et al. "Precise identification of cell states altered in disease using
  healthy single-cell references." *Nat Genet* 2023.
  [10.1038/s41588-023-01523-7](https://doi.org/10.1038/s41588-023-01523-7) —
  control-reference design is what makes deviation interpretable.
- Büttner M, et al. kBET, in Luecken MD, et al. "Benchmarking atlas-level data
  integration in single-cell genomics." *Nat Methods* 2022.
  [10.1038/s41592-021-01336-8](https://doi.org/10.1038/s41592-021-01336-8) —
  prior art for null-based "exceeds batch variation" testing.
- "Conformal inference for reliable single-cell RNA-seq annotation."
  *Bioinformatics* 41(10):btaf521, 2025.
  [10.1093/bioinformatics/btaf521](https://doi.org/10.1093/bioinformatics/btaf521)
  — calibrated per-cell p-values with abstention.

### The same argument, already made for iPSC lines *(Dec 2026)*

"Count lines, not cells" is not this repository's idea. What these do not
contain is a primary reference, a calibrated score, or anything about how many
*reference* studies a null needs.

- Germain P-L, Testa G. "Taming human genetic variability: transcriptomic
  meta-analysis guides the experimental design and interpretation of iPSC-based
  disease modeling." *Stem Cell Reports* 8:1784-1796, 2017.
  [10.1016/j.stemcr.2017.05.012](https://doi.org/10.1016/j.stemcr.2017.05.012).
  *Read: part.* "Using more than one iPSC clone per individual results in a
  major increase in spurious DEGs"; sensitivity "seemed to largely plateau after
  six individuals per group". Disease versus control, no primary comparator.
- Volpato V, Webber C. "Addressing variability in iPSC-derived models of human
  disease: guidelines to promote reproducibility." *Dis Model Mech*
  13:dmm042317, 2020.
  [10.1242/dmm.042317](https://doi.org/10.1242/dmm.042317). *Read: full body.*
  In a five-laboratory study "the laboratory of origin accounted for up to 60%
  of the captured variation". Recommends more individuals over more lines per
  individual.
- Ludwig TE, et al. "ISSCR standards for the use of human stem cells in basic
  research." *Stem Cell Reports* 18:1744-1752, 2023.
  [10.1016/j.stemcr.2023.08.003](https://doi.org/10.1016/j.stemcr.2023.08.003).
  *Read: Section 5 in full.* Recommendation 5.4.2: "If statistics are performed
  ... the experimental unit should be defined (what is n?)", and for disease
  comparisons "the experimental unit, or n, would be the number of healthy and
  diseased cell lines". **Question 2 of `REPORTING.md` restates this and must
  cite it.** The standards say models should be "benchmarked to native tissue"
  and give no guidance on how a transcriptomic comparison is scored or reported.
- Maas RGC, Denning C, Sluijter JPG. "Heterogeneity and optimal study design
  between cell lines in induced pluripotent stem cell-based cardiac disease
  modeling." 2026.
  [10.1093/stcltm/szag001](https://doi.org/10.1093/stcltm/szag001). *Read:
  part.* Meta-analysis of 21 studies with four or more lines; between-line SD
  often exceeds the effect size. No power curve.
- "A practical solution to pseudoreplication bias in single-cell studies."
  *Nat Commun* 2021.
  [10.1038/s41467-021-21038-1](https://doi.org/10.1038/s41467-021-21038-1).
  *Not read; title and DOI from a search result.* The general single-cell
  statement of the problem.

## Line x protocol designs, and where the variance sits *(Dec 2026)*

- **Naas J, Balmaña M, ... Esk C, Knoblich JA. "Quantitative profiling of human
  brain organoid cell diversity across four protocols and multiple cell lines."
  *Cell Reports* 44(9):116168, 2025.**
  [10.1016/j.celrep.2025.116168](https://doi.org/10.1016/j.celrep.2025.116168).
  Data GEO GSE277968. *Read: preprint main text; Methods not seen. The deposited
  object was read directly.* Eight lines x four protocols, the public crossed
  design. Their NEST-Score is per cell and measures line mixing in a
  neighbourhood; bulk variance partition gives time 39%, protocol 13%, line 8%.
  No additive model on a fidelity score and no primary-versus-primary baseline.
  **`analysis/21` uses this dataset**, and finds every 10x channel holds one
  protocol and the lines sit in three separate blocks, which the paper's main
  text does not state.
- Phipson B, et al. "Evaluation of variability in human kidney organoids."
  *Nat Methods* 2019.
  [10.1038/s41592-018-0253-2](https://doi.org/10.1038/s41592-018-0253-2).
  *Read: part; DOI from a summary.* Per-gene random-effects variance components:
  "the largest contribution to transcriptional variability was batch-to-batch
  variability", and comparisons between lines must be differentiated
  concurrently. The published form of "do not batch by lineage".
- Subramanian A, et al. "Single cell census of human kidney organoids shows
  reproducibility and diminished off-target cells after transplantation."
  *Nat Commun* 2019.
  [10.1038/s41467-019-13382-0](https://doi.org/10.1038/s41467-019-13382-0).
  *Read: part.* Four lines, two protocols, but the second protocol ran on one
  line, so the design is not crossed.

## Labels that depend on the company a cell keeps *(Dec 2026)*

- Vashagh A, Vashagh Y. "CohortHijack: Robustness of Single Cell Annotation to
  Companion Cell Removal." [arXiv:2608.05900](https://arxiv.org/abs/2608.05900),
  2026. *Read: full.* A cell's refined label flips when other cells are removed
  from the cohort and its own expression is untouched; mechanism isolated to
  kNN neighbourhood refinement; PBMC3K and Paul15 only. **Trap 12 as someone
  else's paper.** It does not involve a reference, engineered cells or a
  fidelity score; this repository's contribution is the size of the effect on
  one (a 69-point gap became 26).
- Reinuss H, Goldberger J, Kalisky T. "Robustness measures for cell type
  classification in single-cell RNA-seq datasets of kidney organoids." bioRxiv
  [10.64898/2026.09.20.752971](https://doi.org/10.64898/2026.09.20.752971),
  2026. *Read: full text, figures not seen.* A per-cell-type "classification
  stability score" from repeating label transfer after Poisson resampling of the
  query counts, shown for fetal kidney beside four organoid protocols. **The
  nearest thing to call stability.** It perturbs the query where call stability
  holds out reference studies; it reports no threshold, no separation between
  primary and engineered, and no inference; one reference of about 600 cells.

## Existing engineered-cell fidelity methods

- **Werner S & Gillis J. "Meta-analysis of single-cell RNA sequencing co-expression
  in human neural organoids reveals their high variability in recapitulating
  primary tissue." *PLoS Biology* 22(12):e3002912, 2024.**
  [10.1371/journal.pbio.3002912](https://doi.org/10.1371/journal.pbio.3002912)
  (preprint bioRxiv 2023.03.31.535112) — **the closest prior art to this
  repository's calibration.** Per-cell-type preserved-co-expression AUROC against
  a primary reference, with the reference distribution built
  leave-one-dataset-out across 36 primary datasets, and organoid scores reported
  as *the percentile within the primary tissue distribution*. That is the
  held-out-study null and the per-cell-type percentile, in print, for neural
  organoids. They do not formalise it — no named null, no Methods treatment of
  the percentile, no stated interpretation of 0.5 — but the measurement is
  theirs. Cite it as the precedent; do not claim the calibration as novel.

- **Fujii S, Espenschied ST, Anand V, et al. "Quantifying the fidelity of in
  vitro human cell culture systems using a biomedical foundation model." *PNAS*
  123(12):e2520482123, 2026.**
  [10.1073/pnas.2520482123](https://doi.org/10.1073/pnas.2520482123).
  *Read (Dec 2026): main text and Methods in full; SI not seen.* **The paper a
  reader will name first.** Its abstract says "Currently, there are no methods
  to quantitatively benchmark these systems" and proposes its framework "as a
  standard benchmarking methodology". Fidelity is "per-cluster labeling
  efficiency": the frequency of cells in a cluster given a label by a
  foundation-model classifier fine-tuned on the other dataset (biopsy-derived
  intestinal culture, 3 donors, against 6 biopsy donors). No
  primary-versus-primary baseline, no weak-model control, no simpler classifier,
  no abstention, and the ± on its numbers is not defined. It corresponds to this
  repository's on-target fraction without the calibration. **Do not write that
  nobody has proposed a fidelity benchmark.**
- Xu Q, Halle L, Hediyeh-zadeh S, et al. "An integrated transcriptomic cell
  atlas of human endoderm-derived organoids." *Nat Genet* 57:1201-1212, 2025.
  [10.1038/s41588-025-02182-6](https://doi.org/10.1038/s41588-025-02182-6).
  *Read (Dec 2026): part; the lung section from a summary only.* Percentage of
  on-target cells per organoid sample; similarity is "influenced by publication
  and stem cell source", so the two are confounded; no primary-versus-primary
  baseline found. Includes a lung organoid atlas of 52 samples from 13
  publications.
- He Z, et al. HNOCA human neural organoid cell atlas. *Nature* 2024.
  [10.1038/s41586-024-08172-8](https://doi.org/10.1038/s41586-024-08172-8).
  *Read (Dec 2026): part.* Spearman correlation of cell-type average profiles on
  transcription factors; the unit is cell type x protocol; no within-primary
  baseline found in the part read.
- Venkatesan S, Werner JM, Li Y, Gillis J. "Cell type-agnostic transcriptomic
  signatures enable uniform comparisons of neural maturation." *PLoS Biol*
  24(4):e3003757, 2026.
  [10.1371/journal.pbio.3003757](https://doi.org/10.1371/journal.pbio.3003757).
  *Read (Dec 2026): part.* A maturation clock from 13 fetal brain datasets,
  error 2.6 weeks. Bears on the maturity axis in `ROADMAP.md`, not on anything
  built here.
- Parikh S, ... Luecken MD, Theis FJ. "The Human Pancreas Cell Atlas defines a
  healthy reference framework for disease contextualization and translational
  benchmarking." bioRxiv
  [10.64898/2026.06.22.733853](https://doi.org/10.64898/2026.06.22.733853),
  2026. *Read (Dec 2026): part.* Calibrates distance against held-out healthy
  donors for disease cells — the same instinct as the held-out-study null — but
  its stem-cell-islet comparison reports per-cell SEM.
- Peng / Cahan. PACNet. *Stem Cell Reports* 2023.
  [10.1016/j.stemcr.2023.06.008](https://doi.org/10.1016/j.stemcr.2023.06.008)
- Kannan S, et al. Transcriptomic entropy as a batch-robust maturation score.
  *PLoS Comput Biol* 2021.
  [10.1371/journal.pcbi.1009305](https://doi.org/10.1371/journal.pcbi.1009305)
- Kanton S, et al. *Nature* 2019.
  [10.1038/s41586-019-1654-9](https://doi.org/10.1038/s41586-019-1654-9)
- Fleck JS, et al. VoxHunt. *Cell Stem Cell* 2021.
  [10.1016/j.stem.2021.02.015](https://doi.org/10.1016/j.stem.2021.02.015)

## Reporting standards that already exist *(Dec 2026)*

`REPORTING.md` sits beside these, not in place of them.

- "Minimum Information about Organoid Research (MIOR): a framework for
  reproducibility, interoperability, and translation." *Cell Organoid* 2025.
  [10.26599/CO.2025.9410020](https://doi.org/10.26599/CO.2025.9410020). *Read:
  the editorial in full; the supplementary checklist file not seen.* Six
  modules: project, source, characterisation and QC, culture, engineering,
  assay and data. The nearest item to fidelity asks for lineage markers to be
  reported. Nothing on comparison to a primary reference, the unit of
  replication, the number of lines, or power.
- ISSCR standards (Ludwig et al. 2023), above: the unit of replication.
- Brown ME, ... Lau KS, Gracz AD. "Current Practices and Considerations for
  Benchmarking Human Gastrointestinal Organoids." *Cell Mol Gastroenterol
  Hepatol* 20(10):101832, 2026.
  [10.1016/j.jcmgh.2026.101832](https://doi.org/10.1016/j.jcmgh.2026.101832).
  *Read: part.* A guiding-principles commentary that declines a universal
  framework ("best approached without reliance on universal frameworks"). It
  points to a companion article on reporting standards for gastrointestinal
  organoids that this search did not find.

## The datasets used here, and what their own papers already showed *(Dec 2026)*

- **Alysandratos KD, Garcia-de-Alba C, Yao C, ... Kotton DN. "Culture impact on
  the transcriptomic programs of primary and iPSC-derived human alveolar type 2
  cells." *JCI Insight* 8(1):e158937, 2023.**
  [10.1172/jci.insight.158937](https://doi.org/10.1172/jci.insight.158937).
  GEO GSE193716. *Read: part.* **The cycling continuum is theirs**: 0.1%, 18%
  and 66.5% of preculture primary, cultured primary and iPSC-derived AEC2s
  cycling, inversely related to maturation. Two donor lungs and one iPSC clone
  in the single-cell data. The paper does not partition the difference into
  culture and derivation; that split, on a calibrated scale, is what
  this repository adds.
- Alysandratos KD, et al. *Cell Reports* 2021.
  [10.1016/j.celrep.2021.109636](https://doi.org/10.1016/j.celrep.2021.109636).
  GEO GSE160801, the SFTPC I73T isogenic pair. *Not re-read in Dec 2026.*
- Habermann AC, et al. "Single-cell RNA sequencing reveals profibrotic roles of
  distinct epithelial and mesenchymal lineages in pulmonary fibrosis." *Sci Adv*
  6(28):eaba1972, 2020.
  [10.1126/sciadv.aba1972](https://doi.org/10.1126/sciadv.aba1972). GEO
  GSE135893. *Abstract, via PubMed.* 10 control and 20 fibrotic lungs; names the
  `KRT5-/KRT17+` population. **Source of every axis in the direction test.**
- Adams TS, et al. "Single-cell RNA-seq reveals ectopic and aberrant
  lung-resident cell populations in idiopathic pulmonary fibrosis." *Sci Adv*
  6(28):eaba1983, 2020.
  [10.1126/sciadv.aba1983](https://doi.org/10.1126/sciadv.aba1983). GEO
  GSE136831. *Abstract, via PubMed.* Names "aberrant basaloid" cells. **Not the
  dataset used here; do not attribute the KRT5-/KRT17+ label to it.**

## Reference mapping incumbents

- Lotfollahi M, et al. scArches. *Nat Biotechnol* 2022.
  [10.1038/s41587-021-01001-7](https://doi.org/10.1038/s41587-021-01001-7)
- Kang JB, et al. Symphony. *Nat Commun* 2021.
  [10.1038/s41467-021-25957-x](https://doi.org/10.1038/s41467-021-25957-x)
- Ergen C, et al. popV. *Nat Genet* 2024.
  [10.1038/s41588-024-01993-3](https://doi.org/10.1038/s41588-024-01993-3)
- Engelmann, et al. "Estimating uncertainty in reference-based cell type
  annotation." *Nat Genet* 2024.
  [10.1038/s41588-024-01995-1](https://doi.org/10.1038/s41588-024-01995-1)

Azimuth/Seurat `mapping.score` and Symphony confidence are explicitly relative,
not calibrated, with no recommended universal threshold.

## Embedding models

- Rosen Y, Roohani Y, Agrawal A, et al. "Universal cell embedding provides a
  foundation model for cell biology." *Nature* 656(8126):183-191, 8 July 2026.
  [10.1038/s41586-026-10689-z](https://doi.org/10.1038/s41586-026-10689-z) —
  ESM2-15B gene tokens, 1,280-d cell embedding, zero-shot, cross-species.
  Encoder-only with **no generative decoder**: it has a small MLP head used in
  pretraining to predict binary expressed/not-expressed for masked genes, but it
  cannot synthesize expression profiles, so it cannot do in-silico perturbation.
- Heimberg G, Kuo T, DePianto DJ, et al. SCimilarity. *Nature* 638:1085-1094,
  2025. [10.1038/s41586-024-08411-y](https://doi.org/10.1038/s41586-024-08411-y)
  — triplet + reconstruction loss, 128-d unit-normalised hypersphere, which is
  what makes its distances comparable across runs.
- Theodoris CV, et al. Geneformer. *Nature* 618:616-624, 2023.
  [10.1038/s41586-023-06139-9](https://doi.org/10.1038/s41586-023-06139-9) —
  rank-value encoding; in-silico deletion removes a gene from the rank encoding
  and measures cosine shift in the cell embedding.
- Yampolskaya M, Herriges MJ, Ikonomou L, Kotton DN, Mehta P. scTOP:
  physics-inspired order parameters for cellular identification and
  visualization. *Development* 150(21):dev201873, 2023.
  doi:10.1242/dev.201873.
  [10.1242/dev.201873](https://doi.org/10.1242/dev.201873) — parameter-free
  projection onto a reference basis. Souza & Mehta (Boston University),
  [arXiv:2602.16696](https://arxiv.org/abs/2602.16696), report it outperforming
  TranscriptFormer at ~10^4-10^6x less inference compute.

## Why foundation models are comparators here, not headline scorers

- Gaballa Y, Ahmed S, Abdelaal T. "Benchmarking single-cell foundation models in
  a zero-shot setting." bioRxiv, 3 Aug 2026.
  [10.64898/2026.08.03.739553](https://doi.org/10.64898/2026.08.03.739553) —
  scGPT, SCimilarity, UCE, TranscriptFormer: no FM systematically beat the HVG
  baseline on cell-type annotation; scVI best for human integration; UCE
  moderate and inconsistent.
- Weidener, et al. VCBench. bioRxiv, 18 June 2026.
  [10.64898/2026.06.18.733146](https://doi.org/10.64898/2026.06.18.733146) —
  **PCA+kNN exceeded every foundation model on lung, heart, kidney and brain**.
  Also flags that no FM publishes a cell-level training manifest, so atlas
  contamination is undetectable.
- Kedzierska KZ, Crawford L, Amini AP, Lu AX. "Zero-shot evaluation reveals
  limitations of single-cell foundation models." *Genome Biology* 2025.
  [10.1186/s13059-025-03574-x](https://doi.org/10.1186/s13059-025-03574-x) —
  Geneformer and scGPT zero-shot embeddings frequently worse than scVI and than
  HVG/PCA.
- DenAdel A, et al. "Evaluating the role of pre-training dataset size and
  diversity on single-cell foundation model performance." *Nat Methods*
  23(7):1447-1457, 2026.
  [10.1038/s41592-026-03120-y](https://doi.org/10.1038/s41592-026-03120-y) —
  no data scaling laws; a bigger model will not fix this.
- Xu, et al. CellBench-LS. bioRxiv, 1 Apr 2026.
  [10.64898/2026.04.01.714123](https://doi.org/10.64898/2026.04.01.714123) —
  the counterweight: FMs beat PCA/scVI on low-supervision clustering, with
  CellPLM and Nicheformer strongest. Does not include UCE or SCimilarity.

## Why perturbation prediction is out of scope

- Ahlmann-Eltze C, Huber W, Anders S. "Deep-learning-based gene perturbation
  effect prediction does not yet outperform simple linear baselines."
  *Nat Methods* 22:1657-1661, 2025.
  [10.1038/s41592-025-02772-6](https://doi.org/10.1038/s41592-025-02772-6) —
  benchmarked scGPT, scFoundation, scBERT, Geneformer, **UCE**, GEARS, CPA;
  linear baselines matched or exceeded all of them.
- Csendes G, et al. "Benchmarking foundation cell models for post-perturbation
  RNA-seq prediction." *BMC Genomics* 26, 2025.
  [10.1186/s12864-025-11600-2](https://doi.org/10.1186/s12864-025-11600-2) —
  beaten by the mean of training examples.
- Adduri A, et al. STATE. *Cell* 2026.
  [S0092-8674(26)00921-9](https://www.cell.com/cell/fulltext/S0092-8674(26)00921-9)
  — a perturbation-response model, not a fidelity-scoring embedding.
- Arc Institute Virtual Cell Challenge 2025 wrap-up: organisers report
  perturbation models "not yet consistently outperforming naive baselines";
  nearly all entries lost to baseline on MAE. VCC 2026 closed 5 Nov 2026;
  results not checked here.

### The exception, and why it is one (Dec 2026)

- Wang E, Mahmoudieh P, Zhou W, et al. "Predicting Transcriptional Responses to
  Diverse Perturbations with CellGemma." Google DeepMind / Google Research /
  UPenn technical report, 1 Dec 2026. Weights to be released Apache 2.0 at
  [huggingface.co/google/cellgemma-e4b](https://huggingface.co/google/cellgemma-e4b).
  **Not peer reviewed; Alphabet-funded, most authors Alphabet employees.**

**CellGemma is the first broad-coverage model to beat the population-mean
baseline**: 48.9% of achievable signal on Pearson Delta across 32 held-out
settings against 32.7% for mean-shift and 30.8% for the best published model
(TxPert), exceeding mean-shift on all 32 settings individually, with prospective
wet-lab validation (GPNMB modulators in thyroid carcinoma, perturbations absent
from training).

It is an exception rather than a refutation, for three reasons:

1. **It wins by conceding the baseline.** The model is handed the empirical
   population-mean shift as a prior and predicts only the cell-specific
   *residual*. Capacity goes to what the baseline cannot express. This is the
   idea; the scale is not.
2. **The rest of the field is unchanged in this same paper.** Seven of eight
   published models average below mean-shift. On DEG R-squared (k=20) six of
   seven score below the *unperturbed control* -- worse than predicting no
   change. Rhaister, a linear ALS decomposition, also beats mean-shift (42.9%
   vs 37.5% on its 13 applicable settings) and beats CellGemma on global DEG
   R-squared; it loses on *coverage*, being unable to run on unseen compounds,
   MoAs, genetic or clinical settings. The linear baselines were not beaten,
   they ran out of reach.
3. **49% is against a ceiling of empirical replicate agreement.** The winner
   recovers about half of what replicates agree on.

Pretraining corpora are **CZ CELLxGENE Discover and the Human Cell Atlas** plus
scBaseCount, so HLCA is in the training data and no cell-level manifest is
published -- the same leakage asterisk this file already records for UCE and
SCimilarity. Fine-tuning is 15,905 perturbations across 235 cell lines, and the
authors state the limitation plainly: training is concentrated in cancer cell
lines and immune cells, with broader tissue generalisation "insufficiently
characterized".

Two things in it are directly useful here regardless of the model:

- **Breadth beats depth, measured.** Holding architecture and compute fixed, 5%
  of the training mixture sampled at random already reaches 0.453 Normalized
  Recovery -- above every baseline trained on 100% -- and 20x more data buys
  0.036. Removing whole *perturbations* or whole *cell lines* hurts far more
  than removing the same volume at random, and on clinical patient-tumour
  contexts that gap widens with more data. Their conclusion is a study-design
  claim: expand condition diversity rather than sampling depth within
  conditions. **This is the same shape as `analysis/03`** -- lines buy
  resolution at 1/sqrt(n) with no saturation while reference studies stop paying
  at about seven -- from a completely different scale, and is citable as outside
  corroboration for the design argument.
- **They evaluate at the condition level, not the cell level.** Methods, section
  M.2.2 / M.3.3: "all benchmark metrics compare unordered condition-level
  distributions or population means rather than paired cell residuals." The
  correct instinct, stated without argument. That gap is what this project
  exists to fill.

It also extends the Cell2Sentence line below: CellGemma uses the same
rank-ordered cell sentence (top 1,000 genes) and fixes its tokenization problem
by adding 19,881 gene-native tokens to the Gemma 4 vocabulary, so a gene symbol
is one token rather than three or four sub-words.

## Mechanistic control as a separate school

The section above is about *data-driven* perturbation prediction — models that
learn a post-perturbation expression profile from Perturb-seq. Logic-model
control is a different school with different inputs, different outputs and
different failure modes, and the "deep models lose to linear baselines" critique
does not apply to it. It is cited here so the distinction is not lost.

- Brahmana F, Hopper C, Lee W, Cho K-H. "Uncovering minimal control of cell fate
  by natural dynamics." *PNAS* 123(38):e2604777123, 14 Sep 2026.
  [10.1073/pnas.2604777123](https://doi.org/10.1073/pnas.2604777123). Code:
  [github.com/chopper6/NUDGE](https://github.com/chopper6/NUDGE) (MIT) —
  **NUDGE**. Takes a hand-curated Boolean GRN and returns the minimal set of
  nodes whose state must be flipped for a *single time step* so the network's own
  update rules carry it to the target attractor. Outputs a discrete intervention
  set, not a transcriptome, so it is not measurable on the benchmarks that sank
  the deep models — and equally does not solve what those benchmarks measure.
  Key results: across 63 literature networks where single-node *permanent*
  control sufficed, only 8 produced neither deleterious effects nor de novo
  attractors; recovers 83% of minimal interventions vs IBMFA 59% and LDOI 53%
  across 552 control problems on 69 networks. Case studies recapitulate MESP1 in
  iPSC→cardiomyocyte, resolve the GATA1/GATA2 mast cell controversy as a timing
  and persistence effect, and recover M2a/b/c macrophage subtypes as
  self-reinforced motifs. Limits: requires the desired attractor to already exist
  in the uncontrolled dynamics; synchronous update only; all validation is
  post-hoc recapitulation.

Three terms from it are worth reusing regardless of whether we ever run the
method. **Temporary vs permanent intervention** — an in-silico knockout is a
permanent clamp, whereas directed differentiation is a sequence of transient
cues, so the operator and the biology do not match. **De novo attractor** — a
state produced by sustained forcing with no counterpart in the natural dynamics,
which is a named mechanistic candidate for a specific kind of off-target
identity. **Relative distance** — the minimum number of state flips needed to
leave the target basin, i.e. a robustness prior over candidate interventions.

## Why protocol-dose adjustment was abandoned (Oct 2026)

The proposal was to use dissociation-stress, ambient-RNA, cell-cycle and
mitochondrial programs as *negative control outcomes* (Lipsitch; proximal causal
inference) to estimate a per-sample protocol dose and adjust the fidelity
comparison for it. A prior-art search killed it on three counts.

**The control is falsified for engineered cells.** A negative control outcome
must be affected by the confounder and *not* by the exposure. Stress fails both
halves:

- Vértesy Á, et al. "Gruffi: an algorithm for computational removal of stressed
  cells from brain organoid transcriptomic datasets." *EMBO J* 41:e111118, 2022.
  [10.15252/embj.2022111118](https://doi.org/10.15252/embj.2022111118) — a
  stress signature present in **every** organoid sample and **no** fetal sample,
  across ~190,000 cells. The fetal tissue was dissociated too, so the program is
  a function of being an organoid, not of handling.
- Bhaduri A, et al. "Cell stress in cortical organoids impairs molecular subtype
  specification." *Nature* 578:142-148, 2020.
  [10.1038/s41586-020-1962-0](https://doi.org/10.1038/s41586-020-1962-0) —
  organoid stress **impairs cell-type specification**, and transplantation
  relieves both. Stress is causally upstream of the identity readout, so
  adjusting for it subtracts the fidelity deficit itself.

**The inference framework is not ours.**

- Du J-H, Roeder K, Wasserman L. "Assumption-Lean Post-Integrated Inference with
  Surrogate Control Outcomes." arXiv:2410.04996, 2024 — identification of direct
  effects from negative control outcomes in exactly the post-integration
  single-cell setting.
- Du J-H, et al. "Uncovering causal relationships in single-cell omic studies
  with causarray." *Brief Bioinform* 27:bbag175, 2026.
  [10.1093/bib/bbag175](https://doi.org/10.1093/bib/bbag175)

**The per-sample technical-dose design is published, in bulk.**

- Jaffe AE, et al. "qSVA framework for RNA quality correction in differential
  expression analysis." *PNAS* 114:7130-7135, 2017.
  [10.1073/pnas.1617384114](https://doi.org/10.1073/pnas.1617384114) — quality
  surrogate variables from degradation-susceptible genes, used as a per-sample
  dose. Structurally the same design with RNA degradation in place of protocol.

The negative-control-gene lineage it descends from: Gagnon-Bartsch & Speed
(*Biostatistics* 2012), RUVSeq (Risso, *Nat Biotechnol* 2014), SVA (Leek &
Storey), with single-cell descendants scone (Cole, *Cell Syst* 2019), scMerge
(Lin, *PNAS* 2019) and RUV-III-NB (Salim, *NAR* 2022). None has been applied to
engineered-vs-primary fidelity, but the machinery is mature and not novel.

Dissociation-artifact characterisation, for the stress signature itself:
van den Brink (*Nat Methods* 2017), O'Flanagan (*Genome Biol* 2019, the core
512-gene set), Marsh (*Nat Neurosci* 2022), Denisenko (*Genome Biol* 2020).

## Why "how close is it" is the wrong question (Oct 2026)

- **Seok J et al. "Genomic responses in mouse models poorly mimic human
  inflammatory diseases." *PNAS* 110(9):3507-3512, 2013.**
- **Takao K & Miyakawa T. "Genomic responses in mouse models greatly mimic human
  inflammatory diseases." *PNAS* 112(4):1167-1172, 2015.**
  Same data, opposite conclusions, differing in which genes were correlated.
  The canonical demonstration that a global cross-system similarity score is
  manipulable by gene-set choice, and the reason `STRATEGY.md` refuses a single
  scalar fidelity number as a deliverable. Note also that neither paper is how
  mouse models are actually validated -- that is done on whether an intervention
  transfers, which is the argument for response-based benchmarking.

## Perturbation-response benchmarking is a different literature

- **PerturBench (arXiv:2408.10609)**, **scArchon (*Genome Biol* 2026)**, and the
  systematic comparisons of single-cell perturbation response prediction
  (*Sci Adv* 2026; bioRxiv 2024.12.23.630036) all benchmark **models** that
  predict a post-perturbation profile. `STRATEGY.md` section 3 proposes
  comparing the measured responses of two **real systems** -- primary versus
  engineered cells given the same exposure -- which needs no model and is not
  touched by the critique that parked project 3. Do not conflate the two when
  searching for prior art.

## Cell2Sentence — assessed Oct 2026, representation adopted, model declined

- **Levine D et al. "Cell2Sentence: Teaching Large Language Models the Language
  of Biology."** bioRxiv 2023.09.11.557287; **"Scaling Large Language Models for
  Next-Generation Single-Cell Analysis"** (C2S-Scale), bioRxiv
  2025.04.14.648850. Code: https://github.com/vandijklab/cell2sentence

C2S writes a cell as a sentence: its genes listed highest-expressed first, top
~1,000, magnitudes discarded and recovered from rank afterwards at R^2 = 0.85.
Models run 410M to 27B parameters on Gemma 2 / Pythia; embeddings are
average-pooled last hidden states.

**The rank encoding was adopted** as `embeddings.RankPCA` -- ranks are largely
depth-invariant, which attacks a confound this project has and has not
discharged. Measured under 50% binomial thinning, cells move 0.855 population
widths under RankPCA against 1.293 under HVG+PCA.

**The model was declined, for three reasons that are about fit, not quality:**

1. *Embeddings are a by-product.* The paper evaluates them on one integration
   task (FOSCTTM), with no clustering or cell-type similarity benchmark. Every
   readout here is kNN distance, which assumes the geometry means something.
2. *Trap 6 is likely worse there.* LLM hidden states are anisotropic -- vectors
   crowd into a narrow cone. That geometry is exactly what collapsed the null's
   spread on UCE and gave the anchor n_spreads 1.68 +/- 7.19.
3. *Top-K truncation cuts the tail.* The headline readout is "this cell matches
   nothing". If aberrancy in engineered cells sits in lowly-expressed genes,
   keeping the top 1,000 discards the evidence for it.

Also: no published application of C2S to iPSC-versus-primary fidelity was found,
but "existing model, new domain" is thin novelty, and this project's contribution
is the inferential design rather than the choice of embedding.

**If a rank-based readout is wanted properly rather than cheaply, MetaNeighbor
is the better instrument** -- rank correlation scored as AUROC, so bounded in
[0,1] and immune to traps 5 and 6 by construction, purpose-built for
cross-dataset cell-type replicability, CPU-hours not GPU-days. See the
Werner & Gillis entry above; same group.
