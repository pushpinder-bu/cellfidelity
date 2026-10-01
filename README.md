# cellfidelity

**Fidelity scores for engineered cells are pseudoreplicated.**

Comparing iPSC-derived cells to primary tissue in a single-cell embedding is now
routine, and the comparison is almost always made at the level of the cell. But
the cells within one differentiation share a genetic background, a batch draw
and a protocol run. They are not independent replicates of the question being
asked, which is about the *protocol*, not about one dish.

On simulated data where the engineered lines have **no biological gap at all** --
they differ from primary cells only by a batch draw, exactly as a real
differentiation does -- the two analyses disagree completely:

| test | n | p-value | verdict |
|---|---|---|---|
| naive, cells as replicates | 2,000 cells | **3.7 × 10⁻²⁶³** | "highly significant fidelity gap" |
| line-level, lines as replicates | 5 lines | 0.60 | nothing here |

The naive test is not wrong about its own question. Pooled engineered cells
genuinely do differ from the reference — every differentiation does. It is
answering *"is this dish different from primary tissue"* and reporting the
answer as if it were *"is this protocol less faithful than primary tissue"*.

Reproduce it: `python analysis/01_pseudoreplication.py`

## What this repository provides

1. **A line-level test** that treats the independent line or differentiation as
   the replication unit, with a null built at the same level, and that refuses
   to return a verdict below three lines.
2. **A held-out-study null**, so a perfect score means "indistinguishable from a
   genuine primary cell observed in a study the reference has never seen"
   rather than an arbitrary distance threshold.
3. **An off-target / out-of-distribution fraction**, the most batch-robust of
   the readouts.
4. **A harness that runs all of the above under five representations**, because
   which embedding you choose changes the answer (see below).

## Where this sits relative to published work

This is not the first attempt to score engineered-cell fidelity, and the
batch-confound framing is the field's working consensus, not a new insight.

| work | what it already does |
|---|---|
| [Fujii et al., PNAS 2026](https://doi.org/10.1073/pnas.2520482123) | foundation-model fidelity scoring of in vitro cultures vs biopsies |
| [HOCA / HLOCA, Xu et al., Nat Genet 2025](https://doi.org/10.1038/s41588-025-02182-6) | endoderm organoid atlas incl. iPSC lung, on/off-target % and distance-to-atlas |
| [HNOCA, He et al., Nature 2024](https://doi.org/10.1038/s41586-024-08172-8) | organoid-to-primary mapping with per-cell-type presence scores |
| [PACNet, Stem Cell Reports 2023](https://doi.org/10.1016/j.stemcr.2023.06.008) | cross-study-comparable fidelity scoring for cell engineering |
| [kBET / scIB, Nat Methods 2022](https://doi.org/10.1038/s41592-021-01336-8) | null-based test for whether a difference exceeds batch variation |
| [Conformal scRNA-seq annotation, Bioinformatics 2025](https://doi.org/10.1093/bioinformatics/btaf521) | calibrated per-cell p-values with abstention on unseen types |

**The specific claim here is narrower and, as far as we can tell, unoccupied:**
that scores of this kind are routinely computed with the cell as the unit of
inference, that this inflates significance by hundreds of orders of magnitude,
and that the line-level alternative is both necessary and usually underpowered
with the data people actually have.

## Representations: the choice changes the answer

Three 2026 benchmarks found single-cell foundation models no better than, and
often worse than, HVG+PCA or scVI at assigning cells to reference types.
[VCBench](https://doi.org/10.64898/2026.06.18.733146) found **PCA+kNN beat every
foundation model on lung** — the tissue this repo targets. So the baselines are
first-class scorers here, not an appendix.

| representation | fit to data? | role |
|---|---|---|
| HVG + PCA | yes, refit per fold | headline scorer |
| scVI | yes, refit per fold | headline scorer |
| [scTOP](https://doi.org/10.1242/dev.201873) | no (projection onto reference basis) | headline scorer |
| UCE | no (frozen) | comparator |
| SCimilarity | no (frozen) | comparator |

Disagreement between them is a reportable result, not a problem to tune away.

**Atlas leakage is a live risk for the frozen models.** No foundation model
publishes a cell-level training manifest, and HLCA is in CELLxGENE, so UCE and
SCimilarity may have been trained on the very reference used to score against.
The PCA and scVI paths are immune to this, which is a further reason they lead.

## Status

**v0, synthetic data only.** The method is implemented and validated against
simulations with known ground truth. It has not been run on real data. Target
first application is iAT2 vs primary AT2; see `data/README.md`.

## A second finding worth knowing

Fitting a learned representation once on the full reference inflates query
fidelity: the held-out study shapes the basis while the query does not, so the
query is partially projected onto the reference manifold and scores 0.74 against
a true gap of 0.50. Refit per fold (`leave_one_study_out_fitted`). Frozen
pretrained embeddings are immune — the one clear advantage they have here.

## Install and run

```bash
uv venv .venv && uv pip install --python .venv/bin/python -e ".[dev]"
make test                                  # synthetic-data suite, CPU, ~30s
python analysis/01_pseudoreplication.py    # the headline result
make sim                                   # end-to-end demo
```

Core dependencies are numpy / scipy / scikit-learn / pandas only. Nothing needs
a GPU; UCE and SCimilarity embeddings are generated on a cluster and loaded via
`embeddings.Precomputed`.

## Honest limitations

- Everything is demonstrated on simulations, not real tissue.
- The line-level false-positive rate is estimated from a handful of replicate
  experiments and needs characterising properly.
- Power is poor at realistic effect sizes: a gap exactly as large as a typical
  between-study batch effect is detected in roughly half of 5-line experiments.
- The study-level null is bimodal when the reference has few studies.
- scVI and scTOP adapters are specified but not yet implemented.
- No perturbation prediction, by deliberate choice — see `ROADMAP.md`.

## License

MIT.
