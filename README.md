# cellfidelity

**Does an engineered cell actually resemble its primary counterpart, or does it
just differ from the reference the way any two labs differ from each other?**

A fidelity score computed as "distance from iPSC-derived cell to primary cell in
some embedding" is mostly a readout of protocol: dissociation, chemistry,
sequencing depth, donor, fresh vs frozen, the year the data was generated. This
repository does not try to remove that confound. It normalises against it.

> A query cell is scored by where it falls in the distribution of distances
> achieved by **genuine primary cells of the same type, from a study held out of
> the reference**. A perfectly faithful population scores Uniform(0, 1).
> Departure from uniformity is the fidelity gap, already in batch-calibrated
> units.

Three numbers are reported, never one:

| readout | question | robustness to batch |
|---|---|---|
| calibrated proximity | how far short does it fall? | moderate -- needs the null |
| maturation-axis position | in what direction? | moderate (see ROADMAP) |
| off-target / OOD fraction | is there anything here that isn't lung at all? | high |

## Status

**v0, synthetic data only.** The method is implemented and validated against
simulations with a known ground truth. It has not yet been run on real data.
The intended first application is iPSC-derived AT2 (iAT2) against primary AT2
from the Human Lung Cell Atlas; see `data/README.md`.

## What the simulations already showed

Two findings came out of validation before any real data was touched, and both
change how this kind of analysis has to be done.

**1. The unit of replication is the line, not the cell.**
A single differentiation carries a single batch draw, and the cell-level
fidelity score largely reports where that one draw happened to land. With the
true gap set to zero, independent simulated lines produced median scores with
a standard deviation of ~0.3, spanning 0.04 to 0.96, and 20-33% of them would
have been called a fidelity gap at any sensible cell-level threshold. Adding
cells does not help. Adding reference studies does not help. Only independent
lines or differentiations help. `cellfidelity.replication` implements the
line-level test; it refuses to return a verdict for n = 1.

**2. Fitting the representation on the reference inflates fidelity.**
With HVG+PCA fit once on the full reference, the held-out study contributes to
the basis while the query does not, so the query gets partially projected onto
the reference manifold and looks closer than it is -- 0.74 instead of 0.50 when
the true gap was zero. Refitting inside each fold fixes it
(`leave_one_study_out_fitted`). Frozen pretrained embeddings (UCE, SCimilarity)
never have this problem, since nothing is fit to either set. That is an
underrated argument for zero-shot models in this particular task.

## Install and run

```bash
uv venv .venv && uv pip install --python .venv/bin/python -e ".[dev]"
make test          # full suite on synthetic data, CPU, ~30s
make sim           # end-to-end demo with a known answer
```

Core dependencies are numpy / scipy / scikit-learn / pandas only, so the test
suite runs anywhere. `anndata` and `scanpy` are optional extras used only at the
I/O edges. UCE and SCimilarity embeddings are generated on a cluster and loaded
via `embeddings.Precomputed`; nothing in this package needs a GPU.

## Honest limitations

- Everything below is demonstrated on simulations, not real tissue.
- The study-level null is bimodal when the reference has few studies, which
  limits power. Many reference studies are not optional.
- False-positive rate at the line level is estimated from a handful of
  replicate experiments and needs characterising properly.
- The maturation axis is specified but not implemented (see `ROADMAP.md`).
- No perturbation prediction, by deliberate choice (see `ROADMAP.md`).

## Scope

In scope for v0: iAT2 vs primary AT2, four representations, the three readouts,
pre-registered validation. Explicitly out of scope: perturbation prediction,
variant effect prediction, other lineages, cross-species. `ROADMAP.md` records
why, and what it would take.

## License

MIT.
