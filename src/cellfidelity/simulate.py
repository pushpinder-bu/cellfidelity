"""Synthetic panels with a known answer.

The point of this module is falsifiability. On real data we can never be sure
whether a low fidelity score reflects biology or protocol. Here we set the
biological gap ourselves and check that the metric recovers it -- and, more
importantly, that it returns *no* gap when the engineered population differs
from the reference only by a batch effect of the same magnitude as any real
study's. A metric that fails that second test is a batch-effect detector with
a misleading name.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

__all__ = ["SyntheticPanel", "simulate_panel", "simulate_crossed_panel"]


@dataclass
class SyntheticPanel:
    counts: np.ndarray       # (n_cells, n_genes) integer counts
    study: np.ndarray        # study label; engineered cells get "engineered"
    cell_type: np.ndarray    # annotated type
    source: np.ndarray       # "primary" | "engineered"
    line: np.ndarray         # independent line / differentiation id ("" for primary)
    truth: dict              # the generating parameters, for assertions

    def subset(self, **conditions) -> "SyntheticPanel":
        mask = np.ones(len(self.counts), dtype=bool)
        for field_name, value in conditions.items():
            mask &= getattr(self, field_name) == value
        return SyntheticPanel(
            counts=self.counts[mask],
            study=self.study[mask],
            cell_type=self.cell_type[mask],
            source=self.source[mask],
            line=self.line[mask],
            truth=self.truth,
        )


def simulate_panel(
    *,
    n_genes: int = 600,
    n_programs: int = 12,
    n_studies: int = 10,
    n_cells_per_study: int = 240,
    cell_types: tuple[str, ...] = ("AT2", "AT1", "basal"),
    target_type: str = "AT2",
    n_engineered: int = 400,
    n_lines: int = 1,
    batch_scale: float = 1.0,
    gap_scale: float = 0.0,
    contamination: float = 0.0,
    depth: int = 4000,
    cell_noise: float = 0.35,
    type_separation: float = 2.0,
    program_strength: float = 0.6,
    random_state: int = 0,
) -> SyntheticPanel:
    """Generate primary studies plus engineered lines with a known gap.

    Parameters
    ----------
    batch_scale
        Magnitude of per-study shifts in latent program space. Every engineered
        line draws its own shift from the *same* distribution, so with
        ``gap_scale=0`` a line is batch-different but biologically identical.
    gap_scale
        Magnitude of the engineered population's systematic departure from the
        target cell type, in units of ``batch_scale``. ``gap_scale=1.0`` is a
        shortfall exactly as large as a typical between-study batch effect --
        the hardest realistic case, and the one worth reporting sensitivity at.
    n_lines
        Number of independent lines / differentiations. This is the unit of
        replication that matters: each line carries one batch draw, so a single
        line's fidelity score is close to uninformative regardless of how many
        cells it contains. See :mod:`cellfidelity.replication`.
    contamination
        Fraction of engineered cells drawn from an off-target identity that is
        absent from the primary reference entirely.
    type_separation
        Distance between cell-type centroids. Keep this comfortably above
        ``batch_scale`` or the simulation is not a sane analogue of real data.
    program_strength
        Scales how strongly latent programs drive log-expression. Values much
        above ~1 saturate the library onto a handful of genes.

    Notes
    -----
    ``n_studies`` matters more than it looks. The null is a sample of
    cross-study batch *directions*, and a query population moves in a direction
    of its own. With few studies the null cannot cover the space, the positive
    control drifts, and batch-only differences get called gaps. See
    :func:`cellfidelity.validation.calibration_curve`.
    """
    rng = np.random.default_rng(random_state)

    # Gene loadings. Columns are unit-normalised so that a latent shift of size
    # d produces a log-expression shift of size ~d, independent of n_programs.
    # Without this the linear predictor spans ~1e4-fold, a handful of genes soak
    # up the whole library, and Poisson noise swamps the biology.
    W = rng.normal(0.0, 1.0, size=(n_programs, n_genes))
    W *= rng.random((n_programs, n_genes)) < 0.35
    norms = np.linalg.norm(W, axis=0, keepdims=True)
    norms[norms == 0] = 1.0
    W = W / norms
    gene_base = rng.normal(0.0, 1.0, size=n_genes)

    type_means = {
        t: rng.normal(0.0, type_separation, size=n_programs) for t in cell_types
    }
    type_means["off_target"] = rng.normal(0.0, type_separation * 2.5, size=n_programs)

    # Scaled by sqrt(n_programs) so gap_scale is comparable to batch_scale: a
    # unit-norm gap against a batch effect of norm batch_scale*sqrt(n_programs)
    # would never be detectable at any plausible gap_scale.
    gap_direction = rng.normal(0.0, 1.0, size=n_programs)
    gap_direction *= np.sqrt(n_programs) / np.linalg.norm(gap_direction)

    def _counts_from_latent(Z: np.ndarray) -> np.ndarray:
        log_rate = gene_base + program_strength * (Z @ W)
        rate = np.exp(log_rate - log_rate.max(axis=1, keepdims=True))
        rate /= rate.sum(axis=1, keepdims=True)
        return rng.poisson(rate * depth)

    counts_b, study_b, type_b, source_b, line_b = [], [], [], [], []

    # --- primary studies --------------------------------------------------
    per_type = max(1, n_cells_per_study // len(cell_types))
    for s in range(n_studies):
        batch = rng.normal(0.0, batch_scale, size=n_programs)
        for t in cell_types:
            Z = type_means[t] + batch + rng.normal(
                0.0, cell_noise, size=(per_type, n_programs)
            )
            counts_b.append(_counts_from_latent(Z))
            study_b.append(np.full(per_type, f"study_{s}"))
            type_b.append(np.full(per_type, t))
            source_b.append(np.full(per_type, "primary"))
            line_b.append(np.full(per_type, ""))

    # --- engineered lines -------------------------------------------------
    per_line = max(1, n_engineered // n_lines)
    for li in range(n_lines):
        line_id = f"line_{li}"
        eng_batch = rng.normal(0.0, batch_scale, size=n_programs)
        n_contam = int(round(per_line * contamination))
        n_on = per_line - n_contam

        if n_on > 0:
            Z = (
                type_means[target_type]
                + eng_batch
                + gap_scale * gap_direction
                + rng.normal(0.0, cell_noise, size=(n_on, n_programs))
            )
            counts_b.append(_counts_from_latent(Z))
            study_b.append(np.full(n_on, "engineered"))
            type_b.append(np.full(n_on, target_type))
            source_b.append(np.full(n_on, "engineered"))
            line_b.append(np.full(n_on, line_id))

        if n_contam > 0:
            Z = type_means["off_target"] + eng_batch + rng.normal(
                0.0, cell_noise, size=(n_contam, n_programs)
            )
            counts_b.append(_counts_from_latent(Z))
            study_b.append(np.full(n_contam, "engineered"))
            type_b.append(np.full(n_contam, "off_target"))
            source_b.append(np.full(n_contam, "engineered"))
            line_b.append(np.full(n_contam, line_id))

    return SyntheticPanel(
        counts=np.vstack(counts_b),
        study=np.concatenate(study_b),
        cell_type=np.concatenate(type_b),
        source=np.concatenate(source_b),
        line=np.concatenate(line_b),
        truth={
            "gap_scale": gap_scale,
            "batch_scale": batch_scale,
            "contamination": contamination,
            "target_type": target_type,
            "n_studies": n_studies,
            "n_lines": n_lines,
        },
    )


def simulate_crossed_panel(
    *,
    type_gaps: dict,
    n_lines: int = 5,
    n_genes: int = 400,
    n_programs: int = 12,
    n_studies: int = 8,
    n_cells_per_study: int = 150,
    n_cells_per_line_type: int = 150,
    batch_scale: float = 1.0,
    depth: int = 4000,
    cell_noise: float = 0.35,
    type_separation: float = 2.0,
    program_strength: float = 0.6,
    random_state: int = 0,
) -> SyntheticPanel:
    """Crossed design: several lines, each differentiated to several cell types.

    The critical structure is that **each line draws one batch shift and uses it
    for every target cell type**, exactly as a real differentiation batch does.
    Each target type then has its own true fidelity gap, given by ``type_gaps``.

    A correct analysis recovers ``type_gaps`` while absorbing the per-line shift
    into a line effect. An analysis that ignores line structure cannot, because
    the line shift and the type gap are indistinguishable from a single
    line-type combination.

    Parameters
    ----------
    type_gaps
        Target cell type -> true gap in units of ``batch_scale``. Types with a
        gap of 0.0 are faithfully made and must come back with no detected gap.
    """
    rng = np.random.default_rng(random_state)
    cell_types = tuple(type_gaps)

    W = rng.normal(0.0, 1.0, size=(n_programs, n_genes))
    W *= rng.random((n_programs, n_genes)) < 0.35
    norms = np.linalg.norm(W, axis=0, keepdims=True)
    norms[norms == 0] = 1.0
    W = W / norms
    gene_base = rng.normal(0.0, 1.0, size=n_genes)

    type_means = {t: rng.normal(0.0, type_separation, size=n_programs) for t in cell_types}
    gap_dirs = {}
    for t in cell_types:
        d = rng.normal(0.0, 1.0, size=n_programs)
        gap_dirs[t] = d * np.sqrt(n_programs) / np.linalg.norm(d)

    def _counts(Z: np.ndarray) -> np.ndarray:
        log_rate = gene_base + program_strength * (Z @ W)
        rate = np.exp(log_rate - log_rate.max(axis=1, keepdims=True))
        rate /= rate.sum(axis=1, keepdims=True)
        return rng.poisson(rate * depth)

    cb, sb, tb, ob, lb = [], [], [], [], []

    per_type = max(1, n_cells_per_study // len(cell_types))
    for s in range(n_studies):
        batch = rng.normal(0.0, batch_scale, size=n_programs)
        for t in cell_types:
            Z = type_means[t] + batch + rng.normal(0.0, cell_noise, size=(per_type, n_programs))
            cb.append(_counts(Z)); sb.append(np.full(per_type, f"study_{s}"))
            tb.append(np.full(per_type, t)); ob.append(np.full(per_type, "primary"))
            lb.append(np.full(per_type, ""))

    for li in range(n_lines):
        line_id = f"line_{li}"
        # One batch draw per line, shared across every target cell type.
        line_batch = rng.normal(0.0, batch_scale, size=n_programs)
        for t in cell_types:
            Z = (
                type_means[t]
                + line_batch
                + type_gaps[t] * gap_dirs[t]
                + rng.normal(0.0, cell_noise, size=(n_cells_per_line_type, n_programs))
            )
            cb.append(_counts(Z))
            sb.append(np.full(n_cells_per_line_type, "engineered"))
            tb.append(np.full(n_cells_per_line_type, t))
            ob.append(np.full(n_cells_per_line_type, "engineered"))
            lb.append(np.full(n_cells_per_line_type, line_id))

    return SyntheticPanel(
        counts=np.vstack(cb), study=np.concatenate(sb), cell_type=np.concatenate(tb),
        source=np.concatenate(ob), line=np.concatenate(lb),
        truth={"type_gaps": dict(type_gaps), "n_lines": n_lines,
               "batch_scale": batch_scale, "n_studies": n_studies},
    )
