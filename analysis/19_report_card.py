"""Grade a scoring run against REPORTING.md's twelve questions.

What a reader can establish from the outputs is graded automatically. What
only the authors know is supplied on the command line, and **anything not
supplied is NOT REPORTED, which grades as a failure** -- because that is the
reader's actual position. A paper that did the right thing and did not say so
is, from outside, indistinguishable from one that did not.

That rule is deliberately applied to this repository's own canonical run. The
worked example fails three of its own questions; a standard whose author
quietly exempts himself is not a standard.

Usage:
    python analysis/19_report_card.py results/merged_fix_a \\
        --reference "HLCA core v1.0, healthy only" \\
        --n-lines 1 --n-null-studies 7 --unit fold \\
        --detectable-shift 0.28-0.33 \\
        --code-url https://github.com/pushpinder-bu/cellfidelity \\
        --seeds-pinned --out results/report_card_merged_fix_a.md
"""
from __future__ import annotations

import argparse
from dataclasses import dataclass, field
from pathlib import Path

import pandas as pd

def as_table(df, **kw) -> str:
    """Local copy of cellfidelity.io.as_table -- this script depends only on
    pandas, and a missing `tabulate` must never discard a finished run."""
    try:
        return df.to_markdown(**kw)
    except ImportError:
        return df.to_string(index=bool(kw.get("index", True)))
PASS, CAUTION, FAIL, NR = "PASS", "CAUTION", "FAIL", "NOT REPORTED"
MARK = {PASS: "pass", CAUTION: "caution", FAIL: "**FAIL**", NR: "**not reported**"}
ANCHOR = "primary (held out)"


@dataclass
class Check:
    n: int
    question: str
    verdict: str
    detail: str
    basis: str = ""
    extra: list = field(default_factory=list)


def load(run: Path):
    comp = next((p for p in run.glob("composition_*.csv")
                 if not p.name.endswith(("_folds.csv", "_cells.csv"))), None)
    if comp is None:
        raise SystemExit(f"no composition table in {run}")
    cells = next(run.glob("composition_*_cells.csv"), None) or \
        next(run.glob("composition_*_cells.csv.gz"), None)
    return pd.read_csv(comp), (pd.read_csv(cells) if cells else None), comp


def datasets_in(tab: pd.DataFrame) -> list[str]:
    """Source datasets present, from the `<dataset>_<population>` convention
    merge_exports.py writes. The anchor is not a dataset."""
    out = []
    for p in tab["population"].astype(str):
        if p == ANCHOR:
            continue
        head = p.split("_", 1)[0]
        if head not in out:
            out.append(head)
    return out


def grade(run: Path, tab: pd.DataFrame, cells, a) -> list[Check]:
    C = []
    col = lambda k: (tab[k].iloc[0] if k in tab.columns else None)  # noqa: E731

    # 1 -- unit of inference
    if a.unit is None:
        C.append(Check(1, "Unit of inference", NR,
                       "Not declared. Pass --unit line|fold|cell."))
    elif a.unit == "cell":
        C.append(Check(1, "Unit of inference", FAIL,
                       "Cells used as replicates. The p-value answers a "
                       "different question from the one reported (trap 1)."))
    elif a.unit == "line":
        C.append(Check(1, "Unit of inference", PASS,
                       "Independent differentiations are the replicate unit."))
    else:
        C.append(Check(1, "Unit of inference", CAUTION,
                       "Contrasts are paired within reference fold, so the "
                       "reference draw is the replicate unit, not the line. "
                       "Valid for 'does this estimator reproduce', not for a "
                       "population-level claim about the protocol."))

    # 2 -- independent lines
    if a.n_lines is None:
        C.append(Check(2, "Independent lines or differentiations", NR,
                       "Not declared. Pass --n-lines."))
    else:
        v = FAIL if a.n_lines < 2 else (CAUTION if a.n_lines < 5 else PASS)
        note = {FAIL: "No population-level claim is estimable. Report "
                      "descriptively, with the confound named.",
                CAUTION: "Below five lines the design cannot resolve a shift "
                         "under ~0.3 null-spreads.",
                PASS: "At or above the five-line threshold."}[v]
        C.append(Check(2, "Independent lines or differentiations", v,
                       f"n = {a.n_lines}. {note}"))

    # 3 -- reference named and sized
    nc, nt = col("n_ref_cells"), col("n_ref_types")
    dmin, dmed, dmax = (col("target_per_study_min"),
                        col("target_per_study_median"),
                        col("target_per_study_max"))
    ntc = col("n_target_cells")
    if a.reference is None:
        C.append(Check(3, "Reference named and sized", NR,
                       f"Size is in the output ({nc:,} cells, {nt} types) but "
                       "the atlas and release are not. Pass --reference."
                       if nc else "Neither named nor sized."))
    elif dmin is None:
        C.append(Check(3, "Reference named and sized", CAUTION,
                       f"{a.reference}; {nc:,} cells, {nt} types. "
                       "**Per-study density for the target type is absent from "
                       "this run's output.** Runs after `b924a72` carry it; "
                       "re-run to clear this. Reference density can flip the "
                       "score's sign (trap 3), so it belongs in the table."))
    else:
        C.append(Check(3, "Reference named and sized", PASS,
                       f"{a.reference}; {nc:,} cells, {nt} types, "
                       f"{int(ntc):,} of the target type. Per contributing "
                       f"study: min {int(dmin)}, median {dmed:.0f}, "
                       f"max {int(dmax)} target cells.",
                       extra=["Density matters, not just total size: the same "
                              "gap-free lines score +0.51 at 30 target cells "
                              "per study and −0.17 at 200 (trap 3)."]))

    # 4 -- studies supplying the null
    n_null = col("n_null_studies")
    from_table = n_null is not None
    if not from_table:
        n_null = a.n_null_studies
    if n_null is None:
        C.append(Check(4, "Studies supplying the null", NR,
                       "Absent from this run's output. Runs after `b924a72` "
                       "carry it; until then pass --n-null-studies."))
    else:
        n_null = int(n_null)
        v = FAIL if n_null < 3 else (CAUTION if n_null < 7 else PASS)
        where = ("read from the result table" if from_table else
                 "**declared on the command line — this run's output does not "
                 "carry it**")
        thin = col("n_studies_too_thin")
        extra = ([f"{int(thin)} further study(ies) are in the reference but too "
                  f"thin in the target type to be drawn — they inform the vote "
                  f"and not the null."] if thin else [])
        C.append(Check(4, "Studies supplying the null", v,
                       f"{n_null} studies, {where}. "
                       + ("At or above the plateau; more would not help."
                          if v == PASS else "Below seven."), extra=extra))

    # 5 -- scored together
    ds = datasets_in(tab)
    if len(ds) >= 2:
        C.append(Check(5, "Datasets scored together", PASS,
                       f"{len(ds)} datasets ({', '.join(ds)}) share one run: "
                       f"one reference of {nc:,} cells, one embedding, one "
                       f"null, one floor.",
                       extra=["Shared gene set and retained-count fraction are "
                              "in the merge log, not in this table — state "
                              "them alongside."]))
    else:
        C.append(Check(5, "Datasets scored together", CAUTION,
                       "Single dataset, so the question does not bite here. "
                       "**It bites the moment this number is set beside one "
                       "from another run** — that comparison is invalid "
                       "unless they were scored together (trap 11)."))

    # 6 -- depth control
    depth, emb = col("downsampled_to"), col("embedder")
    if emb == "rank":
        C.append(Check(6, "Depth control", FAIL,
                       "Rank transformation is not a depth control (trap 10)."))
    elif depth in (None, "none"):
        C.append(Check(6, "Depth control", FAIL, "No depth control applied."))
    else:
        C.append(Check(6, "Depth control", PASS,
                       f"Binomial thinning to {depth} UMI/cell, reference "
                       f"included; representation `{emb}`.",
                       extra=["Thinning is not neutral: it compresses small "
                              "differences more than large ones, so a *ratio* "
                              "of two steps is depth-dependent even when each "
                              "step is not."]))

    # 7 -- held-out primary control
    if ANCHOR not in set(tab["population"]):
        C.append(Check(7, "Held-out primary control", FAIL,
                       "No held-out primary population in the run."))
    else:
        r = tab.set_index("population").loc[ANCHOR]
        s = float(r["n_spreads_on_target"])
        rng = tab[tab.population != ANCHOR]["n_spreads_on_target"]
        v = PASS if abs(s) < 0.10 else CAUTION
        C.append(Check(7, "Held-out primary control", v,
                       f"Lands at {s:+.3f} null-spreads, on a scale where the "
                       f"other populations sit at {rng.min():.2f}–{rng.max():.2f}. "
                       f"On-target {float(r['frac_on_target']):.1%}."))

    # 8 -- detectable shift
    if a.detectable_shift is None:
        C.append(Check(8, "Smallest detectable shift stated", NR,
                       "Not declared. Pass --detectable-shift."))
    else:
        C.append(Check(8, "Smallest detectable shift stated", CAUTION,
                       f"{a.detectable_shift} null-spreads at five lines "
                       "(measured, `analysis/03`). **With fewer lines than "
                       "that, no effect below it is interpretable** — check it "
                       "against every effect quoted from this run."))

    # 9 -- cultured-primary arm
    cult = [p for p in tab["population"].astype(str) if "cultured" in p.lower()]
    if cult:
        C.append(Check(9, "Cultured-primary arm", PASS,
                       f"Present: {', '.join(cult)}. The engineering step can "
                       "therefore be separated from the culture step."))
    else:
        C.append(Check(9, "Cultured-primary arm", FAIL,
                       "Absent. Any deficit attributed to being engineered has "
                       "an unexamined alternative: being in a dish."))

    # 10 -- robustness across representation and depth
    sib = []
    for d in sorted(run.parent.iterdir()):
        if not d.is_dir():
            continue
        c = next((p for p in d.glob("composition_*.csv")
                  if not p.name.endswith(("_folds.csv", "_cells.csv"))), None)
        if c is None:
            continue
        t = pd.read_csv(c, nrows=1)
        if "downsampled_to" in t:
            sib.append((d.name, str(t["downsampled_to"].iloc[0]),
                        str(t.get("embedder", pd.Series(["?"])).iloc[0])))
    depths = {s[1] for s in sib}
    embs = {s[2] for s in sib}
    if len(depths) >= 2 or len(embs) >= 2:
        C.append(Check(10, "Robustness across representation and depth", PASS,
                       f"{len(sib)} companion runs: depths {sorted(depths)}, "
                       f"representations {sorted(embs)}. Disagreement between "
                       "them is reported rather than minimised.",
                       extra=[f"`{n}` — {d} UMI, {e}" for n, d, e in sib]))
    else:
        C.append(Check(10, "Robustness across representation and depth", CAUTION,
                       "One depth and one representation only."))

    # 11 -- what "no match" means
    if "frac_ood" in tab.columns:
        C.append(Check(11, "What 'no match' means", CAUTION,
                       "An out-of-distribution fraction is reported "
                       f"({tab[tab.population != ANCHOR]['frac_ood'].min():.1%}–"
                       f"{tab['frac_ood'].max():.1%}). **It conflates aberrant "
                       "with absent-from-the-reference and cannot be read as a "
                       "defect rate** (trap 13). Report it as a named axis."))
    else:
        C.append(Check(11, "What 'no match' means", NR,
                       "No out-of-distribution fraction in the output."))

    # 12 -- reproducibility
    if a.code_url is None:
        C.append(Check(12, "Reproducible", NR, "No code location declared."))
    elif not a.seeds_pinned:
        C.append(Check(12, "Reproducible", CAUTION,
                       f"Code at {a.code_url}, but seeds are not declared "
                       "pinned. An unpinned solver seed is invisible and "
                       "survived eighteen months here (trap 17)."))
    else:
        C.append(Check(12, "Reproducible", PASS,
                       f"Code at {a.code_url}; seeds pinned; result tables "
                       "committed. Regenerate with `analysis/16`."))
    return C


def render(run: Path, C: list[Check], tab: pd.DataFrame, cells) -> str:
    n_fail = sum(c.verdict in (FAIL, NR) for c in C)
    n_caut = sum(c.verdict == CAUTION for c in C)
    L = [f"# Fidelity report card — `{run.name}`", "",
         "Graded against the twelve questions in [`REPORTING.md`](../REPORTING.md). ",
         "**NOT REPORTED counts as a failure**, because that is what a reader faces.",
         "",
         f"**{12 - n_fail - n_caut} pass · {n_caut} caution · {n_fail} fail or "
         f"not reported**", "",
         "| # | Question | Verdict |", "|---|---|---|"]
    for c in C:
        L.append(f"| {c.n} | {c.question} | {MARK[c.verdict]} |")
    L += ["", "---", ""]
    for c in C:
        L += [f"### {c.n}. {c.question} — {MARK[c.verdict]}", "", c.detail, ""]
        for e in c.extra:
            L += [f"> {e}", ""]
    L += ["---", "", "## The run", "",
          as_table(tab.drop(columns=[x for x in ("n_ref_cells", "n_ref_types")
                                     if x in tab.columns])
                   .round(3), index=False), ""]
    if cells is not None:
        s = cells[cells["population"] != ANCHOR]
        st = (s.assign(k=s["consensus_frac"] >= 0.75).groupby("population")["k"]
               .mean().sort_values(ascending=False))
        L += ["## Call stability (gate-free; held-out control excluded)", "",
              "| population | % stable |", "|---|---|"]
        L += [f"| {p} | {v:.1%} |" for p, v in st.items()]
        L.append("")
    return "\n".join(L)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("run")
    ap.add_argument("--unit", choices=["line", "fold", "cell"], default=None)
    ap.add_argument("--n-lines", type=int, default=None)
    ap.add_argument("--n-null-studies", type=int, default=None)
    ap.add_argument("--reference", default=None)
    ap.add_argument("--detectable-shift", default=None)
    ap.add_argument("--code-url", default=None)
    ap.add_argument("--seeds-pinned", action="store_true")
    ap.add_argument("--out", default=None)
    a = ap.parse_args()

    run = Path(a.run)
    tab, cells, comp = load(run)
    C = grade(run, tab, cells, a)
    md = render(run, C, tab, cells)
    for c in C:
        print(f"  {c.n:>2}. {c.question:<46} {c.verdict}")
    if a.out:
        Path(a.out).write_text(md)
        print(f"\nwrote {a.out}")
    else:
        print("\n" + md)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
