# Figure scripts for the presentation and record document

Regenerates all 20 figures. Revised 13 Oct 2026.

    python figs_a.py        # figures 1-9   -> figures/  (titles + captions baked in)
    python figs_b.py        # figures 10-17
    python figs_c.py        # figures 18-20
    python make_slide_figs.py   # bare variants -> figures_no_caption/ + fig_sizes.json

`figs_a.py` reads the real per-repetition study-count CSVs from
`results/study_count_AT2/` and `results/study_count_AT1/`, which are committed to
this repository. Nothing needs configuring: every path is resolved relative to
the script's own location, so the commands above work from any directory.
Ciliated is carried inline in `figs_a.py` from a single-repetition run that predates
the 25-repetition sweeps and is **not** in this repository; it is used only in the
null-width figure. The per-line power curve deliberately omits it, because that one
saved repetition disagrees with the summary values quoted in the headline table.
For the ciliated numbers that are current, read
`results/study_count_ciliated_n25/` and `results/study_count_ciliated_cap200/`.

All other values are transcribed by hand from the analysis 04-08 outputs; the
ones that are public live under `results/`, and `DESIGN.md` carries the
measurement each one came from. Nothing here recomputes a result; these are
presentation renderings of numbers produced on the SCC.

To write the figures somewhere other than this folder, set
`CELLFIDELITY_FIG_OUT` and `CELLFIDELITY_FIG_SLIDE_OUT`.

`vizstyle.py` holds the shared palette and axis style. `make_slide_figs.py`
monkeypatches out the headline title and caption so the slide carries them instead.

## figs_c.py — the three figures added on 13 Oct

`fig18` (call rule) and `fig19` (where the no-match line comes from) are drawn;
`fig19`'s left panel is a schematic of the construction, its right panel is the
measured anchor.

`fig20` is a **layout preview of `analysis/09_identity_map.py`**, not its output.
Cells are simulated to the measured marginals of the five populations; the gate is
then fitted on the simulated control exactly as `build_gate` does it — logit-space
Gaussian kernel, level taken as the 5% quantile of the kernel at the control cells —
so the "% in gate" numbers emerge from the same construction rather than being
typed in. Out-of-distribution cells are drawn below a null percentile of 0.01
because that is what the call rule means, so the picture cannot contradict itself.
Replace this with the real `fig_identity_map_*.png` once the SCC run lands; the
slide and the Word figure both point at the same filename.
