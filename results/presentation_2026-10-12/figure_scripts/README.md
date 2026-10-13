# Figure scripts for the presentation and record document

Regenerates all 20 figures. Revised 13 Oct 2026.

    python figs_a.py        # figures 1-9   -> figures/  (titles + captions baked in)
    python figs_b.py        # figures 10-17
    python figs_c.py        # figures 18-20
    python make_slide_figs.py   # bare variants -> figures_no_caption/ + fig_sizes.json

`figs_a.py` reads the real per-repetition study-count CSVs; set the `UP` path at the
top to wherever `results/study_count_AT2/` and `results/study_count_AT1/` live.
Ciliated is carried inline from the published rep-0 table in
`study_count_calibration_ciliated.md` and is used only in the null-width figure —
the per-line power curve deliberately omits it, because the single saved repetition
disagrees with the summary values quoted in the headline table.

All other values are transcribed from `claude/cellfidelity-status.md` (analyses
04-08). Nothing here recomputes a result; these are presentation renderings of
numbers produced on SCC.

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
