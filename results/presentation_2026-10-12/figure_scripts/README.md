# Figure scripts for the 12 Oct 2026 presentation and record document

Regenerates all 17 figures.

    python figs_a.py        # figures 1-9  -> figures/  (titles + captions baked in)
    python figs_b.py        # figures 10-17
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
