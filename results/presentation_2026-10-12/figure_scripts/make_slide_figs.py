"""Render a slide variant of every figure: no headline, no caption.
The slide itself carries the message and the footnote."""
import os, json
import matplotlib.pyplot as plt
import matplotlib.axes as maxes
from PIL import Image

import figs_a, figs_b, figs_c
from vizstyle import figure_dir, PRESENTATION

SLIDE_OUT = figure_dir("figures_no_caption", "CELLFIDELITY_FIG_SLIDE_OUT")
# captured before the loop below points every module at SLIDE_OUT
FULL_OUT = figs_a.OUT

_noop = lambda *a, **k: None
plt.Figure.suptitle = _noop
_orig_set_title = maxes.Axes.set_title

for mod in (figs_a, figs_b, figs_c):
    mod.OUT = SLIDE_OUT
    mod.caption = _noop
    mod.SLIDE_MODE = True
    for f in mod.ALL:
        drop = f.__name__ in mod.SINGLE_PANEL
        maxes.Axes.set_title = _noop if drop else _orig_set_title
        f()
        print("slide", f.__name__)
maxes.Axes.set_title = _orig_set_title

sizes = {}
for d, tag in ((FULL_OUT, "full"), (SLIDE_OUT, "slide")):
    for fn in sorted(os.listdir(d)):
        if fn.endswith(".png"):
            w, h = Image.open(d + fn).size
            sizes.setdefault(tag, {})[fn] = [w, h]
json.dump(sizes, open(PRESENTATION / "fig_sizes.json", "w"), indent=1)
print("sizes written")
