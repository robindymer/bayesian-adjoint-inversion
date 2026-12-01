"""Common style of the report figures (Bayesian_adjoint_inversion/report.tex).

Figures are drawn at the size they are shown in the report, so that the fonts come out at their nominal size
(9 pt labels, 8 pt ticks, 7.5 pt legends) next to the 11 pt body text. Include a figure drawn with width FULL
at \\textwidth, HALF at 0.49\\textwidth and WIDE at 0.8\\textwidth.

Colours: true a thick grey, posterior mean / samples C0 (blue), MAP C3 (red, dashed), b dotted dark grey,
nodes where the true a lies outside the 95 % band red crosses.
"""
import matplotlib.pyplot as plt

TEXTWIDTH = 6.15                 # \textwidth of the report in inches (444.5 pt)
FULL, HALF, WIDE = TEXTWIDTH, 0.49 * TEXTWIDTH, 0.8 * TEXTWIDTH

TRUE = dict(color="0.7", lw=2.5, zorder=0)       # true a
B_LINE = dict(color="0.35", ls=":", lw=1)         # b, the VW/VS boundary a = b
MAP = dict(color="C3", ls="--", lw=1)             # a_MAP
OUTSIDE = dict(color="red", marker="x", ls="none", ms=4)


def use():
    plt.rcParams.update({
        "font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9,
        "xtick.labelsize": 8, "ytick.labelsize": 8, "legend.fontsize": 7.5,
        "legend.frameon": False, "lines.linewidth": 1.2,
        "savefig.dpi": 300, "savefig.bbox": "tight", "savefig.pad_inches": 0.02,
    })
