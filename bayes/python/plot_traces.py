""" Trace plots of the slowest quantities (course script, Remark 4.21, item 4) for the report.

Left: H-pCN for the inverse crime (m = 36). Right: MALA for m = m_p = 201.
Top: the potential U. Bottom: a at the node with the smallest ESS after burn-in.
The burn-in (step-size adaptation) is shaded.

Run from bayes/python:  python plot_traces.py
Writes ../results/figures/traces.png
"""
import os

import matplotlib.pyplot as plt
import numpy as np

from diagnostic import load_chains, ess
import fault
import report_style as rs

rs.use()

RES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")
CASES = [  # (title, file pattern, burn-in)
    ("H-pCN, inverse crime", "hpcn_m36_eta0.02_s1_laplace_seed*.mat", 0),
    ("MALA, $m=m_p=201$", "mala_highres_m201_mp201_eta0.02_seed*.mat", 50),
]

fig, axes = plt.subplots(2, len(CASES), figsize=(rs.WIDE, 3.2), sharex="col")   # shown at 0.8\textwidth
for col, (title, pattern, burn_in) in enumerate(CASES):
    files, runs, A, U, acc, n_adapt = load_chains(os.path.join(RES, pattern))
    x = np.linspace(fault.X_MIN, fault.X_MAX, A.shape[2])
    ess_a = np.array([ess(A[:, burn_in:, i]) for i in range(A.shape[2])])
    k = ess_a.argmin()   # slowest node
    for c, r in enumerate(runs):   # full length of every chain
        axes[0, col].plot(r["chain"].U, lw=0.6, color=f"C{c}", label=f"chain {c+1}")
        axes[1, col].plot(r["chain"].a[k, :], lw=0.6, color=f"C{c}")
    for ax in axes[:, col]:
        if burn_in:
            ax.axvspan(0, burn_in, color="0.9", lw=0, zorder=0)
    axes[0, col].set_title(title)
    axes[1, col].set(xlabel="iteration")
    axes[1, col].set_ylabel(f"$a$ at $x={x[k]:.1f}$ km")
    axes[0, col].set_ylabel("$U$")
    print(f"{title}: slowest node {k+1} (x = {x[k]:.2f} km), ESS {ess_a[k]:.0f}")
axes[0, 1].legend(*axes[0, 0].get_legend_handles_labels(), ncol=2, loc="upper right", handlelength=1, columnspacing=1)   # empty corner
fig.tight_layout()
out = os.path.join(RES, "figures", "traces.png")
fig.savefig(out)
print(f"Saved {out}")
