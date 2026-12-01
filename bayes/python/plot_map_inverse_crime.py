""" Deterministic inversion on the noisy inverse-crime data (report figure map_inverse_crime.png):
(a) L-BFGS after 200 iterations, (b) trust-region Newton-CG after 49 iterations, both with the full smoothness-prior
regularization (run_deterministic_noisy.m, regType = 'tikhonov-grad', anchor = true).

The optimizer histories are saved as MATLAB v7.3 files in adjoint_rate_state_inversion/mat/inversion/; their
iterates were exported to ../results/map_inverse_crime_{lbfgs,newton}.mat (X: m_p x iterations, aTrue, b, a0) with
    S = load(file, 'history', 'truePars', 'initialPars'); X = S.history.x; aTrue = S.truePars.a;
    b = S.truePars.b; a0 = S.initialPars.a; save(out, 'X', 'aTrue', 'b', 'a0', '-v7')

Run from bayes/python:  python plot_map_inverse_crime.py
"""
import os

import matplotlib.pyplot as plt
import numpy as np
from scipy.io import loadmat

import fault
import report_style as rs

rs.use()
RES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")
CASES = [("(a) L-BFGS", "map_inverse_crime_lbfgs.mat"),
         ("(b) Trust-region Newton–CG", "map_inverse_crime_newton.mat")]

xx = np.linspace(fault.X_MIN, fault.X_MAX, 1001)
fig, axes = plt.subplots(1, 2, figsize=(rs.FULL, 2.2), sharey=True)
for ax, (title, name) in zip(axes, CASES):
    S = loadmat(os.path.join(RES, name), squeeze_me=True)
    X = S["X"]
    x = np.linspace(fault.X_MIN, fault.X_MAX, X.shape[0])
    ax.plot(xx, fault.a_true(xx), label="true $a$", **rs.TRUE)
    ax.plot(x, S["a0"], color="0.5", ls="-.", lw=1, label="initial guess")
    ax.plot(x, X[:, -1], ".-", color="C3", ms=3, lw=1, label="estimate")
    ax.axhline(fault.B, label="$b$", **rs.B_LINE)
    ax.set(title=title, xlabel="$x$ (km)")
axes[0].set_ylabel("$a$")
axes[0].set_ylim(0.0060, 0.0165)
fig.tight_layout(w_pad=0.5, rect=(0, 0.08, 1, 1))
h, l = axes[0].get_legend_handles_labels()
fig.legend(h, l, loc="lower center", ncol=4)   # one legend below both panels
out = os.path.join(RES, "figures", "map_inverse_crime.png")
fig.savefig(out)
print(f"Saved {out}")
