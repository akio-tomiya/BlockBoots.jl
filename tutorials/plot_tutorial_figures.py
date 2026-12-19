"""Figures of the tutorial, drawn from tutorials/results/*.csv.

Usage: python plot_tutorial_figures.py
Needs the figstyle module of ~/repository/physics-figures/python.
"""
import csv
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path.home() / "repository/physics-figures/python"))
import figstyle as fs  # noqa: E402

HERE = Path(__file__).resolve().parent
RES, FIG = HERE / "results", HERE / "figures"

# (a) histogram of |m| with block bootstrap errors, (b) distribution of the
# bootstrap replicas of the Binder ratio.
rows = list(csv.DictReader(open(RES / "hist_abs_m.csv")))
left = np.array([float(r["left"]) for r in rows])
right = np.array([float(r["right"]) for r in rows])
center = np.array([float(r["center"]) for r in rows])
value = np.array([float(r["value"]) for r in rows])
error = np.array([float(r["error"]) for r in rows])

lines = open(RES / "binder_replicas.csv").read().split("\n")
central = float(lines[0].split(",")[1])
reps = np.array([float(x) for x in lines[2:] if x])

fig, (ax1, ax2) = fs.new_figure("note", "full", aspect=0.42, ncols=2)
ax1.stairs(value, np.append(left, right[-1]), color=fs.COLORS[0], lw=1.0)
ax1.errorbar(center, value, yerr=error, markersize=3, capsize=2, **fs.points(0))
ax1.set_xlabel(r"$|m|$")
ax1.set_ylabel("density")
ax1.set_ylim(bottom=0)
fs.panel_label(ax1, "(a)")

ax2.hist(reps, bins=40, density=True, histtype="step", color=fs.COLORS[1], lw=1.0)
sd = reps.std(ddof=1)
xx = np.linspace(reps.min(), reps.max(), 300)
ax2.plot(xx, np.exp(-0.5 * ((xx - reps.mean()) / sd) ** 2) / (sd * np.sqrt(2 * np.pi)),
         color=fs.COLORS[0], lw=0.9, ls="--")
lo, hi = np.quantile(reps, [(1 - 0.6827) / 2, (1 + 0.6827) / 2])
for v in (lo, hi):
    fs.refline(ax2, v, axis="x")
ax2.axvline(central, color="black", lw=0.9)
ax2.set_xlabel(r"Binder ratio $U$ (replicas)")
ax2.set_ylabel("density")
ax2.set_ylim(bottom=0)
fs.panel_label(ax2, "(b)")

fs.save(fig, FIG / "ising2d_hist_and_replicas", formats=("pdf", "png", "svg"))
print("wrote", FIG / "ising2d_hist_and_replicas.pdf")
