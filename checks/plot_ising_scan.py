"""Block-size scan of the errors from checks/ising_compare.jl.

Each panel shows, for one observable, the block Jackknife error and the three
block bootstrap errors divided by the Gamma-method error (linear error
propagation with the integrated autocorrelation time, Sokal window c = 20).
Agreement on the plateau means the ratio approaches 1. The dotted line is the
Gamma-method error with the usual window c = 6.

Usage: python plot_ising_scan.py [results_dir]
Needs the figstyle module of ~/repository/physics-figures/python.
"""
import csv
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path.home() / "repository/physics-figures/python"))
import figstyle as fs  # noqa: E402

RESULTS = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parent.parent / "results"

PANELS = [
    ("energy", r"$\langle e\rangle$"),
    ("abs_magnetization", r"$\langle |m|\rangle$"),
    ("susceptibility", r"$\chi'$"),
    ("specific_heat", r"$C$"),
    ("binder_ratio", r"$U$"),
    ("dabsm_dbeta", r"$d\langle |m|\rangle/d\beta$"),
]
SERIES = [("jk", "block jackknife"), ("bs_mbb", "bootstrap, moving"),
          ("bs_nbb", "bootstrap, non-overlapping"), ("bs_sb", "bootstrap, stationary")]

scan = defaultdict(list)
with open(RESULTS / "ising_scan.csv") as f:
    for row in csv.DictReader(f):
        scan[(row["observable"], row["method"])].append((int(row["block"]), float(row["error"])))

gamma, gamma6 = {}, {}
with open(RESULTS / "ising_summary.csv") as f:
    for row in csv.DictReader(f):
        gamma[row["observable"]] = float(row["err_gamma_c20"])
        gamma6[row["observable"]] = float(row["err_gamma"])

fig, axes = fs.new_figure("note", "full", aspect=1.05, nrows=3, ncols=2, sharex=True)
for k, (ax, (obs, label)) in enumerate(zip(axes.flat, PANELS)):
    for i, (method, name) in enumerate(SERIES):
        pts = sorted(scan[(obs, method)])
        ax.plot([b for b, _ in pts], [e / gamma[obs] for _, e in pts],
                label=name if k == 0 else None, markersize=3.5, **fs.style(i))
    fs.refline(ax, 1.0)
    fs.refline(ax, gamma6[obs] / gamma[obs], ls=":")
    ax.set_xscale("log")
    ax.set_ylim(bottom=0)
    ax.set_title(label, loc="right", fontsize=10, pad=2)
    fs.panel_label(ax, f"({chr(ord('a') + k)})")
    if k % 2 == 0:
        ax.set_ylabel(r"$\delta / \delta_\Gamma$")
    if k >= 4:
        ax.set_xlabel("block size")
fig.legend(loc="outside lower center", ncols=2, frameon=False)
fs.save(fig, RESULTS / "ising_block_scan", formats=("pdf", "png"))
print("wrote", RESULTS / "ising_block_scan.pdf")
