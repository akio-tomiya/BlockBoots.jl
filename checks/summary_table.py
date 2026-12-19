"""Write results/ising_summary.md from the CSV files of ising_compare.jl."""
import csv
import sys
from pathlib import Path

R = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parent.parent / "results"
summary = list(csv.DictReader(open(R / "ising_summary.csv")))
scan = {(r["observable"], r["method"], int(r["block"])): float(r["error"]) for r in csv.DictReader(open(R / "ising_scan.csv"))}
b = int(summary[0]["block"])

def f(x):
    return f"{float(x):.3g}"

lines = [f"| observable | value | Γ (c=6) | Γ (c=20) | jk b={b} | bs mbb b={b} | bs nbb b={b} | bs sb b={b} | jk b=800 | bs mbb b=800 | bs mbb 68% interval b={b} | naive (iid) |",
         "|" + "---|" * 12]
for r in summary:
    o = r["observable"]
    lines.append("| " + " | ".join([o, f"{float(r['central']):.5g}", f(r["err_gamma"]), f(r["err_gamma_c20"]), f(r["err_jk"]),
                                    f(r["err_bs_mbb"]), f(r["err_bs_nbb"]), f(r["err_bs_sb"]),
                                    f(scan[(o, 'jk', 800)]), f(scan[(o, 'bs_mbb', 800)]),
                                    f"[{float(r['ci68_lo_mbb']):.5g}, {float(r['ci68_hi_mbb']):.5g}]", f(r["err_iid"])]) + " |")
(R / "ising_summary.md").write_text("\n".join(lines) + "\n")
print("\n".join(lines))
