"""Headline figure: the cruise condensable budget versus fuel sulfur and SAF blend.

Reads the CSV written by condensable_budget.py and produces a two-panel figure:
  (a) sulfuric acid formed after 3 days of plume ageing vs fuel sulfur, one line
      per SAF blend -- the volatile-particle precursor that fuel sulfur controls
  (b) exit-plane EI(SO2) linearity and S(VI) conversion, the combustor-side
      quantities that set panel (a)

Usage: python plot_condensable_budget.py budget.csv [-o figure.pdf]
"""
import argparse
import csv

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy

# sized for a two-column (17.8 cm) journal figure, so text prints at 7-8 pt
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
                     "font.size": 8, "axes.titlesize": 8, "legend.fontsize": 7, "lines.markersize": 4,
                     "lines.linewidth": 1.2, "mathtext.fontset": "custom", "mathtext.rm": "Arial",
                     "pdf.fonttype": 42})


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("csv")
    ap.add_argument("-o", "--out", default="condensable-budget.pdf")
    opts = ap.parse_args()
    rows = [r for r in csv.DictReader(open(opts.csv))
            if r["fuel_S_ppm"] and "-" not in r["name"]]
    for r in rows:
        r["S"] = int(r["fuel_S_ppm"])
        r["fp"] = float(r["farnesane"])
    blends = sorted({r["fp"] for r in rows})
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.0, 2.7))
    cmap = plt.get_cmap("viridis")
    for i, fp in enumerate(blends):
        sub = sorted((r for r in rows if r["fp"] == fp), key=lambda r: r["S"])
        S = [r["S"] for r in sub]
        sa = [float(r["SA_final"]) for r in sub]
        ax1.plot(S, sa, marker="o", color=cmap(i / max(len(blends) - 1, 1)),
                 label=f"{fp*100:.0f}% SAF")
    ax1.set_xlabel("Fuel sulfur [ppm by mass]")
    ax1.set_ylabel(r"H$_2$SO$_4$ mass fraction after 3 d")
    ax1.set_yscale("log")
    ax1.set_title("(A) Sulfate formed in the aged plume")
    ax1.grid(alpha=0.3)
    ax1.legend(fontsize=7)
    # panel b: EI(SO2) linearity and S(VI) conversion
    sub = sorted((r for r in rows if r["fp"] == blends[0]), key=lambda r: r["S"])
    S = numpy.array([r["S"] for r in sub])
    ei = numpy.array([float(r["EI_SO2"]) for r in sub])
    ax2.plot(S, ei, "o-", color="C0", label=r"model EI(SO$_2$)")
    ax2.plot(S, S * 1e-6 * 64.07 / 32.06 * 1000, "k--", lw=1,
             label="complete S conversion")
    ax2.set_xlabel("Fuel sulfur [ppm by mass]")
    ax2.set_ylabel(r"EI(SO$_2$) [g kg$^{-1}$]")
    ax2.grid(alpha=0.3)
    ax2b = ax2.twinx()
    s6 = [float(r["S6_frac_pct"]) for r in sub]
    # the S(VI) fraction is undefined for the sulfur-free fuel
    ax2b.plot(S[S > 0], numpy.array(s6)[S > 0], "s:", color="C3", label="S(VI) fraction")
    ax2b.set_ylabel("S(VI) / S at exit plane [%]", color="C3")
    ax2b.tick_params(axis="y", colors="C3")
    ax2b.set_ylim(0, max(s6) * 2 if max(s6) else 1)
    h1, l1 = ax2.get_legend_handles_labels()
    h2, l2 = ax2b.get_legend_handles_labels()
    ax2.legend(h1 + h2, l1 + l2, fontsize=7, loc="upper left")
    ax2.set_title("(B) Combustor-exit sulfur speciation")
    fig.tight_layout()
    fig.savefig(opts.out, bbox_inches="tight")
    print(f"wrote {opts.out}")


if __name__ == "__main__":
    main()
