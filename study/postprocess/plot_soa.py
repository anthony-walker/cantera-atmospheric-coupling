"""SOA-precursor figure: formation vs thrust and vs SAF blend."""
import argparse, csv
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy

# sized for a two-column (17.8 cm) journal figure, so text prints at 7-8 pt
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
                     "font.size": 8, "axes.titlesize": 8, "legend.fontsize": 7, "lines.markersize": 4,
                     "lines.linewidth": 1.2, "mathtext.fontset": "custom", "mathtext.rm": "Arial",
                     "pdf.fonttype": 42})

ORDER = ["idle", "approach", "climb", "takeoff"]

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("csv"); ap.add_argument("-o", default="soa.pdf")
    o = ap.parse_args()
    rows = list(csv.DictReader(open(o.csv)))
    for r in rows:
        r["fp"] = float(r["farnesane"]); r["ei"] = float(r["EI_SOA_end"])
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.0, 2.7))
    for fp, mk in ((0.0, "o-"), (0.5, "s--")):
        xs, ys = [], []
        for i, th in enumerate(ORDER):
            m = [r for r in rows if r["thrust"] == th and abs(r["fp"] - fp) < 1e-9]
            if m: xs.append(i); ys.append(m[0]["ei"])
        a1.plot(xs, ys, mk, label=f"{fp*100:.0f}% SAF")
    noise = max(r["ei"] for r in rows if r["thrust"] != "idle")
    a1.axhspan(min(r["ei"] for r in rows) / 3, noise * 1.5, color="0.88", zorder=0,
               label="numerical noise")
    a1.set_xticks(range(len(ORDER))); a1.set_xticklabels(ORDER)
    a1.set_yscale("log"); a1.set_ylabel(r"Aged SOA-precursor EI [g kg$^{-1}$]")
    a1.set_xlabel("LTO thrust setting"); a1.grid(alpha=0.3); a1.legend(fontsize=7)
    a1.set_title("(A) LTO thrust settings")
    idle = sorted((r for r in rows if r["thrust"] == "idle"), key=lambda r: r["fp"])
    fps = [r["fp"]*100 for r in idle]; eis = [r["ei"] for r in idle]
    a2.plot(fps, eis, "o-", color="C2")
    for x, y in zip(fps[1:], eis[1:]):   # change from the unblended fuel
        a2.annotate(f"{(y/eis[0]-1)*100:+.0f}%", (x, y), textcoords="offset points",
                    xytext=(5, 3), fontsize=7)
    a2.set_xlabel("farnesane (SAF) blend [%]"); a2.set_ylabel(r"Aged SOA-precursor EI [g kg$^{-1}$]")
    a2.set_ylim(0, max(eis) * 1.15); a2.set_xlim(-3, 58); a2.grid(alpha=0.3)
    a2.set_title("(B) Ground idle, by SAF blend")
    fig.tight_layout(); fig.savefig(o.o, bbox_inches="tight"); print("wrote", o.o)

main()
