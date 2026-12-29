"""SOA-precursor figure: formation vs thrust and vs SAF blend."""
import argparse, csv
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy

ORDER = ["idle", "approach", "climb", "takeoff"]

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("csv"); ap.add_argument("-o", default="soa.pdf")
    o = ap.parse_args()
    rows = list(csv.DictReader(open(o.csv)))
    for r in rows:
        r["fp"] = float(r["farnesane"]); r["ei"] = float(r["EI_SOA_end"])
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 4.2))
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
    a1.set_yscale("log"); a1.set_ylabel(r"EI(SOA-class) [g kg$^{-1}$]")
    a1.set_xlabel("LTO thrust setting"); a1.grid(alpha=0.3); a1.legend(fontsize=8)
    a1.set_title("(A) SOA precursors form where combustion is incomplete")
    idle = sorted((r for r in rows if r["thrust"] == "idle"), key=lambda r: r["fp"])
    fps = [r["fp"]*100 for r in idle]; eis = [r["ei"] for r in idle]
    a2.plot(fps, eis, "o-", color="C2")
    for x, y in zip(fps, eis):
        a2.annotate(f"{(y/eis[0]-1)*100:+.0f}%", (x, y), textcoords="offset points",
                    xytext=(6, 6), fontsize=8)
    a2.set_xlabel("farnesane (SAF) blend [%]"); a2.set_ylabel(r"EI(SOA-class) [g kg$^{-1}$]")
    a2.set_yscale("log"); a2.grid(alpha=0.3)
    a2.set_title("(B) SAF blending suppresses them at idle")
    fig.tight_layout(); fig.savefig(o.o, bbox_inches="tight"); print("wrote", o.o)

main()
