"""Plot inclusive PDF member sums from lhe_sums.py, before analysis cuts."""
import argparse
import json
from pathlib import Path
import textwrap

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def plot(path, args):
    data = json.loads(path.read_text())
    sums = np.asarray(data["LHEPdfSumw"], dtype=float)
    gen = float(data["genEventSumw"])
    if (sums.ndim != 1 or sums.size < 2 or not np.isfinite(sums).all()
            or not np.isfinite(gen) or gen == 0 or sums[0] == 0):
        raise ValueError(f"{path}: invalid sums or zero denominator")
    if args.lha_id == 325300 and sums.size != 103:
        raise ValueError(f"{path}: expected 103 members for LHA ID 325300")
    central = sums / sums[0]
    nominal = sums / gen
    ratio = central if args.reference == "central" else nominal
    index = np.arange(sums.size)
    baseline = ratio[0]
    print(f"{path.name}: central / generator nominal = {nominal[0]:.8f}")
    note = f"Member 0 / generator nominal = {nominal[0]:.6f}"
    end = sums.size
    if args.lha_id == 325300:
        end = 101
        delta = np.linalg.norm(central[1:end] - 1)
        note = f"LHA 325300    |    Hessian PDF uncertainty = {delta:.3%}    |    " + note
        print(f"PDF Hessian = {delta:.5%}, excluding alpha_s")
        print(f"alpha_s members / central: {central[101]:.7f}, {central[102]:.7f}")
    k = 1 + np.argmax(abs(central[1:end]-1))
    print(f"Largest member shift relative to central: {k}, {central[k]-1:+.5%}")
    fig, ax = plt.subplots(figsize=(12, 6), layout="constrained")
    fig.suptitle(textwrap.fill(args.title or path.stem, 78), fontsize=16, fontweight="bold")
    ax.set_title(note, fontsize=11, pad=16)
    ax.axhline(1, color="#354154", ls="--", lw=1)
    if baseline != 1:
        ax.axhline(baseline, color="#008876", lw=1, alpha=.7)
    ax.scatter(0, baseline, color="#008876", marker="D", label="Central PDF", zorder=4)
    ax.vlines(index[1:end], baseline, ratio[1:end], color="#80a9d1", lw=1.3)
    ax.scatter(index[1:end], ratio[1:end], color="#185599", s=22,
               label="PDF eigenvectors" if args.lha_id else "Other members", zorder=3)
    if args.lha_id:
        ax.scatter(index[end:], ratio[end:], color="#c64315", marker="^", s=65,
                   label=r"$\alpha_s$ (101, 102)", zorder=4)
    ax.set(xlabel="PDF member index", ylabel="Inclusive weighted yield / " +
           ("central PDF yield" if args.reference == "central" else "nominal generator yield"))
    ax.set_xticks(np.arange(0, sums.size, 10 if sums.size > 25 else 1))
    ax.set_xlim(-1.5, sums.size+.5)
    ax.ticklabel_format(axis="y", style="plain", useOffset=False)
    ax.grid(axis="y", alpha=.2)
    ax.spines[["top","right"]].set_visible(False)
    ax.legend(frameon=False, ncol=3, loc="upper center", bbox_to_anchor=(.5,-.13))
    stem = args.output_dir / f"{path.stem}_pdf_{args.reference}"
    for ext in (".pdf", ".png"):
        fig.savefig(str(stem)+ext, dpi=180)
    plt.close(fig)
    np.savetxt(str(stem)+".csv", np.column_stack((index,sums,central,nominal,100*(central-1))),
               header="index,sum,ratio_to_central,ratio_to_gen,shift_percent_vs_central",
               comments="", delimiter=",", fmt=["%d"]+["%.12g"]*4)
    print(stem, "(.pdf, .png, .csv)")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("files", nargs="+", type=Path)
    p.add_argument("-o","--output-dir", type=Path, default=Path("pdf_plots"))
    p.add_argument("--reference", choices=("central","gen"), default="central")
    p.add_argument("--lha-id", type=int, choices=[325300],
                   help="Only for confirmed 325300 samples. Separate alpha_s and compute Hessian.")
    p.add_argument("--title")
    args = p.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    for path in args.files:
        plot(path, args)
