#!/usr/bin/env python3
"""Generate VBF H->mumu Combine datacards for Run-3 eras."""
# python3 generate_vbf_datacards_v2.py --era all --output-dir vbfHmm_dnn_v1 --prefix vbf_ch3

from __future__ import annotations

import argparse
import re
from copy import copy
from pathlib import Path
import tempfile
import numpy as np
import uproot


ERAS = ("2022", "2022EE", "2023", "2023BPix", "2024", "2025", "2026")
ERA_TAG = {
    "2022": "22",
    "2022EE": "22EE",
    "2023": "23",
    "2023BPix": "23BPix",
    "2024": "24",
    "2025": "25",
    "2026": "26",
}
# Official CMS Lumi POG recommendation (updated December 2025) for a
# simultaneous 2022+2023+2024 combination. Sub-eras use their calendar-year
# coefficients. The preliminary 2025 uncertainty is independent of prior years.
LUMI_NUISANCES = {
    "2022": (("lumi_1", "1.0138"),),
    "2022EE": (("lumi_1", "1.0138"),),
    "2023": (("lumi_1", "1.0017"), ("lumi_2", "1.0127")),
    "2023BPix": (("lumi_1", "1.0017"), ("lumi_2", "1.0127")),
    "2024": (("lumi_1", "1.0020"), ("lumi_2", "1.0068"), ("lumi_3", "1.0144")),
    "2025": (("lumi_2025", "1.05"),),
    "2026": (("lumi_2026", "1.05"),),
}
REGIONS = ("SR", "SB")
PROCESSES = ("qqH_hmm", "ggH_hmm", "vh_hmm", "tth_hmm", "rare_hmm", "DYJ01", "DYJ2", "EWKZ", "VV", "Top")


RUN3_JER = (
    "jerbarrel",
    "jerendcap1",
    "jerendcap2highpt",
    "jerendcap2lowpt",
    "jerforwardhighpt",
    "jerforwardlowpt",
)

COMMON_JES = ("jesAbsolute", "jesBBEC1", "jesEC2", "jesFlavorQCD", "jesHF", "jesRelativeBal")
#COMMON_SHAPES = ("muonid", "muoniso")
COMMON_SHAPES = ("id_MuonEff", "iso_MuonEff")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--era", choices=("all",) + ERAS, default="all")
    parser.add_argument("--output-dir", type=Path, default=Path("datacards"))
    parser.add_argument(
        "--prefix",
        default="vbf_ch3",
        help="Prefix used by the channel and ROOT file names.",
    )
    parser.add_argument("--shape-dir", type=Path, default=Path("."))
    parser.add_argument("--no-dy-shifts", action="store_true")
    parser.add_argument("--pdf", choices=["hessian","replicas"], default="hessian")
    parser.add_argument("--alpha-s", action="store_true", help="Include separate alphaS for signals, DY and EWKZ")
    parser.add_argument("--vbf-ps", choices=["alternative","weights","none"], default="alternative")
    parser.add_argument("--exclude-rare", action="store_true", help="Drop rare_hmm in both channels and the packed ROOT file")
    parser.add_argument("--auto-rebin", action="store_true",
                        help="Merge adjacent bins within each region until all templates are nonnegative")
    parser.add_argument("--pdf-mode",choices=["old","A","B","all"],default="old")
    args = parser.parse_args()
    if args.pdf_mode!="old" and args.pdf!="hessian":
        parser.error("A/B require --pdf hessian")
    args.processes = tuple(p for p in PROCESSES if not (args.exclude_rare and p == "rare_hmm"))
    return args


def channel(prefix: str, era: str, region: str) -> str:
    return f"{prefix}_{ERA_TAG[era]}_vbfHmm_{region}"


def values_for_processes(processes, selected: set[str], value: str = "1.0") -> list[str]:
    once = [value if process in selected else "-" for process in processes]
    return once * len(REGIONS)


def nuisance(name: str, kind: str, values: list[str]) -> str:
    return f"{name:<32} {kind:<8} " + " ".join(f"{item:<8}" for item in values).rstrip()


def shape_nuisances(era: str) -> tuple[str, ...]:
    jer = RUN3_JER if era in {"2022", "2022EE", "2023", "2023BPix", "2024", "2025", "2026"} else ("JER",)
    era_jes = (
        f"jesAbsolute_{era}",
        f"jesBBEC1_{era}",
        f"jesEC2_{era}",
        f"jesHF_{era}",
        f"jesRelativeSample_{era}",
    )
    return jer + COMMON_JES + era_jes + COMMON_SHAPES


def mappings(era, args):
    # Card name -> process -> original ROOT suffix (without Up/Down).
    rows = {}

    def add(name, proc, source=None):
        rows.setdefault(name, {})[proc] = source or name

    for proc in args.processes:
        for key in (*shape_nuisances(era), "pileup"):
            if args.no_dy_shifts and proc in ("DYJ01","DYJ2") and key.startswith(("jes","jer")):
                continue
            add(key, proc)
    for tag in "Jet01 Mjj1000 Mjj120 Mjj1500 Mjj350 Mjj60 Mjj700 PTH200 Pt25 Yield".split():
        add("THU_VBF_"+tag, "qqH_hmm")
    for tag in "Mu Res Mig01 Mig12 VBF2j VBF3j PT60 PT120 qmtop".split():
        add("THU_ggH_"+tag, "ggH_hmm")
    for proc, group in {"qqH_hmm":"vbfHmm", "ggH_hmm":"ggH", "DYJ01":"DY",
                        "DYJ2":"DY", "EWKZ":"EWKZ"}.items():
        # Run 2 VBF card applies PDFX only to DYJ2 among DY processes.
        if proc != "DYJ01":
            if args.pdf_mode=="B":
                indices = []
                for region in REGIONS:
                    path = args.shape_dir/f"{args.prefix}_vbfHmm_dnn_t_{region}_{era}_domain_withSyst_splitDY.root"
                    with uproot.open(path) as f:
                        pattern = re.compile(fr"{proc}_PDFB([0-9]+){group}Up")
                        indices.append(sorted(int(m[1]) for k in f.keys(cycle=False)
                                              if (m:=pattern.fullmatch(k))))
                if not indices[0] or any(v!=list(range(len(indices[0]))) for v in indices):
                    raise ValueError(f"Missing or inconsistent PCA shapes for {proc}. Run combine_vbf.py --pdf-mode all")
                for i in indices[0]:
                    add(f"PDFPC{i}{group}_{era}",proc,f"PDFB{i}{group}")
            else:
                for i in range(3):
                    src = f"PDFA{i}{group}" if args.pdf_mode=="A" else f"PDF{proc}_{args.pdf}{i}"
                    add(f"PDFX{i}{group}",proc,src)
        if args.alpha_s:
            add("alphaS", proc, "alphaSAcceptance" if proc.endswith("_hmm") else "alphaS")
    for proc in ("DYJ01","DYJ2","EWKZ","Top","VV"):
        for label in ("LHEFac","LHERen"):
            add(label+("DY" if proc.startswith("DYJ") else proc), proc, label+proc)
    add("EWKPS","EWKZ")
    if args.vbf_ps == "alternative":
        add("VBFPS","qqH_hmm")
    elif args.vbf_ps == "weights":
        for key in ("ISR","FSR"):
            add(key,"qqH_hmm")
    return rows


def partition(values):
    # Longest common partition. Prefer retaining high-score boundaries on ties.
    n = values.shape[1]
    best = {0:[0]}
    for end in range(1,n+1):
        choices = [best[start]+[end] for start in range(end) if start in best
                   and np.all(values[:,start:end].sum(axis=1)>=0)]
        if choices:
            best[end] = max(choices,key=lambda x:(len(x),x[::-1]))
    if n not in best:
        raise ValueError("No common nonnegative partition. Check total yields and sample weights.")
    return best[n]


def merged_hist(h, bounds, name):
    from uproot.writing.identify import to_TH1x, to_TAxis
    edges = h.axis().edges()[bounds].astype(float)
    def merge(x):
        return np.array([x[0]]+[x[i+1:j+1].sum() for i,j in zip(bounds,bounds[1:])]+[x[-1]],float)
    stats = [h.member(k) for k in ("fEntries","fTsumw","fTsumw2","fTsumwx","fTsumwx2")]
    return to_TH1x(name,h.title,merge(h.values(flow=True)),*stats,
                   merge(h.variances(flow=True)),
                   to_TAxis("xaxis","",len(edges)-1,edges[0],edges[-1],edges))


def pack(era, args, rows, target):
    # Copy TH1 objects directly to retain Sumw2 and variable bin edges.
    missing = []
    with uproot.recreate(target) as out:
        for region in REGIONS:
            ch = channel(args.prefix, era, region)
            path = args.shape_dir / f"{args.prefix}_vbfHmm_dnn_t_{region}_{era}_domain_withSyst_splitDY.root"
            pairs = [(p,p) for p in ("data_obs",*args.processes)]
            for name, procs in rows.items():
                for proc, source in procs.items():
                    for side in ("Up","Down"):
                        pairs.append((f"{proc}_{source}{side}", f"{proc}_{name}{side}"))
            with uproot.open(path) as f:
                edges = f["data_obs"].axis().edges()
                histograms = {}
                negative = []
                for src,dst in pairs:
                    if src not in f:
                        missing.append(f"{region} {src}")
                        continue
                    h = f[src]
                    if not np.array_equal(h.axis().edges(),edges) or not np.isfinite(h.values()).all():
                        raise ValueError(f"{path} {src} invalid bins")
                    histograms[dst] = h
                    for b in np.flatnonzero(h.values()<0):
                        negative.append(f"{region} {src} bin {b+1} [{edges[b]}, {edges[b+1]}] "
                                        f"yield={h.values()[b]:.7g} error={h.errors()[b]:.7g}")
                        if src=="data_obs" or h.values().sum()<0:
                            raise ValueError(f"{negative[-1]} total={h.values().sum()} check input weights")
                bounds = None
                if negative:
                    print(f"{path} has {len(negative)} negative bins")
                    print("\n".join(negative[:10]))
                    if not args.auto_rebin:
                        raise ValueError("Inspect weights or use --auto-rebin for common adjacent-bin merging")
                    bounds = partition(np.stack([h.values() for h in histograms.values()]))
                    print(region, "merged edges", edges[bounds].tolist())
                for dst,h in histograms.items():
                    out[f"{ch}/{dst}"] = h if bounds is None else merged_hist(h,bounds,dst)
    if missing:
        raise ValueError("Required templates missing. Check PDFX fits and shift options.\n"+"\n".join(missing))


def render_card(era, prefix, rows, root_file, processes):
    channels = [channel(prefix, era, region) for region in REGIONS]
    expanded_channels = [name for name in channels for _ in processes]
    expanded_processes = list(processes) * len(REGIONS)
    expanded_ids = list(range(1-processes.index("DYJ01"), len(processes)-processes.index("DYJ01")+1)) * len(REGIONS)
    separator = "-" * 150

    lines = [
        "imax 2 number of bins",
        f"jmax {len(processes) - 1} number of processes minus 1",
        "kmax * number of nuisance parameters",
        separator,
    ]
    for name in channels:
        lines.append(f"shapes * {name} {root_file} $CHANNEL/$PROCESS $CHANNEL/$PROCESS_$SYSTEMATIC")
    lines.extend(
        [
            separator,
            "bin          " + "  ".join(channels),
            "observation  " + "  ".join("-1" for _ in channels),
            separator,
            "bin      " + " ".join(f"{item:<28}" for item in expanded_channels).rstrip(),
            "process  " + " ".join(f"{item:<28}" for item in expanded_processes).rstrip(),
            "process  " + " ".join(f"{item:<28}" for item in expanded_ids).rstrip(),
            "rate     " + " ".join(f"{'-1':<28}" for _ in expanded_processes).rstrip(),
            separator,
            nuisance("BR_mm", "lnN", values_for_processes(processes, {"qqH_hmm", "ggH_hmm","vh_hmm", "tth_hmm", "rare_hmm"}, "1.0123")),
        ]
    )
    for name, value in LUMI_NUISANCES[era]:
        lines.append(nuisance(name, "lnN", [value] * len(expanded_processes)))
    for name, procs in rows.items():
        lines.append(nuisance(name, "shape", values_for_processes(processes, set(procs),"1")))
    for name in channels:
        #lines.append(f"XSecAndNormDY rateParam  {name} DYJ01      1 [0.2,5]")
        lines.append(f"XSecAndNorm{era}DY rateParam  {name} DYJ01      1 [0.2,5]")
    for name in channels:
        lines.append(f"{name} autoMCStats 0 1 1")
    #lines.append(nuisance(XSecNor, "lnN", values_for_processes(processes, {"DYJ01"}, value="0.8"),))

    exp = [k for k in rows if k.startswith(("jer","jes")) or k in (*COMMON_SHAPES,"pileup")]
    groups = {"theory":["BR_mm"]+[k for k in rows if k not in exp],
              "experimental":exp+[k for k,_ in LUMI_NUISANCES[era]],
              "NormDYJ01":[f"XSecAndNorm{era}DY"],
              "PDF":[k for k in rows if k.startswith("PDF") or k=="alphaS"],
              "THU_VBF":[k for k in rows if k.startswith("THU_VBF_")],
              "THU_ggH":[k for k in rows if k.startswith("THU_ggH_")],
              "QCDscale":[k for k in rows if k.startswith("LHE")],
              "PS":[k for k in rows if k in ("VBFPS","EWKPS","ISR","FSR")],
              "JES":[k for k in rows if k.startswith("jes")],
              "JER":[k for k in rows if k.startswith("jer")],
              "MuonEff":list(COMMON_SHAPES),"Lumi":[k for k,_ in LUMI_NUISANCES[era]]}
    for group, names in groups.items():
        if names:
            lines.append(f"{group} group = " + " ".join(names))
    return "\n".join(lines) + "\n"


def main() -> None:
    args = parse_args()
    modes = ("A","B","old") if args.pdf_mode=="all" else (args.pdf_mode,)
    for mode in modes:
        selected = copy(args)
        selected.pdf_mode = mode
        generate(selected)


def generate(args):
    eras = ERAS if args.era == "all" else (args.era,)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    for era in eras:
        suffix = "" if args.pdf_mode=="old" else "_"+args.pdf_mode
        output = args.output_dir / f"vbfHmm_dnn_{era}_v2{suffix}.txt"
        root = output.with_suffix(".inputs.root")
        rows = mappings(era,args)
        card = render_card(era,args.prefix,rows,root.name,args.processes)
        with tempfile.TemporaryDirectory(dir=args.output_dir) as tmp:
            temp = Path(tmp)/root.name
            pack(era,args,rows,temp)
            temp.replace(root)
        output.write_text(card,encoding="utf-8")
        print(output,root,len(rows),"shape nuisances")


if __name__ == "__main__":
    main()