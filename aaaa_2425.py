"""Print one runnable bash script for a directory of merged CROWN files."""
import sys
import argparse
from pathlib import Path
from shlex import join
from scripts.samples_vbf import identify, output_name, LUMI, XS, FILTER, canonical_year


def generate(year, mode, src, dest):
    src, dest = src.resolve(), dest.resolve()
    if src == dest:
        raise ValueError("Use separate input and output directories")
    files = sorted(src.glob("*.root"))
    if not files:
        raise ValueError(f"No ROOT files in {src}")
    jobs = [(f, identify(f)) for f in files]
    data = [f for f,k in jobs if k == "data"]
    merged = [f for f in data if f.stem.lower() in
              ("data","muon","muon_"+year[2:],"muon_"+year)]
    if len(merged)>1:
        raise ValueError(f"Multiple merged data files: {merged}")
    if merged and len(data)>1:
        print(f"Using {merged[0].name}, skipping {len(data)-1} data parts", file=sys.stderr)
        jobs = [(f,k) for f,k in jobs if k != "data" or f in merged]
        data = merged
    cmds = ["#!/usr/bin/env bash", "set -euo pipefail", join(["mkdir","-p",str(dest)])]
    seen = {}
    parts = []
    script = str(Path(__file__).resolve().parent/"scripts/skim_vbf.py")
    for path, key in jobs:
        out = dest/output_name(path,key)
        if key == "data" and len(data)>1:
            out = dest/"data_parts"/path.name
            parts.append(str(out))
            if len(parts)==1:
                cmds.append(join(["mkdir","-p",str(out.parent)]))
        if out in seen:
            raise ValueError(f"{path} and {seen[out]} both map to {out}. Merge extensions first.")
        seen[out] = path
        cmd = [sys.executable,script,"-i",str(path),"-o",str(out),"-y",year,"--mode",mode]
        if key in FILTER:
            cmd += ["--dy-filter",FILTER[key]]
        cmds.extend([f"# {key}  xs_pb={XS.get(key,'data')}  lumi_pb={LUMI[year]}",join(cmd)])
    if parts:
        cmds.append(join(["hadd","-f",str(dest/"data.root"),*parts]))
    return "\n".join(cmds)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("-y","--year",type=canonical_year, choices=LUMI,required=True)
    p.add_argument("-i","--input-dir",type=Path)
    p.add_argument("-o","--output-dir",type=Path)
    p.add_argument("--mode",choices=["nominal","all"],default="nominal")
    args = p.parse_args()
    base = Path("/eos/user/q/qguo/vbfhmm")/(args.year+"_Horn")
    print(generate(args.year,args.mode,args.input_dir or base/"After_hadd",
                   args.output_dir or base/"skimmed_ntuples"/("SRSB_fast" if args.mode=="nominal" else "SRSB")))
