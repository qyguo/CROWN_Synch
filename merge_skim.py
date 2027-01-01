"""Run from skim_26. Input layout: BASE/<sample name>/**/*.root."""
import argparse
import math
import hashlib
import json
import subprocess
import sys
import tempfile
from pathlib import Path
import uproot
from scripts.samples_vbf import identify, output_name, canonical_year, LUMI, FILTER


def inspect(path, mc):
    with uproot.open(path) as f:
        t = f["ntuple"]
        if ("genWeight" in t) != mc:
            raise ValueError(f"Unexpected data/MC schema in {path}")
        weights = f["conditions"]["genEventSumw"].array(library="np") if mc else []
        if mc and not len(weights):
            raise ValueError(f"Missing sumw in {path}")
        return t.num_entries, math.fsum(weights), t.typenames()


def merge(files, dest, mc):
    total = empty = 0
    sums = []
    schema = None
    with tempfile.TemporaryDirectory(dir=dest.parent) as tmp:
        listing = Path(tmp)/"inputs.txt"
        with listing.open("w") as out:
            for i, path in enumerate(files, 1):
                if i == 1 or i % 100 == 0:
                    print(f"[check] {dest.name} {i}/{len(files)}", flush=True)
                n, sw, types = inspect(path, mc)
                sums.append(sw)
                total += n
                empty += n == 0
                if not mc and not n:
                    continue
                if schema is not None and types != schema:
                    raise ValueError(f"Inconsistent ntuple schema: {path}")
                schema = types
                print(path, file=out)
        print(f"[merge] {dest.name} entries={total} empty={empty} sumw={math.fsum(sums)}", flush=True)
        if not total:
            raise ValueError(f"No selected events in {dest.name}")
        merged = Path(tmp)/dest.name
        subprocess.run(["hadd","-O","-v","1","-n","64",str(merged),"@"+str(listing)],check=True)
        n, sw, types = inspect(merged, mc)
        if n != total or types != schema or not math.isclose(sw,math.fsum(sums),rel_tol=1e-8,abs_tol=1e-8):
            raise ValueError(f"Merge verification failed: {dest} entries={n} sumw={sw}")
        merged.replace(dest)


def partition(files, manifest, year):
    by_name = {f.name: f for f in files}
    if len(by_name) != len(files):
        raise ValueError(f"Duplicate ROOT basenames for {manifest}. Need unique source IDs.")
    if len(files) < 2:
        raise ValueError("Need at least two files per shared sample")
    names = sorted(by_name, key=lambda n: hashlib.sha256(n.encode()).digest())
    cut = min(len(names)-1, round(0.8*len(names)))
    parts = {"2025": names[:cut], "2026": names[cut:]}
    manifest.parent.mkdir(parents=True, exist_ok=True)
    try:
        with manifest.open("x") as f:
            json.dump(parts, f, indent=2)
    except FileExistsError:
        if json.loads(manifest.read_text()) != parts:
            raise ValueError(f"Input filenames changed since {manifest}. Check both years.")
    print(f"[split] {year}: {len(parts[year])}/{len(names)} files, {manifest}",flush=True)
    return [by_name[n] for n in parts[year]]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("-i",type=Path,required=True)
    p.add_argument("-o",type=Path,required=True,help="New output directory")
    p.add_argument("-y",type=canonical_year,choices=LUMI,required=True)
    p.add_argument("--mode",choices=["nominal","all"],default="nominal")
    split = p.add_mutually_exclusive_group()
    split.add_argument("--share-all-mc", action="store_true",
                       help="Split every MC sample 80:20 across 2025/26, keep each year's data intact")
    split.add_argument("--split-shared-dy", action="store_true")
    split.add_argument("--shared-backgrounds-only", action="store_true",
                       help="Only DY inclusive/filtered, TTTo2L2Nu and EWK LLJJ, split 80:20")
    p.add_argument("--plan-only", action="store_true", help="Write/check manifests without hadd or skim")
    p.add_argument("--merge-only",action="store_true")
    p.add_argument("--pattern",default="*",help="Sample directory glob, e.g. Muon*")
    a = p.parse_args()
    shared = a.split_shared_dy or a.shared_backgrounds_only or a.share_all_mc
    if shared and a.y not in ("2025","2026"):
        p.error("Shared splitting requires 2025 or 2026")
    base = a.i.resolve()
    groups = {}
    for folder in sorted(base.glob(a.pattern)):
        if not folder.is_dir() or folder.name in ("After_hadd","skimmed_ntuples") or folder == a.o.resolve():
            continue
        if a.shared_backgrounds_only:
            if not folder.name.lower().startswith(("dy","ttto2l2nu","ewk")):
                continue
            key = identify(folder.name+".root")
            if key not in FILTER and key not in {"TTTo2L2Nu","EWK_LLJJ_M50","EWK_LLJJ_M105To160"}:
                continue
        files = sorted(folder.rglob("*.root"))
        if not files:
            continue
        name = folder.name+".root"
        if identify(name) == "data":
            name = "Muon_"+a.y[2:]+".root"
        groups.setdefault(name,[]).extend(files)
    if not groups:
        p.error("No sample directories matched")
    if shared:
        for name in groups:
            key = identify(name)
            if key != "data" and (key in FILTER or a.shared_backgrounds_only or a.share_all_mc):
                tag = key if key in FILTER else Path(output_name(Path(name),key)).stem
                groups[name] = partition(groups[name], a.o/"manifests"/(tag+".json"), a.y)
        if a.shared_backgrounds_only or a.share_all_mc:
            tags = sorted(output_name(Path(n),identify(n)) for n in groups if identify(n) != "data")
            if not tags:
                p.error("No shared MC samples found")
            inventory = a.o/"manifests"/("all_mc_samples.json" if a.share_all_mc else "shared_samples.json")
            if inventory.exists():
                if json.loads(inventory.read_text()) != tags:
                    p.error("Shared sample lists differ between years")
            else:
                inventory.write_text(json.dumps(tags,indent=2))
        a.o = a.o/a.y
    merged = a.o/"After_hadd"
    if a.share_all_mc:
        skim = base/"skimmed_ntuples"/f"SRSB_{a.mode}_shared"
    else:
        skim = a.o/"skimmed_ntuples"/("SRSB_"+a.mode)
    if not a.merge_only:
        print(f"[skim output] {skim}", flush=True)
    jobs = {}
    for name, files in groups.items():
        key = identify(name)
        out = skim/output_name(Path(name),key)
        if out in jobs or out.exists() or (merged/name).exists():
            p.error(f"Duplicate or existing output for {name}: {out}")
        jobs[out] = (merged/name,key,files)
    if a.plan_only:
        return
    merged.mkdir(parents=True,exist_ok=True)
    for out,(src,key,files) in jobs.items():
        merge(files,src,key!="data")
        if a.merge_only:
            continue
        skim.mkdir(parents=True,exist_ok=True)
        cmd = [sys.executable,str(Path(__file__).resolve().parent/"scripts/skim_vbf.py"),
               "-i",str(src),"-o",str(out),"-y",a.y,"--mode",a.mode]
        if key in FILTER:
            cmd += ["--dy-filter",FILTER[key]]
        subprocess.run(cmd,check=True)


if __name__ == "__main__":
    main()
