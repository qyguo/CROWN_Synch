"""Stream a sample and its extensions directly into one compact sync-v9 tree."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from math import fsum
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import uproot

from skim_inc import COMPACT, FACTORS, normalization, transform, add_dy_filter
from samples_vbf import identify, canonical_year, LUMI


def metadata(path):
    with uproot.open(path) as f:
        t = f["ntuple"]
        mc = "genWeight" in t
        sw = 0.
        if mc:
            a = f["conditions"]["genEventSumw"].array(library="np")
            if not len(a) or not np.isfinite(a).all():
                raise ValueError(f"Invalid conditions in {path}")
            sw = a.sum(dtype=float)
        return t.num_entries, mc, sw, "genvbffilter_flag" in t


def run(args):
    roots = [p.resolve(strict=True) for p in args.dirs]
    if args.chunksize < 1 or not all(p.is_dir() for p in roots):
        raise ValueError("Provide sample directories and positive chunksize")
    if any(r in args.output.resolve().parents for r in roots):
        raise ValueError("Choose output outside the input directories")
    if len({identify(p) for p in roots}) != 1:
        raise ValueError("Only combine extensions of one sample")
    paths = sorted(p.resolve() for r in roots for p in r.rglob("*.root"))
    if not paths or len(paths) != len(set(paths)) or any(
            not any(r in p.parents for p in paths) for r in roots):
        raise ValueError("Empty directory or duplicate ROOT paths")
    print(f"[scan] {len(paths)} files", flush=True)
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        info = []
        for i,item in enumerate(pool.map(metadata,paths),1):
            info.append(item)
            if i%100==0:
                print(f"[conditions] {i}/{len(paths)}",flush=True)
    mc = info[0][1]
    if any(m != mc for _,m,_,_ in info) or mc == (identify(roots[0])=="data"):
        raise ValueError("Inconsistent data/MC input")
    args.input = str(roots[0])
    args.sumw = fsum(v for _,_,v,_ in info) if mc else None
    args.compact = True
    dy = mc and roots[0].name.startswith("DY")
    if len({item[3] for item in info}) != 1 or (dy and not info[0][3]):
        raise ValueError("Missing or inconsistent genvbffilter_flag in input files")
    fields = COMPACT + (("genvbffilter_flag",) if info[0][3] else ())
    norm = normalization(None,args,mc)
    if args.dy_filter and not dy:
        raise ValueError("--dy-filter requires DY")
    print("[skim] entries",sum(x[0] for x in info),"norm",norm,"DY",dy,flush=True)
    args.output.parent.mkdir(parents=True,exist_ok=True)
    with TemporaryDirectory(dir=args.output.parent) as tmp:
        target = Path(tmp)/"skim.root"
        with uproot.recreate(target,compression=uproot.ZSTD(5)) as out:
            pending = []
            size = 0
            tree = None

            def flush():
                if pending:
                    tree.extend({k:np.concatenate([part[k] for part in pending]) for k in fields})
                    pending.clear()

            for i,(path,(n,_,_,_)) in enumerate(zip(paths,info),1):
                if not n and tree is not None:
                    continue
                with uproot.open(path,array_cache=None) as f:
                    t = f["ntuple"]
                    if t.num_entries != n:
                        raise RuntimeError(f"Input changed: {path}")
                    cols = (set(fields)-{"year","source_year","isMC","cate_index",
                            "eventWeight","eventWeight_nojet","w_jet","w_DY","delta_eta_jj"})
                    if mc:
                        cols.update(FACTORS)
                        cols.update(["w_DY","w_jet" if "w_jet" in t else "w_perjet"])
                    if cols-set(t.keys()):
                        raise KeyError(f"{path}: missing {cols-set(t.keys())}")
                    for start in range(0,max(n,1),args.chunksize):
                        raw=t.arrays(sorted(cols),entry_start=start,entry_stop=start+args.chunksize,
                                     library="np",how=dict)
                        d=transform(raw,args,norm,mc,dy)
                        if tree is None:
                            tree=out.mktree("ntuple",{k:v.dtype for k,v in d.items()})
                        if len(d["event"]):
                            pending.append(d)
                            size+=len(d["event"])
                        if size>=args.chunksize:
                            flush()
                            size=0
                if i%25==0 or i==len(paths):
                    print(f"[skim] {i}/{len(paths)} kept {tree.num_entries+size}",flush=True)
            flush()
            kept=tree.num_entries
        with uproot.open(target) as check:
            if check["ntuple"].num_entries != kept:
                raise RuntimeError("Output verification failed")
        target.replace(args.output)
    print("[done]",args.output,kept,"events",len(fields),"branches")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("-i","--dirs",nargs="+",type=Path,required=True)
    p.add_argument("-o","--output",type=Path,required=True)
    p.add_argument("-y","--year",required=True,type=canonical_year,choices=LUMI)
    p.add_argument("--workers",type=int,default=4)
    p.add_argument("--chunksize",type=int,default=100000)
    p.add_argument("--keep-trigger-fail",action="store_true")
    add_dy_filter(p)
    p.add_argument("--xs-pb",type=float)
    p.add_argument("--lumi-pb",type=float)
    run(p.parse_args())
