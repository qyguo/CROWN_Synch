"""Inclusive nominal sync-v9 skim. eventWeight already includes jet factors."""
import argparse
from pathlib import Path
import numpy as np
import uproot
from samples_vbf import identify, XS, FILTER, LUMI, SOURCE_YEAR, canonical_year
from skim_vbf import decorate

CHANNELS = ("is_TTH", "is_VH", "is_VBF", "is_GGH")
REGIONS = ("is_ZCR", "is_SB", "is_SR")
FACTORS = ("genWeight","puweight","IsoMu24_event_sf_approx","id_wgt_mu_1",
           "id_wgt_mu_2","iso_wgt_mu_1","iso_wgt_mu_2")


COMPACT = ("run","lumi","event","year","source_year","isMC","cate_index",
           *CHANNELS,*REGIONS,"trg_single_mu24","eventWeight","eventWeight_nojet",
           "w_jet","w_DY","njets","nbjets_loose","nbjets_medium",
           "nmuon_VHttH_extra","nelectron_VHttH_extra","dijet_mass","delta_eta_jj",
           *(prefix+k for prefix in ("mu1_fsr_kit_bsc_", "mu2_fsr_kit_bsc_",
                                      "dimuon_fsr_kit_bsc_", "jet1_", "jet2_")
             for k in ("pt","eta","phi","mass")))


def compact_fields(source):
    return COMPACT + (("genvbffilter_flag",) if "genvbffilter_flag" in source else ())


def add_dy_filter(parser):
    parser.add_argument("--dy-filter", choices=["none","auto","pass","fail"], default="none",
                        help="Default none keeps both flag values. auto stitches known DY 105-160 samples.")


def slim_existing(args,t):
    fields = compact_fields(t)
    missing = set(COMPACT)-set(t.keys())
    if missing:
        raise ValueError(f"Expected a completed inclusive skim. Missing {sorted(missing)}")
    args.output.parent.mkdir(parents=True,exist_ok=True)
    with uproot.recreate(args.output,compression=uproot.ZSTD(5)) as out:
        tree = out.mktree("ntuple",{k:t[k].interpretation.numpy_dtype for k in fields})
        for a in t.iterate(list(fields),step_size=args.chunksize,library="np",how=dict):
            tree.extend(a)
        print("entries",tree.num_entries,"branches",len(fields))


def normalization(src, args, mc):
    if args.dy_filter in ("none", "auto") and not mc:
        args.dy_filter = None
    if not mc:
        if any(x is not None for x in (args.xs_pb,args.sumw,args.dy_filter,args.lumi_pb)):
            raise ValueError("MC options supplied but genWeight is missing")
        return 1.
    try:
        key = identify(args.input)
    except ValueError:
        if args.xs_pb is None:
            raise
        key = None
    if key == "data":
        raise ValueError("Data filename with MC weights")
    if args.dy_filter == "auto":
        args.dy_filter = FILTER.get(key)
    elif args.dy_filter == "none":
        args.dy_filter = None
    elif args.dy_filter and key in FILTER and args.dy_filter != FILTER[key]:
        raise ValueError("Conflicting DY stitching selection")
    xs = XS[key] if args.xs_pb is None else args.xs_pb
    lumi = LUMI[args.year] if args.lumi_pb is None else args.lumi_pb
    sw = args.sumw
    if sw is None:
        sw = src["conditions"]["genEventSumw"].array(library="np").sum(dtype=float)
    if not (0 < xs < np.inf and 0 < lumi < np.inf and np.isfinite(sw) and sw):
        raise ValueError("Invalid xs, lumi or sumw")
    print("xs_pb",xs,"lumi_pb",lumi,"sumw",sw,"DY stitching",args.dy_filter)
    return xs*lumi/sw


def apply_weights(d, norm, mc, dy):
    w = np.full(len(d["event"]), norm if mc else 1., dtype=float)
    d["weight"] = w.copy()
    if mc:
        for k in FACTORS:
            w *= d[k]
        if "w_jet" not in d:
            d["w_jet"] = d["w_perjet"]
    else:
        d["w_jet"] = np.ones_like(w)
        d["w_DY"] = np.ones_like(w)
    d["eventWeight_nojet"] = w.copy()
    if mc:
        w *= d["w_jet"]
        if dy:
            w *= d["w_DY"]
    if not np.isfinite(w).all():
        raise ValueError("Nonfinite eventWeight")
    d["eventWeight"] = w


def transform(d, args, norm, mc, dy):
    mass = d["dimuon_fsr_kit_bsc_mass"]
    mask = (mass >= 70) & (mass <= 150)
    if not args.keep_trigger_fail:
        mask &= d["trg_single_mu24"] == 1
    if args.dy_filter:
        mask &= d["genvbffilter_flag"] == int(args.dy_filter == "pass")
    d = {k:v[mask] for k,v in d.items()}
    for group in (CHANNELS, REGIONS):
        flags = np.stack([d[k] for k in group])
        if not np.all(flags.sum(axis=0)==1):
            raise ValueError(f"Expected exactly one flag in {group}")
    d["cate_index"] = (np.argmax([d[k] for k in CHANNELS],axis=0)+1).astype(np.int32)
    for k,v in (("year",int(args.year[:4])),("source_year",SOURCE_YEAR[args.year]),("isMC",mc)):
        d[k] = np.full(len(d["event"]),v,np.int32)
    apply_weights(d,norm,mc,dy)
    # Keep raw CROWN scalars, including jet sentinels. Only add derived fields.
    if getattr(args,"compact",False):
        d["delta_eta_jj"] = np.where(d["njets"]>=2,abs(d["jet1_eta"]-d["jet2_eta"]),-100.)
        if "dijet_mass" not in d:
            temp = dict(d)
            with np.errstate(all="ignore"):
                decorate(temp)
            d["dijet_mass"] = np.where(d["njets"]>=2,temp["dijet_mass"],-100.)
        return {k:d[k] for k in compact_fields(d)}
    temp = dict(d)
    for i in (1,2):
        for field in ("pt","eta","phi","mass"):
            k = f"jet{i}_{field}"
            temp[k] = np.where(d["njets"]>=i,d[k],1. if field=="pt" else 0.)
    with np.errstate(divide="ignore",invalid="ignore"):
        decorate(temp)
    for k in temp.keys()-d.keys():
        v = temp[k]
        if k.startswith(("dijet_","log_dijet","delta_eta_jj","deta_jj","min_delta_")) or k in (
                "z_star","y_star","log_z_star","R_pT") or k.endswith("_dimu_jet2"):
            v = np.where(d["njets"]>=2,v,-100.)
        elif k.endswith("_dimu_jet1"):
            v = np.where(d["njets"]>=1,v,-100.)
        d[k] = v
    return d


def skim(args):
    if Path(args.input).resolve()==args.output.resolve() or args.chunksize<=0:
        raise ValueError("Use a separate output and positive chunksize")
    with uproot.open(args.input) as src:
        t = src["ntuple"]
        if getattr(args,"slim_existing",False):
            return slim_existing(args,t)
        if not args.year:
            raise ValueError("Provide --year for CROWN input")
        mc = "genWeight" in t
        dy = mc and Path(args.input).name.startswith("DY")
        if dy and "genvbffilter_flag" not in t:
            raise KeyError("DY input missing genvbffilter_flag")
        norm = normalization(src,args,mc)
        if args.dy_filter and not dy:
            raise ValueError("DY filter requires a DY input filename")
        # Exclude jagged diagnostics and their counters, as in the scalar VBF skim.
        counts = {b.count_branch.name for b in t.values() if getattr(b,"count_branch",None) is not None}
        cols = [k for k,b in t.items() if k not in counts and "__" not in k
                and isinstance(b.interpretation,uproot.interpretation.numerical.AsDtype)
                and not b.interpretation.numpy_dtype.shape]
        print("MC",mc,"apply w_DY",dy,"normalization",norm,"entries",t.num_entries)
        args.output.parent.mkdir(parents=True,exist_ok=True)
        compact = getattr(args,"compact",False)
        if compact and "dijet_mass" in cols:
            keep = set(COMPACT) | set(FACTORS) | {"w_perjet","genvbffilter_flag"}
            cols = [k for k in cols if k in keep]
        with uproot.recreate(args.output,compression=uproot.ZSTD(5) if compact else uproot.ZLIB(1)) as out:
            for start in range(0,max(t.num_entries,1),args.chunksize):
                raw = t.arrays(cols,entry_start=start,entry_stop=start+args.chunksize,library="np",how=dict)
                d = transform(raw,args,norm,mc,dy)
                if not start:
                    print("output branches",len(d))
                    tree = out.mktree("ntuple",{k:v.dtype for k,v in d.items()})
                if len(d["event"]):
                    tree.extend(d)
                print("selected",tree.num_entries,flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("-i","--input",required=True)
    p.add_argument("-o","--output",type=Path)
    p.add_argument("-y","--year",type=canonical_year,choices=LUMI)
    p.add_argument("--chunksize",type=int,default=30000)
    p.add_argument("--keep-trigger-fail",action="store_true",help="Also retain trigger failures for sync checks")
    add_dy_filter(p)
    for key in ("xs-pb","lumi-pb","sumw"):
        p.add_argument("--"+key,type=float)
    modes = p.add_mutually_exclusive_group()
    modes.add_argument("--compact",action="store_true",help="Write only the compact sync branches from CROWN")
    modes.add_argument("--slim-existing",action="store_true",help="Project a completed skim without reweighting or filtering")
    modes.add_argument("--inspect",action="store_true",help="Report branch count and compressed sizes")
    args = p.parse_args()
    if args.inspect:
        with uproot.open(args.input) as f:
            t = f["ntuple"]
            print("entries",t.num_entries,"branches",len(t.keys()))
            for k,b in sorted(t.items(),key=lambda kv:-kv[1].compressed_bytes):
                print(f"{k:40} {b.compressed_bytes/1e6:.3f} MB")
    else:
        if not args.output:
            p.error("Provide --output")
        skim(args)
