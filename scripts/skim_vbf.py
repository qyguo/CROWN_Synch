"""Skim CROWN baseline_vbf_srsb with Uproot 5."""
import argparse
from time import perf_counter
from samples_vbf import identify, LUMI, XS, FILTER, canonical_year, SOURCE_YEAR
from pathlib import Path
import awkward as ak
import numpy as np
import uproot

TREE = "data_two_jet_m110To150_VBF"
JETS = [f"jet{i}_{v}" for i in (1, 2) for v in ("pt", "eta", "phi", "mass", "btagDeepFlavQG")]
THEORY = {"LHE_pdf_weights", "LHE_scale_weights", "PS_weights"}


# Domain v17 feature_branches / v33 default_features. Era flags are built by v33.
MODEL = """
diMufsr_kit_BSC_mass diMu-mass_resolution_abs diMu-mass_resolution
dijet_mass log_dijet_mass z_star R_pT delta_eta_jj SoftActivityJetNjets5
min_delta_eta_dimu_jets diMufsr_kit_BSC_pt diMufsr_kit_BSC_eta
log_diMufsr_kit_BSC_pt jet1_pt jet1_eta jet1_phi jet2_pt jet2_eta jet2_phi
""".split()
SHIFT_KEEP = MODEL + """
run lumi event year source_year isMC cate_index is_vbf_leading trg_single_mu24
njets nmuons nelectrons jet1_mass jet2_mass eventWeight weight
w_perjet w_DY w_wjets
""".split()


def categories(d, suffix=""):
    vbf = d["is_vbf_leading"+suffix] == 1
    if suffix:
        # No shifted b counts. Only the selected VBF category is known.
        return np.where(vbf, 3, 0).astype(np.int8)
    top = (d["nbjets_loose"] >= 2) | (d["nbjets_medium"] >= 1)
    vh = (d["nmuon_VHttH_extra"] > 0) | (d["nelectron_VHttH_extra"] > 0)
    return np.select([vbf, top, vh], [3, 1, 2], default=4).astype(np.int8)


def angles(a, b, charge):
    """Rest-frame beam bisectors, +z beam first, negative lepton."""
    q = a+b
    beta = q[1:]/q[0]
    gamma = 1/np.sqrt(1-(beta**2).sum(axis=0))

    def unit(p):
        return p/np.maximum(np.linalg.norm(p, axis=0), 1e-14)

    def boost(e, p):
        dot = (beta*p).sum(axis=0)
        return unit(p+beta*(gamma*gamma/(gamma+1)*dot-gamma*e))

    beam = np.array([[0.], [0.], [1.]])
    u, v = boost(1, beam), boost(1, -beam)
    z = unit(u-v)
    y = unit(np.cross(u.T, v.T).T)
    x = np.cross(y.T, z.T).T
    if not np.all(np.isin(charge, [-1, 1])):
        raise ValueError("Invalid muon charge for Collins-Soper angles")
    mu = np.where(charge < 0, a, b)
    p = boost(mu[0], mu[1:])
    phi = np.arctan2((p*y).sum(axis=0), (p*x).sum(axis=0))
    return np.where(np.hypot(q[1], q[2]) < 1e-10, 0., phi), (p*z).sum(axis=0)


def decorate(d):
    def p4(prefix):
        pt, eta, phi, m = (d[prefix + k].astype(float) for k in ("pt", "eta", "phi", "mass"))
        return np.array([np.hypot(m, pt*np.cosh(eta)), pt*np.cos(phi),
                         pt*np.sin(phi), pt*np.sinh(eta)])

    jj = p4("jet1_") + p4("jet2_")
    e, x, y, z = jj
    d["dijet_mass"] = np.sqrt(np.maximum(0, e*e-x*x-y*y-z*z))
    d["dijet_pt"] = np.hypot(x, y)
    d["dijet_eta"] = np.arcsinh(z / np.maximum(d["dijet_pt"], 1e-12))
    d["dijet_phi"] = np.arctan2(y, x)
    d["delta_eta_jj"] = d["deta_jj_leading"] = abs(d["jet1_eta"]-d["jet2_eta"])
    d["log_dijet_mass"] = np.log(d["dijet_mass"])
    for k in ("pt", "eta", "phi", "mass"):
        d["diMufsr_kit_BSC_"+k] = d["dimuon_fsr_kit_bsc_"+k]
    h = "dimuon_fsr_kit_bsc_"
    m1, m2 = "mu1_fsr_kit_bsc_", "mu2_fsr_kit_bsc_"
    d["phi_CS"], d["cos_theta_CS"] = angles(p4(m1), p4(m2), d["mu1_fromH_charge"])
    mass = d[h+"mass"]
    for i, mu in enumerate((m1, m2), 1):
        d[f"pTMu{i}oMmm"] = d[mu+"pt"]/mass
    # CROWN provides BSC-or-nominal fit errors, no KIT/FSR covariance.
    err = .5*np.hypot(d["mu1_fromH_ptErr"]/d[m1+"pt"], d["mu2_fromH_ptErr"]/d[m2+"pt"])
    d["diMu-mass_resolution"] = err
    d["diMu-mass_resolution_abs"] = err*mass
    d["1oDiMuResolution"] = np.divide(1., err, out=np.full_like(err, -100.), where=err > 0)

    def rapidity(p):
        return np.arctanh(p[3]/p[0])

    y1, y2 = rapidity(p4("jet1_")), rapidity(p4("jet2_"))
    dimu = p4(h)
    d["y_star"] = rapidity(dimu)-(y1+y2)/2
    d["z_star"] = d["y_star"]/np.maximum(abs(y1-y2), 1e-12)
    d["log_z_star"] = np.log(np.maximum(abs(d["z_star"]), 1e-12))
    d["log_diMufsr_kit_BSC_pt"] = np.log(np.maximum(d[h+"pt"], 1e-12))
    d["R_pT"] = np.hypot(x+dimu[1], y+dimu[2])/(d[h+"pt"]+d["jet1_pt"]+d["jet2_pt"])
    for k in ("eta", "phi"):
        for j in ("jet1", "jet2"):
            diff = d[h+k]-d[j+"_"+k]
            if k == "phi":
                diff = (diff+np.pi) % (2*np.pi)-np.pi
            d[f"delta_{k}_dimu_{j}"] = abs(diff)
        d[f"min_delta_{k}_dimu_jets"] = np.minimum(
            d[f"delta_{k}_dimu_jet1"], d[f"delta_{k}_dimu_jet2"])
    d["nleptons"] = d["nmuons"]+d["nelectrons"]
    for i, name in enumerate(("TTH","VH","VBF","GGH"), 1):
        d[name] = d["cate_index"] == i



def weight_variations(d, raw, mask):
    """Multipliers relative to eventWeight. Missing/nonstandard rows stay NaN."""
    n = int(mask.sum())
    for direction in ("up", "down"):
        if "puweight_"+direction in d:
            d["pu_ratio_"+direction] = np.divide(d["puweight_"+direction],d["puweight"],
                out=np.full(n,np.nan), where=d["puweight"]!=0)
        for typ in ("id", "iso"):
            ratio = np.ones(n)
            for i in (1,2):
                key = f"{typ}_wgt_mu_{i}"
                shifted = key+"__MuonEff"+direction
                if shifted not in raw:
                    ratio.fill(np.nan)
                    break
                d[shifted] = raw[shifted][mask]
                ratio *= np.divide(d[shifted], d[key], out=np.full(n,np.nan), where=d[key]!=0)
            d[typ+"_MuonEff"+direction] = ratio
    def members(name, size):
        if name not in d:
            return np.zeros(n, dtype=int), np.full((n,size),np.nan)
        x = d[name]
        return ak.to_numpy(ak.num(x)), ak.to_numpy(ak.fill_none(ak.pad_none(x,size,clip=True),np.nan))
    count, ps = members("PS_weights",4)
    for i,k in enumerate(("ISR_up","FSR_up","ISR_down","FSR_down")):
        d[k] = np.where(count==4,ps[:,i],np.nan)
    count, sc = members("LHE_scale_weights",9)
    central = np.where(count==9,sc[:,4],1.)
    for name,i,j in (("LHEFac_up",5,4),("LHEFac_down",3,3),
                     ("LHERen_up",7,6),("LHERen_down",1,1)):
        d[name] = np.divide(np.where(count==9,sc[:,i],sc[:,j]),central,
                            out=np.full(n,np.nan),where=np.isin(count,[8,9]) & (central!=0))
    # LHA 325300: alpha_s 0.116 and 0.120, interpolate to +/-0.0015.
    count, pdf = members("LHE_pdf_weights",103)
    delta = np.divide(.375*(pdf[:,102]-pdf[:,101]),pdf[:,0],
                      out=np.full(n,np.nan),where=(count==103)&(pdf[:,0]!=0))
    d["alphaS_up"], d["alphaS_down"] = 1+delta, 1-delta
    invalid = [key for key in ("alphaS_up","ISR_up","LHEFac_up","id_MuonEffup",
               "iso_MuonEffup","id_MuonEffdown","iso_MuonEffdown")
               if not np.isfinite(d[key]).all()]
    if invalid:
        print("[warning] unavailable ratios (NaN), check sample weights:", invalid, flush=True)


def skim(args):
    if Path(args.input).resolve() == Path(args.output).resolve():
        raise ValueError("Choose a separate output")
    started = perf_counter()
    print(f"[open] {args.input}", flush=True)
    with uproot.open(args.input) as src:
        t = src["ntuple"]
        keys = set(t.keys())
        mc = "genWeight" in keys
        norm = 1.
        try:
            key = identify(args.input)
        except ValueError:
            if mc and args.xs_pb is None:
                raise
            key = None
        if key and mc != (key != "data"):
            raise ValueError(f"{key} disagrees with presence of genWeight")
        if mc:
            xs = XS[key] if args.xs_pb is None else args.xs_pb
            lumi = LUMI[args.year] if args.lumi_pb is None else args.lumi_pb
            if not (0 < xs < np.inf and 0 < lumi < np.inf):
                raise ValueError("Check cross section and luminosity")
            if key in FILTER:
                if args.dy_filter and args.dy_filter != FILTER[key]:
                    raise ValueError("Conflicting DY filter")
                args.dy_filter = FILTER[key]
            if args.dy_filter and "genvbffilter_flag" not in keys:
                raise ValueError("Missing genvbffilter_flag")
            print(key, "xs_pb", xs, "lumi_pb", lumi, "DY filter", args.dy_filter)
            sw = args.sumw
            if sw is None:
                sw = src["conditions"]["genEventSumw"].array(library="np").sum()
            if not np.isfinite(sw) or not sw:
                raise ValueError("Invalid sum of generator weights")
            norm = xs * lumi / float(sw)
        elif args.xs_pb is not None or args.dy_filter:
            raise ValueError("Expected MC but genWeight missing")
        quick = args.mode == "nominal"
        shifts = [] if quick or not mc else sorted(k[len("is_vbf_leading"):] for k in keys if k.startswith("is_vbf_leading__"))
        if mc and not quick and not shifts:
            raise ValueError("Missing shifted VBF flags, check baseline input")
        vary = JETS + ["njets", "is_vbf_leading"]
        # v12 CROWN uses constant UnitWeights without JES/JER dependencies.
        if args.year not in ("2022", "2022EE", "2023", "2023BPix"):
            vary.append("w_perjet")
        elif shifts and "w_perjet" not in keys:
            raise KeyError("Missing nominal w_perjet for v12 MC")
        cols = {k for k in keys if not k.startswith(("fsrPhoton_", "dnn_")) and "__" not in k and t[k].typename in
                ("float", "double", "bool", "int", "unsigned int", "long", "unsigned long",
                 "int64_t", "uint64_t", "uint32_t", "int32_t", "uint8_t", "int8_t", "uint16_t", "int16_t")}
        cols -= {"qcd_unc_up", "qcd_unc_down"}
        arrays = THEORY.intersection(keys) if mc else set()
        if mc and "w_perjet_variations" in keys:
            arrays.add("w_perjet_variations")
        cols -= {"n"+k for k in THEORY | {"w_perjet_variations"}}
        cols.update(k+s for s in shifts for k in vary)
        if mc:
            missing_weights = (THEORY | {"puweight_up","puweight_down"}) - keys
            if missing_weights:
                print("[warning] missing input weights:", sorted(missing_weights), flush=True)
            cols.update(arrays)
            cols.update(k for k in keys if "__MuonEff" in k)
        n = t.num_entries
        selected = 0
        print(f"[input] MC={mc} normalization={norm} jet shifts={len(shifts)} "
              f"entries={n:,} branches={len(cols)} chunk={args.chunksize:,}", flush=True)
        print(f"[create] {args.output}", flush=True)
        with uproot.recreate(args.output) as out:
            for start in range(0, max(1, t.num_entries), args.chunksize):
                stop = min(start + args.chunksize, n)
                tick = perf_counter()
                print(f"[read] {start:,}..{stop:,} / {n:,}", flush=True)
                a = t.arrays(sorted(cols), entry_start=start, entry_stop=start+args.chunksize,
                             library="ak", how=dict)
                loaded = perf_counter()
                print(f"[compute] read={loaded-tick:.2f}s", flush=True)
                write_time = 0.
                raw = {k: ak.to_numpy(v) for k,v in a.items() if k not in arrays}
                mass = raw["dimuon_fsr_kit_bsc_mass"]
                base = (raw["trg_single_mu24"] == 1) & (mass >= 110) & (mass <= 150)
                if args.dy_filter:
                    base &= raw["genvbffilter_flag"] == int(args.dy_filter == "pass")
                for suffix in [""] + shifts:
                    category = categories(raw, suffix)
                    mask = base & (category == 3)
                    d = {k:v[mask] for k,v in raw.items() if "__" not in k}
                    if suffix:
                        for k in vary:
                            d[k] = raw[k+suffix][mask]
                    d["cate_index"] = category[mask]
                    decorate(d)
                    w = np.full(mask.sum(), norm)
                    d["weight"] = w.copy()
                    d["year"] = np.full(len(w), int(args.year[:4]), np.int32)
                    d["source_year"] = np.full(len(w), SOURCE_YEAR[args.year], np.int32)
                    d["isMC"] = np.full(len(w), int(mc), np.int32)
                    if mc:
                        for k in ("genWeight","puweight","IsoMu24_event_sf_approx",
                                  "id_wgt_mu_1","id_wgt_mu_2","iso_wgt_mu_1","iso_wgt_mu_2"):
                            w *= d[k]
                        if not suffix:
                            for k in arrays:
                                d[k] = ak.to_packed(a[k][mask])
                            weight_variations(d, raw, mask)
                    d["eventWeight"] = w
                    missing = set(MODEL).difference(d)
                    if missing:
                        raise ValueError(f"Missing v17/v33 features: {sorted(missing)}")
                    if suffix:
                        # Keep each migration self-contained, never substitute nominal b counts.
                        d = {k: d[k] for k in SHIFT_KEEP}
                        # CROWN stores only the nominal gen-match label.
                        # Preserve it for migrations absent from the selected nominal tree.
                        for k in ("genvbffilter_flag", "n_jets_matched_genjet"):
                            if k in raw:
                                d[k] = raw[k][mask]
                    if not suffix:
                        selected += len(w)
                    writing = perf_counter()
                    if not suffix:
                        print(f"[write] nominal selected={len(w):,}", flush=True)
                    name = TREE+suffix
                    if start == 0:
                        out.mktree(name, {k: v.type.content if isinstance(v, ak.Array) else v.dtype
                                          for k,v in d.items()})
                    if len(w):
                        for key in arrays.intersection(d):
                            d["n"+key] = ak.to_numpy(ak.num(d[key])).astype(np.int32)
                        out[name].extend(d)
                    write_time += perf_counter()-writing
                elapsed = perf_counter()-loaded
                print(f"[progress] {stop:,}/{n:,} nominal kept={selected:,} "
                      f"compute={elapsed-write_time:.2f}s write={write_time:.2f}s", flush=True)
            print("[close] finalizing output", flush=True)
    print(f"[done] {args.output} nominal={selected:,}/{n:,} total={perf_counter()-started:.2f}s",
          flush=True)


def parse_args(argv=None):
    p = argparse.ArgumentParser(description="Skim unscored Run 3 CROWN VBF ntuples.")
    mode = p.add_mutually_exclusive_group()
    mode.add_argument("--mode", choices=["nominal", "all"], default="all",
                      help="Both save nominal MC weights. all also writes JES/JER trees (default).")
    mode.add_argument("--nominal-only", dest="mode", action="store_const",
                      const="nominal", help="Alias for --mode nominal")
    p.add_argument("-i","--input", required=True)
    p.add_argument("-o","--output", required=True)
    p.add_argument("-y","--year", type=canonical_year, choices=LUMI, required=True)
    p.add_argument("--xs-pb", type=float)
    p.add_argument("--lumi-pb", type=float)
    p.add_argument("--sumw", type=float)
    p.add_argument("--chunksize", type=int, default=30000)
    p.add_argument("--dy-filter", choices=["pass","fail"])
    args = p.parse_args(argv)
    if args.chunksize <= 0:
        p.error("--chunksize must be positive")
    return args


if __name__ == "__main__":
    skim(parse_args())
