"""Skim CROWN baseline_vbf_srsb (2024) with Uproot 5."""
import argparse
from pathlib import Path
import awkward as ak
import numpy as np
import uproot

TREE = "data_two_jet_m110To150_VBF"
JETS = [f"jet{i}_{v}" for i in (1, 2) for v in ("pt", "eta", "phi", "mass", "btagDeepFlavQG")]
THEORY = {"LHE_pdf_weights", "LHE_scale_weights", "PS_weights"}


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
    d["VBF"] = d["is_vbf_leading"].astype(bool)


def skim(args):
    if Path(args.input).resolve() == Path(args.output).resolve():
        raise ValueError("Choose a separate output")
    with uproot.open(args.input) as src:
        t = src["ntuple"]
        keys = set(t.keys())
        mc = "genWeight" in keys
        norm = 1.
        if mc:
            if args.xs_pb is None:
                raise ValueError("MC requires --xs-pb (including branching fraction)")
            sw = args.sumw
            if sw is None:
                sw = src["conditions"]["genEventSumw"].array(library="np").sum()
            if not np.isfinite(sw) or not sw:
                raise ValueError("Invalid sum of generator weights")
            norm = args.xs_pb * args.lumi_pb / float(sw)
        elif args.xs_pb is not None or args.dy_filter:
            raise ValueError("Expected MC but genWeight missing")
        shifts = sorted(k[len("is_vbf_leading"):] for k in keys if k.startswith("is_vbf_leading__"))
        if mc and not shifts:
            raise ValueError("Missing shifted VBF flags, check baseline input")
        vary = JETS + ["njets", "is_vbf_leading", "w_perjet"]
        cols = {k for k in keys if "__" not in k and t[k].typename in
                ("float", "double", "bool", "int", "unsigned int", "long", "unsigned long",
                 "int64_t", "uint64_t", "uint32_t", "int32_t", "uint8_t", "int8_t", "uint16_t", "int16_t")}
        cols -= {"qcd_unc_up", "qcd_unc_down"}
        cols -= {"n"+k for k in THEORY}
        cols.update(k+s for s in shifts for k in vary)
        if mc:
            cols.update(THEORY)
            cols.update(k for k in keys if "__MuonEff" in k)
        print("MC", mc, "normalization", norm, "jet shifts", len(shifts))
        with uproot.recreate(args.output) as out:
            for start in range(0, max(1, t.num_entries), args.chunksize):
                a = t.arrays(sorted(cols), entry_start=start, entry_stop=start+args.chunksize,
                             library="ak", how=dict)
                raw = {k: ak.to_numpy(v) for k,v in a.items() if k not in THEORY}
                mass = raw["dimuon_fsr_kit_bsc_mass"]
                base = (raw["trg_single_mu24"] == 1) & (mass >= 110) & (mass <= 150)
                if args.dy_filter:
                    base &= raw["genvbffilter_flag"] == int(args.dy_filter == "pass")
                for suffix in [""] + shifts:
                    mask = base & (raw["is_vbf_leading"+suffix] == 1)
                    d = {k:v[mask] for k,v in raw.items() if "__" not in k}
                    if suffix:
                        for k in vary:
                            d[k] = raw[k+suffix][mask]
                        for k in list(d):
                            if k.startswith(("nbjets_", "vbf_leading_index", "n_jets_matched")) or k.endswith(("_rawpT","_rawMass","_puIdDisc")) and k.startswith("jet"):
                                del d[k]
                    decorate(d)
                    w = np.full(mask.sum(), norm)
                    d["weight"] = w.copy()
                    d["year"] = np.full(len(w), 2024, np.int32)
                    d["isMC"] = np.full(len(w), int(mc), np.int32)
                    if mc:
                        for k in ("genWeight","puweight","IsoMu24_event_sf_approx",
                                  "id_wgt_mu_1","id_wgt_mu_2","iso_wgt_mu_1","iso_wgt_mu_2"):
                            w *= d[k]
                        if not suffix:
                            for k in THEORY:
                                d[k] = ak.to_packed(a[k][mask])
                            for direction in ("up","down"):
                                for typ in ("id","iso"):
                                    r = np.ones(len(w))
                                    for i in (1,2):
                                        k = f"{typ}_wgt_mu_{i}"
                                        r *= raw[k+"__MuonEff"+direction][mask] / d[k]
                                    d[typ+"_MuonEff"+direction] = r
                    d["eventWeight"] = w
                    name = TREE+suffix
                    if start == 0:
                        out.mktree(name, {k: v.type.content if isinstance(v, ak.Array) else v.dtype
                                          for k,v in d.items()})
                    if len(w):
                        for key in THEORY.intersection(d):
                            d["n"+key] = ak.to_numpy(ak.num(d[key])).astype(np.int32)
                        out[name].extend(d)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("-i","--input", required=True)
    p.add_argument("-o","--output", required=True)
    p.add_argument("-y","--year", choices=["2024"], default="2024")
    p.add_argument("--xs-pb", type=float)
    p.add_argument("--lumi-pb", type=float, default=109820.)
    p.add_argument("--sumw", type=float)
    p.add_argument("--chunksize", type=int, default=30000)
    p.add_argument("--dy-filter", choices=["pass","fail"])
    skim(p.parse_args())
