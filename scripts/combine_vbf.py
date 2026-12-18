"""Build Combine DNN templates from apply_dnn_vbf.py output, one era at a time."""
# python3 scripts/combine_vbf.py     -i /eos/home-d/dongl/share/qguo/vbfhmm/2024_v1/skimmed_ntuples/SRSB_all/simpleDNN_DA_1215_2024/     -o shapes_2024_VetoJets     -y 2024     --score dnn_t     --region all     --config scripts/combine_vbf_2024.json     --jet-weights
import argparse
import json
from pathlib import Path
import awkward as ak
import numpy as np
import uproot
from uproot.writing.identify import to_TH1x, to_TAxis
import pdf_modes
from pdfx import templates, six
from skim_vbf import TREE

#EDGES = [0, .29, .36, .42, .47, .53, .59, .63, .67, .71, .75, .79, .83, .9, 1.]
EDGES = [0.0, 0.395, 0.51, 0.595, 0.656, 0.716, 0.767, 0.8, 0.834, 0.867, 0.899, 0.934, 0.968, 0.984, 1.0,]
MATCH = "n_jets_matched_genjet"
FINE = "HTXS_stage1_2_fine_cat_pTjet30GeV"
CAT = "HTXS_stage1_2_cat_pTjet30GeV"
DY = ["DY_105To160_Inc_failvbffilter", "DY_105To160_Fil-VBF_passvbffilter"]
FILES = dict(data_obs=["data"], qqH_hmm=["VBFHToMuMu_M125_HTXS"], ggH_hmm=["GluGluHToMuMu_M125_HTXS"],
             vh_hmm=["VHToMuMu_M125"], tth_hmm=["TTHto2Mu_M-125"], rare_hmm=["rareHToMuMu_M125"],
             DYJ01=DY, DYJ2=DY, EWKZ=["EWK_LLJJ_M105To160"],
             Top=["ST_tW_antitop", "ST_tW_top", "TTTo2L2Nu"],
             VV="ZZTo2L2Q ZZTo2L2Nu ZZTo4L WZTo3LNu WZTo2L2Q WWTo2L2Nu".split())
ALT = {"qqH_hmm": ("VBFPS", "VBFHto2Mu_M-125_herwig"),
       "EWKZ": ("EWKPS", "EWK_LLJJ_M105To160_M2J120_madgraph")}
RATIOS = {"id_MuonEff": ["id_MuonEffup", "id_MuonEffdown"],
          "iso_MuonEff": ["iso_MuonEffup", "iso_MuonEffdown"],
          "pileup": ["pu_ratio_up", "pu_ratio_down"],
          "alphaS": ["alphaS_up", "alphaS_down"]}


GG_FIELDS = ("HTXS_njets30", "HTXS_Higgs_pt", "HTXS_stage_1_pTjet30")


def ggh_deltas(a):
    """Signed qcd_ggF_uncert_2017 responses from CROWN, original Stage 1."""
    n, pt, cat = (ak.to_numpy(a[k]).astype(float) for k in GG_FIELDS)
    if not (np.isin(cat, np.arange(100,112)).all() and np.isfinite(pt).all()
            and (pt >= 0).all() and (n >= 0).all()):
        raise ValueError("Invalid ggH Stage 1 inputs")
    topo = np.isin(cat, [101,102])
    j = np.minimum(n,2).astype(int)
    norm = np.where(topo, 0., (48.52/47.4)/np.array([30.117,12.928,5.475-.630])[j])
    return {
        "Mu": norm*np.array([1.12,.66,.42])[j],
        "Res": norm*np.array([.03,.57,.42])[j],
        "Mig01": norm*np.array([-1.22,1.,.21])[j],
        "Mig12": norm*np.array([0.,-.86,.86])[j],
        "VBF2j": .20*topo,
        "VBF3j": np.select([cat==101,cat==102],[-.320,.235],default=0.),
        "PT60": np.select([n==1,n>=2],[np.interp(pt,[20,100],[-.1,.1]),
                                        np.interp(pt,[0,180],[-.1,.1])],default=0.),
        "PT120": np.where(n==0,0.,np.interp(pt,[90,160],[-.016,.14])),
        "qmtop": np.interp(pt,[160,500],[0.,.37]),
    }


def th1(name, edges, value, var):
    x = (edges[:-1]+edges[1:])/2
    axis = to_TAxis("xaxis", "", len(x), edges[0], edges[-1], edges)
    entries = value.sum()**2/var.sum() if var.sum() else 0.
    return to_TH1x(name, name, np.pad(value, 1), entries, value.sum(), var.sum(),
                   value@x, value@(x*x), np.pad(var, 1), axis)


def read(path, proc, args, edges, alt=False):
    data = proc == "data_obs"
    dy = proc in ("DYJ01", "DYJ2")
    mass = args.mass
    hist = {r: {} for r in args.regions}
    missing = set()
    sums = None
    if not alt and not data and path.name in args.sums:
        sums = json.loads(Path(args.sums[path.name]).read_text())
        if not sums["genEventSumw"]:
            raise ValueError(f"{path}: invalid inclusive generator sum")
    with uproot.open(path) as f:
        trees = [TREE]
        if not (alt or data or args.no_shifts or (dy and args.no_dy_shifts)):
            shifts = sorted(k for k in f.keys(cycle=False) if k.startswith(TREE+"__"))
            if not shifts:
                raise ValueError(f"{path}: no shifted trees. Use --no-shifts for nominal inputs")
            trees += shifts
        for tree in trees:
            t = f[tree]
            tag = tree[len(TREE)+2:]
            theory = not (tag or data or alt)
            fields = {mass, args.score}
            if dy:
                fields.add(MATCH)
            if not data:
                fields.add("eventWeight")
                if args.jet_weights:
                    fields.add("w_perjet")
                    if dy:
                        fields.add("w_DY")
            if fields - set(t.keys()):
                raise KeyError(f"{path} {tree}: missing {fields-set(t.keys())}. "
                               "For shifted DY rerun skim and DNN or use --no-shifts.")
            if theory:
                optional = {"LHE_pdf_weights","PS_weights","LHE_scale_weights","has_PS","has_alphaS"}
                optional.update(k for pair in args.ratios.values() for k in pair)
                fields |= optional.intersection(t.keys())
                if proc in ("ggH_hmm","qqH_hmm") and CAT in t:
                    fields.add(CAT)
                if proc == "ggH_hmm" and args.ggh_thu:
                    fields.update(GG_FIELDS)
                if proc == "qqH_hmm" and args.vbf_thu:
                    if FINE not in t:
                        raise KeyError(f"{path}: VBF THU requires {FINE}")
                    fields.add(FINE)
                if proc in args.stxs:
                    fields.add(CAT)
            for start in range(0, max(1, t.num_entries), 50000):
                a = t.arrays(sorted(fields), entry_start=start, entry_stop=start+50000,
                             library="ak", how=dict)
                m, x = (ak.to_numpy(a[k]) for k in (mass, args.score))
                if not np.isfinite(m).all() or not np.all((x >= edges[0]) & (x <= edges[-1])):
                    raise ValueError(f"{path} {tree}: invalid mass or DNN score outside bins")
                keep = (m >= 110) & (m <= 150)
                if dy:
                    n = ak.to_numpy(a[MATCH])
                    if not np.all(n >= 0):
                        raise ValueError(f"{path}: invalid DY gen match label")
                    keep &= (n <= 1) if proc == "DYJ01" else (n >= 2)
                w = np.ones(len(m))
                if not data:
                    w *= ak.to_numpy(a["eventWeight"])
                    if args.jet_weights:
                        w *= ak.to_numpy(a["w_perjet"])
                        if dy:
                            w *= ak.to_numpy(a["w_DY"])
                if not np.isfinite(w).all():
                    raise ValueError(f"{path}: invalid nominal weight")
                bins = np.minimum(np.searchsorted(edges, x, side="right")-1, len(edges)-2)
                sr = (m >= 115) & (m <= 135)
                masks = {r: keep & (sr if r == "SR" else ~sr) for r in hist}

                def fill(key, ratio=1.):
                    v = w*ratio
                    if not np.isfinite(v).all():
                        raise ValueError(f"{path}: invalid {key}")
                    for r, mask in masks.items():
                        h = hist[r].setdefault(key, np.zeros((2, len(edges)-1)))
                        for i in (0, 1):
                            h[i] += np.bincount(bins[mask], weights=v[mask]**(i+1),
                                                minlength=len(edges)-1)

                fill(tag)
                if not theory or not len(w):
                    continue
                if CAT in a:
                    categories = ak.to_numpy(a[CAT])
                    for code in np.unique(categories):
                        fill(f"@HTXS_{int(code)}", categories == code)
                for name, pair in args.ratios.items():
                    if not all(k in a for k in pair) or (name == "alphaS" and
                            "has_alphaS" in a and not ak.all(a["has_alphaS"] == 1)):
                        missing.add(name)
                        continue
                    vals = [ak.to_numpy(a[k]) for k in pair]
                    if not np.isfinite(vals).all():
                        missing.add(name)
                        continue
                    for direction, v in zip(("Up","Down"), vals):
                        fill(name+direction, v)
                for name, branch, sizes in (("PS","PS_weights",(4,)),
                                            ("pdf","LHE_pdf_weights",(101,103)),
                                            ("scale","LHE_scale_weights",(8,9))):
                    if branch not in a or (name == "PS" and "has_PS" in a and
                                           not ak.all(a["has_PS"] == 1)):
                        missing.add(name)
                        continue
                    sizes_found = np.unique(ak.to_numpy(ak.num(a[branch])))
                    if len(sizes_found) != 1 or sizes_found[0] not in sizes:
                        missing.add(name)
                        continue
                    v = ak.to_numpy(a[branch]).astype(float)
                    if name == "PS":
                        for i, key in enumerate(("ISRUp","FSRUp","ISRDown","FSRDown")):
                            fill(key, v[:, i])
                    elif name == "scale":
                        grid = six(v)
                        if sums:
                            grid /= six(np.asarray(sums["LHEScaleSumw"])/sums["genEventSumw"])
                        for i, ratio in enumerate(grid.T):
                            fill("@scale"+str(i), ratio)
                            if CAT in a:
                                for code in np.unique(categories):
                                    fill(f"@HTXS_{int(code)}_scale{i}", ratio*(categories == code))
                    else:
                        if np.any(v[:,0] == 0):
                            raise ValueError(f"{path}: zero PDF central")
                        if sums:
                            total = np.asarray(sums["LHEPdfSumw"])
                            if total.shape != (v.shape[1],) or np.any(total == 0):
                                raise ValueError(f"{path}: inconsistent inclusive PDF sums")
                            v *= sums["genEventSumw"]/total
                            if v.shape[1] == 103:
                                delta = .375*(v[:,102]-v[:,101])/v[:,0]
                                fill("alphaSAcceptanceUp", 1+delta)
                                fill("alphaSAcceptanceDown", 1-delta)
                        for i, ratio in enumerate((v[:,1:101]/v[:,:1]).T):
                            fill("@pdf"+str(i), ratio)
                if proc == "ggH_hmm" and args.ggh_thu:
                    for name,delta in ggh_deltas(a).items():
                        fill("THU_ggH_"+name+"Up", 1+delta)
                        fill("THU_ggH_"+name+"Down", 1-delta)
                if FINE in a:
                    fine = ak.to_numpy(a[FINE])
                    if not np.isin(fine, np.arange(200,225)).all():
                        raise ValueError(f"{path}: unexpected VBF fine bins {np.unique(fine)}")
                    for name, table in args.vbf_thu.items():
                        up, down = table[fine.astype(int)-200].T
                        fill(name+"Up", up)
                        fill(name+"Down", down)
                for name, table in args.stxs.get(proc, {}).items():
                    cats = ak.to_numpy(a[CAT])
                    ratios = np.empty((2,len(w)))
                    for c in np.unique(cats):
                        ratios[:,cats == c] = np.asarray(table[str(int(c))]).reshape(2,1)
                    fill(name+"Up", ratios[0])
                    fill(name+"Down", ratios[1])
    return hist, missing


def build(parts, alt, proc, region, args, edges, notes):
    items = [h[region] for h, _ in parts]
    missing = set().union(*(bad for _,bad in parts))
    shifts = [{k for k in d if k.lower().startswith(("jes","jer"))} for d in items]
    if any(s != shifts[0] for s in shifts):
        raise ValueError(f"{proc}: JES/JER trees differ between input files")
    common = set.intersection(*(set(d) for d in items))
    partial = set.union(*(set(d) for d in items))-common
    for name in missing:
        prefixes = {"PS": ("ISR","FSR"), "pdf": ("@pdf",), "scale": ("@scale",)}
        common = {k for k in common if not k.startswith(prefixes.get(name,(name,)))}
    if missing:
        notes.append(f"{proc} missing or invalid in at least one input: {sorted(missing)}")
    if partial:
        notes.append(f"{proc} omitted incomplete templates: {sorted({k for k in partial if not k.startswith('@')})}")
    h = {k: sum(d[k] for d in items) for k in common}
    out = {k:v for k,v in h.items() if not k.startswith("@")}
    nom, var = h[""]
    if proc in ("ggH_hmm", "qqH_hmm"):
        basis = {}
        for d in items:
            for k,v in d.items():
                if k.startswith("@HTXS_"):
                    basis[k[1:]] = basis.get(k[1:],0)+v
        if basis:
            def projection(suffix):
                return sum(v for k,v in basis.items() if k.partition("_scale")[2] == suffix)
            np.testing.assert_allclose(projection(""), h[""], atol=1.e-8)
            if "@scale0" in h:
                for i in range(6):
                    np.testing.assert_allclose(projection(str(i)), h["@scale"+str(i)], atol=1.e-8)
            else:
                basis = {k:v for k,v in basis.items() if "_scale" not in k}
            if args.htxs_diagnostics:
                out.update(basis)
        else:
            notes.append(f"{proc} no HTXS categories")
        if not args.stxs.get(proc) and not (proc=="qqH_hmm" and args.vbf_thu) and not (proc=="ggH_hmm" and args.ggh_thu):
            notes.append(f"{proc} no calibrated STXS nuisances supplied, using MC theory only")

    def derived(key, v):
        if key in out:
            raise ValueError(f"Duplicate {key}")
        out[key] = np.stack((v, var*np.divide(v,nom,out=np.ones_like(v),where=nom!=0)**2))

    if "@scale0" in h:
        grid = np.array([h["@scale"+str(i)] for i in range(6)])
        for label, up, down in (("LHERen",4,1),("LHEFac",3,2)):
            out[label+proc+"Up"], out[label+proc+"Down"] = grid[up], grid[down]
        for direction, op in (("Up",np.max),("Down",np.min)):
            derived("QCDscale_"+proc+direction, op(np.vstack((nom,grid[:,0])),axis=0))
    if "@pdf0" in h:
        members = np.array([h["@pdf"+str(i)][0] for i in range(100)])
        derived("pdf_envelope_"+proc+"Up",np.maximum(nom,members.max(0)))
        derived("pdf_envelope_"+proc+"Down",np.minimum(nom,members.min(0)))
        for method in args.methods:
            delta = (np.linalg.norm(members-nom,axis=0) if method=="hessian"
                     else members.std(axis=0,ddof=1))
            for sign, direction in ((1,"Up"),(-1,"Down")):
                derived(f"pdf_{method}_{proc}{direction}", nom+sign*delta)
            if args.pdf_mode in ("A","B"):
                continue
            try:
                fitted, _ = templates(np.vstack((nom,nom,members)), edges, method)
            except ValueError as exc:
                notes.append(f"{proc} PDFX {method} unavailable: {exc}")
            else:
                for k,v in fitted.items():
                    if k:
                        derived(f"PDF{proc}_{method}{k}",v)
    if alt:
        label, alternate = alt
        raw = alternate[region][""]
        if min(raw[0].sum(),nom.sum()) <= 0:
            raise ValueError(f"{proc} {region}: nonpositive shower yield")
        # Keep the alternative sample's rate and shape.
        down = 2*nom-raw[0]
        if np.any(down < 0):
            notes.append(f"{proc} {label} clipped {sum(down<0)} reflected bins")
        out[label+"Up"] = raw
        derived(label+"Down", np.maximum(down,0))
    for key, pair in out.items():
        if key and not key.startswith("HTXS_"):
            other = key[:-2]+"Down" if key.endswith("Up") else key[:-4]+"Up"
            if other not in out or not key.endswith(("Up","Down")):
                raise ValueError(f"{proc}: unpaired systematic {key}")
        if np.any(pair[0]<0):
            notes.append(f"{proc}_{key} negative bins, rebin before Combine")
        if not np.isfinite(pair).all():
            raise ValueError(f"{proc}_{key}: nonfinite bins")
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("-i","--input-dir",type=Path,required=True)
    p.add_argument("-o","--output-dir",type=Path,required=True)
    p.add_argument("-y","--year",required=True)
    p.add_argument("--score",default="dnn_t")
    p.add_argument("--mass",default="diMufsr_kit_BSC_mass")
    p.add_argument("--region",choices=["SR","SB","all"],default="all")
    p.add_argument("--no-dy-shifts", action="store_true", help="Omit DY JES/JER only for legacy skims")
    p.add_argument("--htxs-diagnostics", action="store_true", help="Include raw HTXS category projections")
    p.add_argument("--no-shifts",action="store_true")
    p.add_argument("--jet-weights",action="store_true")
    p.add_argument("--config",type=Path)
    p.add_argument("--pdf",choices=["both","hessian","replicas"],default="both")
    p.add_argument("--pdf-mode",choices=["old","A","B","all"],default="old")
    p.add_argument("--pca-components",type=int,help="Optional cap. Default keeps full numerical rank.")
    args = p.parse_args()
    if args.pdf_mode!="old" and (args.pdf=="replicas" or args.region!="all"):
        p.error("A/B use Hessian members and require both SR and SB")
    if args.pca_components is not None and (args.pca_components<1 or args.pdf_mode not in ("B","all")):
        p.error("A positive PCA cap requires B or all")
    diagnostics = {}
    cfg = json.loads(args.config.read_text()) if args.config else {}
    unknown = set(cfg)-{"ggh_thu","vbf_thu","files","alternatives","sums","stxs","ratios","edges"}
    if unknown:
        raise ValueError(f"Unknown config keys: {unknown}")
    args.methods = ["hessian","replicas"] if args.pdf=="both" else [args.pdf]
    args.regions = ["SR","SB"] if args.region=="all" else [args.region]
    args.sums = cfg.get("sums",{})
    args.stxs = cfg.get("stxs",{})
    args.ggh_thu = cfg.get("ggh_thu",False)
    args.vbf_thu = {}
    if cfg.get("vbf_thu", False):
        # Bertella & Haddad, DOI 10.5281/zenodo.4354861. Signed MIXED weights.
        payload = json.loads(Path(__file__).with_name("vbf_thu_2020.json").read_text())
        if set(payload).intersection(args.stxs.get("qqH_hmm",{})):
            raise ValueError("Duplicate VBF THU source")
        args.vbf_thu = {name:np.array([t[str(c)] for c in range(200,225)])
                        for name,t in payload.items()}
        print("[VBF THU] 2020 reference weights, fine categories 200-224")
    if args.no_dy_shifts:
        print("[warning] DY JES/JER templates disabled")
    if args.year != "2024" and any("Summer24" in x for x in args.sums.values()):
        raise ValueError("Do not apply Summer24 sums to another year")
    args.ratios = {**RATIOS, **cfg.get("ratios",{})}
    edges = np.asarray(cfg.get("edges",EDGES),dtype=float)
    if not np.all(np.diff(edges)>0):
        raise ValueError("Invalid DNN edges")
    files = cfg.get("files",FILES)
    for name, pair in args.ratios.items():
        if not isinstance(pair,list) or len(pair)!=2:
            raise ValueError(f"Expected two ratio branches for {name}")
    alternatives = {**ALT, **cfg.get("alternatives",{})}
    outputs = {r:{} for r in args.regions}
    notes = {r:[] for r in args.regions}

    def path(s):
        return args.input_dir / (s if s.endswith(".root") else s+".root")

    for proc, names in files.items():
        print("Processing",proc,names,flush=True)
        if not isinstance(names,list) or not names or len(set(names)) != len(names):
            raise ValueError(f"Invalid sample list for {proc}")
        if any(path(n).name in args.sums for n in names) and not all(
                path(n).name in args.sums for n in names):
            raise ValueError(f"Incomplete inclusive sums for {proc}")
        parts = [read(path(n),proc,args,edges) for n in names]
        extra = {}
        if args.pdf_mode!="old" and proc in pdf_modes.GROUPS:
            extra, diagnostics[proc] = pdf_modes.make(parts,proc,args,edges)
            print(proc, "PDF covariance relative error", {k:v["covariance_relative_error"] for k,v in diagnostics[proc].items()})
        alt = None
        if alternatives.get(proc):
            label, filename = alternatives[proc]
            if path(filename) in map(path,names):
                raise ValueError("Alternative is nominal")
            alt = label, read(path(filename),proc,args,edges,True)[0]
        for r in args.regions:
            out = build(parts,alt,proc,r,args,edges,notes[r])
            out.update(extra.get(r,{}))
            for k,v in out.items():
                name = proc+("_"+k if k else "")
                if name in outputs[r]:
                    raise ValueError(name)
                outputs[r][name] = v
    args.output_dir.mkdir(parents=True,exist_ok=True)
    for r, shapes in outputs.items():
        target = args.output_dir/f"vbf_ch3_vbfHmm_{args.score}_{r}_{args.year}_domain_withSyst_splitDY.root"
        if target.resolve().parent == args.input_dir.resolve():
            raise ValueError("Keep the shape output separate from DNN input")
        with uproot.recreate(target) as f:
            for name,(value,var) in sorted(shapes.items()):
                f[name] = th1(name, edges, value, var)
        report = dict(pdf_closure=diagnostics, notes=notes[r], settings={**vars(args),"vbf_thu":bool(args.vbf_thu)}, integrals={k:float(v[0].sum()) for k,v in shapes.items()})
        target.with_suffix(".json").write_text(json.dumps(report,indent=2,default=str))
        print(target,len(shapes),"shapes")
        for note in notes[r]:
            print("[warning]",note)


if __name__ == "__main__":
    main()
