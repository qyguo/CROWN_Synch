"""Final skim step. Combine all files of ONE process, region and era before fitting."""
import argparse
import numpy as np
import uproot
import awkward as ak
from skim_vbf import TREE


def templates(hist, edges, method):
    # Rows: nominal, PDF central, 100 eigenvectors (or replicas).
    h, c = hist[:2]
    if not np.isfinite(hist).all() or np.any(h <= 0) or np.any(c <= 0):
        raise ValueError("Nonpositive nominal/central or invalid values. Rebin first.")
    x = (edges[1:] + edges[:-1])/2
    r = hist[2:102] / c - 1
    if method == "hessian":
        sigma = np.linalg.norm(r, axis=0)
    elif method == "replicas":
        sigma = r.std(axis=0, ddof=1)
    elif method == "envelope":
        sigma = None
    else:
        raise ValueError(method)
    # Fit upper and lower relative departures from unity with equal bin weights.
    y = np.stack([r.max(0), r.min(0)] if sigma is None else [sigma, -sigma])
    def fit(power):
        design = np.column_stack([np.ones_like(x), x**power])
        pars, _, rank, _ = np.linalg.lstsq(design, y.T, rcond=None)
        if rank != 2:
            raise ValueError("Need distinct bin centers for both fits")
        return np.sqrt(np.mean(pars**2, axis=1))
    b1, m = fit(1)
    b2, a = fit(2)
    b = np.hypot(b1, b2)/np.sqrt(2)
    out = {"": h}
    for i, delta in enumerate((b, m*x, a*x*x)):
        for direction, sign in (("Up", 1), ("Down", -1)):
            v = h*(1+sign*delta)
            if not np.isfinite(v).all() or np.any(v <= 0):
                raise ValueError("Invalid PDFX template. Inspect bins and fits.")
            if i:
                v *= h.sum()/v.sum()
            out[f"{i}{direction}"] = v
    return out, (b, m, a)


def six(w):
    if w.shape[-1] == 9 and np.all(w[..., 4] != 0):
        return w[..., [0, 1, 3, 5, 7, 8]] / w[..., 4:5]
    if w.shape[-1] == 8:
        return w[..., [0, 1, 3, 4, 6, 7]]
    raise ValueError("Expected standard 8/9 scale grid with nonzero central")


def inclusive(files, scale):
    # Runs sums are ratios to each run's signed genEventSumw.
    total = np.zeros(110)
    if not files or len(set(files)) != len(files):
        raise ValueError("Provide each original signal NanoAOD file once via --nano")
    for path in files:
        with uproot.open(path) as f:
            t = f["Runs"]
            for row in t.arrays(["genEventSumw","LHEPdfSumw"] +
                                (["LHEScaleSumw"] if scale else [])):
                pdf = np.asarray(row.LHEPdfSumw)
                if pdf.shape != (103,) or not row.genEventSumw:
                    raise ValueError("Missing inclusive PDF sums or zero run sum")
                v = np.ones(6)
                if scale:
                    grid = np.asarray(row.LHEScaleSumw)
                    if len(grid)==9 and not np.isclose(grid[4],1.,atol=1e-4):
                        raise ValueError("Non-unit central scale requires explicit inclusive ratios")
                    v = six(grid)
                total += float(row.genEventSumw)*np.r_[1.,pdf,v]
    if not np.isfinite(total).all() or np.any(total==0):
        raise ValueError("Invalid inclusive sums")
    return total[0]/total[:, None]


def theory(hist, edges, args):
    proc = args.process
    do_scale = args.mode not in ("ggH","VBF")
    if args.mode != "background":
        hist = hist * inclusive(args.nano, do_scale)
    elif args.nano:
        raise ValueError("Background uses full rate and shape, omit --nano")
    result, coeff = templates(hist, edges, args.method)
    print("b, m, a =", coeff)
    out = {proc+("_PDF"+proc+k if k else ""): v for k,v in result.items()}
    h = hist[0]
    # Signed response, alpha_s=0.116/0.120 interpolated to +/- delta.
    delta = (hist[103]-hist[102]) * (args.alpha_step/0.004) * h/hist[1]
    out[proc+"_alphaSUp"] = h+delta
    out[proc+"_alphaSDown"] = h-delta
    if do_scale:
        grid = hist[104:]
        out[proc+"_QCDscale_"+proc+"Up"] = np.maximum(h,grid.max(0))
        out[proc+"_QCDscale_"+proc+"Down"] = np.minimum(h,grid.min(0))
    for name,v in out.items():
        if not np.isfinite(v).all() or np.any(v<=0):
            raise ValueError(f"Check weights or rebin {name}")
    return out


def run(args):
    edges = np.array(args.edges)
    if len(edges)<3 or not np.isfinite(edges).all() or not np.all(np.diff(edges)>0):
        raise ValueError("Provide increasing DNN edges for at least two bins")
    hist = np.zeros((110, len(edges)-1))
    do_scale = args.mode not in ("ggH","VBF")
    if len(set(args.factor)) != len(args.factor) or {"w_DY","w_wjets"} <= set(args.factor):
        raise ValueError("Conflicting or duplicate factors")
    ids = ["run","lumi","event"]
    for skim, scores in args.pair:
        with uproot.open(skim) as f, uproot.open(scores) as g:
            t, u = f[TREE], g[TREE]
            if t.num_entries != u.num_entries:
                raise ValueError("Different entry counts")
            for start in range(0, t.num_entries, 30000):
                kw = dict(entry_start=start, entry_stop=start+30000, library="ak")
                d = t.arrays(ids+["eventWeight","diMufsr_kit_BSC_mass","LHE_pdf_weights"]+args.factor+(["LHE_scale_weights"] if do_scale else []), **kw)
                s = u.arrays(ids+[args.score], **kw)
                if any(not ak.all(d[k]==s[k]) for k in ids):
                    raise ValueError("Score order differs from skim, align events before use")
                mass = d["diMufsr_kit_BSC_mass"]
                sr = (mass >= 115) & (mass < 135)
                mask = sr if args.region=="SR" else ~sr
                x = np.asarray(s[args.score][mask])
                if not np.isfinite(x).all() or np.any((x<edges[0])|(x>edges[-1])):
                    raise ValueError("Invalid or out-of-range DNN scores")
                if not len(x):
                    continue
                w = np.array(d["eventWeight"][mask], dtype=float)
                for key in args.factor:
                    w *= np.asarray(d[key][mask])
                pdf = ak.to_numpy(d["LHE_pdf_weights"][mask])
                if pdf.shape != (len(x),103):
                    raise ValueError("Expected central, 100 members and two alpha_s entries")
                idx = np.minimum(np.searchsorted(edges,x,side="right")-1,len(edges)-2)
                hist[0] += np.bincount(idx,w,minlength=len(edges)-1)
                if do_scale:
                    grid = six(ak.to_numpy(d["LHE_scale_weights"][mask]))
                    for k in range(6):
                        hist[104+k] += np.bincount(idx,w*grid[:,k],minlength=len(edges)-1)
                for k in range(103):
                    hist[k+1] += np.bincount(idx,w*pdf[:,k],minlength=len(edges)-1)
    result = theory(hist, edges, args)
    with uproot.create(args.output) as out:
        for name, values in result.items():
            out[name] = values, edges


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--pair", nargs=2, action="append", required=True, metavar=("SKIM","SCORED"))
    p.add_argument("--mode", required=True, choices=["background","ggH","VBF","VH","ttH"])
    p.add_argument("--nano", nargs="+", help="All original unselected NanoAOD files of this signal sample")
    p.add_argument("--alpha-step", type=float, choices=[0.0015,0.002], default=0.0015)
    p.add_argument("--process", required=True)
    p.add_argument("--region", choices=["SR","SB"], required=True)
    p.add_argument("--score", choices=["dnn_score","dnn_t"], required=True)
    p.add_argument("--factor", action="append", default=[], choices=["w_perjet","w_DY","w_wjets"])
    p.add_argument("--edges", nargs="+", type=float, required=True)
    p.add_argument("--method", choices=["hessian","replicas","envelope"], required=True)
    p.add_argument("-o","--output", required=True)
    run(p.parse_args(argv))


if __name__ == "__main__":
    main()
