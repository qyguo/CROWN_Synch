"""Audit DYJ2 before/after PDFX compression. Use original combine_vbf ROOT, not packed card."""
import argparse
from pathlib import Path
import numpy as np
import uproot
import awkward as ak
from combine_vbf import DY, MATCH, TREE
from pdfx import templates


def audit(path, folder, region, jet):
    with uproot.open(path) as f:
        h = f["DYJ2"]
        edges = h.axis().edges()
        y = h.values()
        if np.any(y<=0):
            raise ValueError("Nonpositive DYJ2 bin")
        neff = (y/h.errors())**2
        def values(tag):
            return f["DYJ2_"+tag].values()
        raw = values("pdf_hessian_DYJ2Up")/y-1
        shifts = np.array([[values(f"PDFDYJ2_hessian{i}{side}")/y-1
                            for i in range(3)] for side in ("Up","Down")])
    combined = np.linalg.norm(shifts,axis=1)
    print("bin edges       yield    Neff    Hess%   X0Up%   X1Up%   X2Up%   quadUp% quadDn%")
    for i in range(len(y)):
        print(f"{edges[i]:.3f}-{edges[i+1]:.3f} {y[i]:9.3f} {neff[i]:7.1f}",
              " ".join(f"{v*100:7.3f}" for v in [raw[i],*shifts[0,:,i],*combined[:,i]]))
    if not folder:
        return
    total = np.zeros((101,len(y)))
    for stem in DY:
        hist = np.zeros_like(total)
        flags = set()
        with uproot.open(folder/(stem+".root")) as f:
            t = f[TREE]
            fields = ["diMufsr_kit_BSC_mass","dnn_t",MATCH,"eventWeight","LHE_pdf_weights"]
            if jet:
                fields += ["w_perjet","w_DY"]
            if "genvbffilter_flag" in t:
                fields.append("genvbffilter_flag")
            for a in t.iterate(fields,step_size=30000,library="ak",how=dict):
                m = a[fields[0]]
                sr = (m>=115)&(m<=135)
                cut = (a[MATCH]>=2)&(m>=110)&(m<=150)&(sr if region=="SR" else ~sr)
                if "genvbffilter_flag" in a:
                    flags.update(np.unique(ak.to_numpy(a["genvbffilter_flag"][cut])).tolist())
                if not ak.any(cut):
                    continue
                w = ak.to_numpy(a["eventWeight"][cut]).astype(float)
                if jet:
                    for k in ("w_perjet","w_DY"):
                        w *= ak.to_numpy(a[k][cut])
                v = ak.to_numpy(a["LHE_pdf_weights"][cut,:101]).astype(float)
                if v.shape[1]!=101 or (v[:,0]==0).any() or not np.isfinite(v).all():
                    raise ValueError("Check PDF weights")
                x = ak.to_numpy(a["dnn_t"][cut])
                b = np.searchsorted(edges[1:-1],x,side="right")
                for i,r in enumerate((v/v[:,:1]).T):
                    hist[i] += np.bincount(b,weights=w*r,minlength=len(y))
        print(stem,"flags",flags,"yield",hist[0].sum())
        if flags and flags != {int("passvbffilter" in stem)}:
            raise ValueError("Wrong DY stitching")
        total += hist
    np.testing.assert_allclose(total[0],y,rtol=1e-5,atol=1e-7)
    diff = total[1:]-y
    np.testing.assert_allclose(np.linalg.norm(diff,axis=0)/y,raw,atol=1e-6)
    print("Selected Hessian rate %",100*np.linalg.norm(diff.sum(axis=1))/y.sum())
    print("Selected PDFX0 %",100*shifts[0,0,0])
    print("Largest member per bin",1+np.argmax(abs(diff),axis=0))
    response = (shifts[0]-shifts[1])/2
    print("Linear/quadratic cosine",np.dot(*response[1:])/np.prod(np.linalg.norm(response[1:],axis=1)))
    for trim in (0,1,2):
        n = len(y)-trim
        if n>=2:
            _,coeff = templates(np.vstack((y,total))[:,:n],edges[:n+1],"hessian")
            print("Fit excluding last",trim,"bins, b m a (%)",np.array(coeff)*100)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    p.add_argument("--dnn-dir",type=Path)
    p.add_argument("--region",choices=["SR","SB"],default="SR")
    p.add_argument("--jet-weights",action="store_true")
    args=p.parse_args()
    audit(args.root,args.dnn_dir,args.region,args.jet_weights)
