"""Hessian alternatives. Rows of D are signed member yield changes."""
import numpy as np

GROUPS = {"qqH_hmm":"vbfHmm","ggH_hmm":"ggH","DYJ2":"DY","EWKZ":"EWKZ"}


def polynomial(y, variance, d, x):
    if np.any(y <= 0) or np.any(variance <= 0) or len(y)<3:
        raise ValueError("Method A needs at least three positive bins and nonzero sumw2. Rebin first.")
    rate = d.sum(axis=1)/y.sum()
    # First-order rate removal. Center shapes by nominal yield, then
    # orthogonalize in the inverse MC variance metric on absolute yields.
    residual = d - rate[:, None]*y
    modes = [y*np.linalg.norm(rate)]
    basis = []
    for power in (1,2):
        b = y*(x**power - np.average(x**power, weights=y))
        for old in basis:
            b -= old*np.sum(old*b/variance)
        b /= np.sqrt(np.sum(b*b/variance))
        basis.append(b)
        modes.append(b*np.linalg.norm(residual@(b/variance)))
    return np.array(modes)


def make(parts, proc, args, edges):
    blocks = []
    for r in args.regions:
        items = [h[r] for h,_ in parts]
        if any("pdf" in bad for _,bad in parts) or any("@pdf0" not in h for h in items):
            raise ValueError(f"{proc} {r}: missing Hessian members")
        y, var = sum(h[""] for h in items)
        d = np.array([sum(h[f"@pdf{i}"][0] for h in items)-y for i in range(100)])
        blocks.append((y,var,d))
    D = np.hstack([b[2] for b in blocks])
    modes = {}
    if args.pdf_mode in ("A","all"):
        x = (edges[:-1]+edges[1:])/2
        modes["A"] = np.hstack([polynomial(*b,x) for b in blocks])
    if args.pdf_mode in ("B","all"):
        _, s, vt = np.linalg.svd(D,full_matrices=False)
        rank = max(1,int(np.count_nonzero(s>s[0]*max(D.shape)*np.finfo(float).eps)))
        n = min(rank,args.pca_components or rank)
        m = s[:n,None]*vt[:n]
        m *= np.where(m[np.arange(n),np.abs(m).argmax(axis=1)]<0,-1,1)[:,None]
        modes["B"] = m
    output = {r:{} for r in args.regions}
    report = {}
    cov = D.T@D
    for mode,m in modes.items():
        model = m.T@m
        report[mode] = dict(count=len(m),covariance_relative_error=float(
            np.linalg.norm(model-cov)/max(np.linalg.norm(cov),1e-30)))
        for r,(y,var,d),M in zip(args.regions,blocks,np.hsplit(m,len(blocks))):
            report[mode][r] = dict(raw_bin_sigma=np.linalg.norm(d,axis=0).tolist(),
                model_bin_sigma=np.linalg.norm(M,axis=0).tolist(),
                raw_rate_sigma=float(np.linalg.norm(d.sum(axis=1))),
                model_rate_sigma=float(np.linalg.norm(M.sum(axis=1))))
            for i,v in enumerate(M):
                for side,sign in (("Up",1),("Down",-1)):
                    val = y+sign*v
                    if not np.isfinite(val).all():
                        raise ValueError(f"{proc} {r} invalid PDF mode {mode}")
                    key = f"PDF{mode}{i}{GROUPS[proc]}{side}"
                    output[r][key] = np.stack((val,var*np.divide(val,y,out=np.ones_like(y),where=y!=0)**2))
    return output,report
