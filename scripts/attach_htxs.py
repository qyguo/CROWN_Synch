"""Create a nominal skim-aligned HTXS friend for ONE production sample."""
import argparse
import numpy as np
import uproot
from skim_vbf import TREE

CAT = "HTXS_stage1_2_cat_pTjet30GeV"
FIELDS = [CAT, "HTXS_stage1_2_fine_cat_pTjet30GeV", "HTXS_njets30",
          "HTXS_Higgs_pt", "HTXS_Higgs_y", "HTXS_Mjj", "HTXS_ptHjj",
          "HTXS_stage_0", "HTXS_stage_1_pTjet30"]
IDS = ["run","lumi","event"]


def keys(a, lumi):
    return list(zip(a["run"].tolist(), a[lumi].tolist(), a["event"].tolist()))


def attach(skim, files, output, mode):
    with uproot.open(skim) as f:
        ids = f[TREE].arrays(IDS, library="np", how=dict)
    wanted = keys(ids, "lumi")
    index = {k:i for i,k in enumerate(wanted)}
    if len(index) != len(wanted) or not wanted:
        raise ValueError("Empty or duplicate skim IDs. Use one source file at a time.")
    seen = np.zeros(len(index), dtype=bool)
    out = dict(ids)
    for path in files:
        with uproot.open(path) as f:
            for a in f["Events"].iterate(["run","luminosityBlock","event"]+FIELDS,
                                         library="np", how=dict, step_size=100000):
                for name in FIELDS:
                    if name not in out:
                        out[name] = np.empty(len(index), dtype=a[name].dtype)
                for j,k in enumerate(keys(a,"luminosityBlock")):
                    if k not in index:
                        continue
                    i = index[k]
                    if seen[i]:
                        raise ValueError(f"Duplicate NanoAOD ID {k}. Match within source files.")
                    seen[i] = True
                    for name in FIELDS:
                        out[name][i] = a[name][j]
    if not seen.all():
        raise ValueError(f"{(~seen).sum()} unmatched, first {wanted[np.flatnonzero(~seen)[0]]}")
    bins, counts = np.unique(out[CAT], return_counts=True)
    print("STXS 1.2 counts:", dict(zip(bins.tolist(),counts.tolist())))
    if np.any(bins//100 != {"ggH":1,"VBF":2}[mode]):
        raise ValueError("Unexpected Stage 1.2 category. Inspect original HTXS and sample.")
    with uproot.create(output) as f:
        f.mktree("htxs", {k:v.dtype for k,v in out.items()})
        f["htxs"].extend(out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--skim", required=True)
    parser.add_argument("--nano", nargs="+", required=True)
    parser.add_argument("--mode", choices=["VBF","ggH"], required=True)
    parser.add_argument("-o", required=True)
    args = parser.parse_args()
    attach(args.skim,args.nano,args.o,args.mode)


def dnn_templates(score, weight, category, edges, factors):
    """One process/region. factors[source][str(STXS ID)] = [Up, Down] multipliers.
    Use only with tables parameterized by this exact category definition.
    """
    score, weight, category = map(np.asarray, (score, weight, category))
    if not (score.shape == weight.shape == category.shape and score.ndim == 1):
        raise ValueError("Misaligned event arrays")
    if not np.isfinite(score).all() or not np.isfinite(weight).all() or np.any(
            (score < edges[0]) | (score > edges[-1])):
        raise ValueError("Check DNN range and event weights")
    bins, idx = np.unique(category, return_inverse=True)
    yields = np.histogram2d(idx.reshape(-1), score,
                            bins=[np.arange(len(bins)+1)-.5, edges], weights=weight)[0]
    result = {"nominal": yields.sum(axis=0)}
    for source, table in factors.items():
        mult = np.asarray([table[str(int(b))] for b in bins], dtype=float)
        if mult.shape != (len(bins),2) or not np.isfinite(mult).all() or (mult<0).any():
            raise ValueError(f"Invalid multipliers for {source}")
        result[source+"Up"], result[source+"Down"] = mult.T @ yields
    return result
