from tempfile import TemporaryDirectory
from types import SimpleNamespace
import numpy as np
import uproot
import awkward as ak
from pdfx import TREE, run, six


def test_pdfx():
    with TemporaryDirectory() as tmp:
        t = tmp+"/in.root"
        d = {k: np.arange(6) for k in ["run","lumi","event"]}
        p = np.ones((6,103))
        p[:,1] += np.arange(6)*0.01
        p[:,101] = .98
        p[:,102] = 1.02
        q = np.ones((6,9))
        q[:,0] = .9
        q[:,8] = 1.1
        q[:,2] = 9
        assert np.allclose(six(q), six(np.delete(q,4,axis=1)))
        d.update(dnn_score=np.arange(6)/6,eventWeight=np.ones(6),
                 diMufsr_kit_BSC_mass=np.ones(6)*125,LHE_pdf_weights=ak.Array(p.tolist()),
                 LHE_scale_weights=ak.Array(q.tolist()))
        with uproot.recreate(t) as f:
            f.mktree(TREE, {k:v.type.content if isinstance(v,ak.Array) else v.dtype for k,v in d.items()})
            f[TREE].extend(d)
            f.mktree("Runs",{"genEventSumw":"float64","LHEPdfSumw":"var * float64","LHEScaleSumw":"var * float64"})
            f["Runs"].extend(dict(genEventSumw=np.array([6.]), LHEPdfSumw=ak.Array([p.mean(0).tolist()]),
                                  LHEScaleSumw=ak.Array([q.mean(0).tolist()])))
        for mode in ("background","VH","ttH","ggH","VBF"):
            args = SimpleNamespace(edges=[0,.33,.66,1],pair=[(t,t)],region="SR",score="dnn_score",
                factor=[],method="hessian",process="X",output=tmp+"/"+mode+".root",
                alpha_step=.0015,mode=mode,nano=None if mode=="background" else [t])
            run(args)
            with uproot.open(args.output) as f:
                assert np.allclose(f["X_alphaSUp"].values(),2.03 if mode=="background" else 2)
                if mode in ("ggH","VBF"):
                    assert "X_QCDscale_XUp" not in f
                else:
                    assert np.allclose(f["X_QCDscale_XUp"].values(),2.2 if mode=="background" else 2)
                    assert np.allclose(f["X_QCDscale_XDown"].values(),1.8 if mode=="background" else 2)
                for i in [1,2]:
                    for side in ["Up","Down"]:
                        assert np.isclose(f[f"X_PDFX{i}{side}"].values().sum(),6)


if __name__ == "__main__":
    test_pdfx()
