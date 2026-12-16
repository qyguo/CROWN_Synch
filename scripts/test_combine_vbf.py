"""Synthetic end-to-end Combine template check. Run with python test_combine_vbf.py."""
import json
from pathlib import Path
import tempfile
import sys
from unittest.mock import patch
import numpy as np
import uproot
import combine_vbf as c


def test_shapes():
    with tempfile.TemporaryDirectory() as tmp:
        p = Path(tmp)
        cfg = dict(ggh_thu=True,vbf_thu=True, files={"ggH_hmm":["gg"],"qqH_hmm":["signal"], "EWKZ":["herwig"],"data_obs":["data"],
                          "DYJ01":["dy1","dy2"],"DYJ2":["dy1","dy2"]},
                   edges=[0.,.5,1.], stxs={"qqH_hmm":{"migration":{"101":[1.15,.85]}}})
        cfg["sums"] = {"signal.root":str(p/"sums.json")}
        (p/"sums.json").write_text(json.dumps(dict(genEventSumw=1.,LHEPdfSumw=[1.]*103,
                                                  LHEScaleSumw=[1.]*9)))
        (p/"samples.json").write_text(json.dumps(cfg))
        for name in ("gg","signal","herwig","data","dy1","dy2",c.ALT["qqH_hmm"][1],c.ALT["EWKZ"][1]):
            n = 8
            v = np.ones(n)
            alt = name in [a[1] for a in c.ALT.values()]
            d = {"diMufsr_kit_BSC_mass":np.repeat([115.,135.,110.,150.],2),
                 "dnn_t":np.tile([0.,1.],4), c.MATCH:np.repeat([1,2,1,2],2),
                 "eventWeight": np.tile([1.,2.],4) if alt else v,
                 "HTXS_njets30":2*v,"HTXS_Higgs_pt":120*v,"HTXS_stage_1_pTjet30":np.tile([101,102],4), c.FINE:np.tile([201,209],4), c.CAT:np.full(n,101)}
            for u,l in c.RATIOS.values():
                d[u],d[l] = v*1.01,v*.99
            pdf = np.ones((n,103))
            pdf[:,1] += .02
            pdf[:,102] += .04
            if name=="herwig":
                d["alphaS_up"] = v*np.nan
                pdf = pdf[:,:101]
            sc = np.ones((n,9))
            sc[:,0] = 1.2 if name!="dy2" else .8
            sc[:,2] = 10.
            ps = np.tile([1.1,1.2,.9,.8],(n,1))
            with uproot.recreate(p/(name+".root")) as f:
                f[c.TREE] = dict(d,LHE_pdf_weights=pdf,LHE_scale_weights=sc,
                                 PS_weights=ps[:,:1] if name=="herwig" else ps)
                for shift in ("Up","Down"):
                    f[c.TREE+"__jerbarrel"+shift] = d
        with patch.object(sys,"argv",["combine","-i",tmp,"-o",str(p/"out"),"-y","2024",
                                      "--config",str(p/"samples.json")]):
            c.main()
        files = list((p/"out").glob("vbf_ch*.root"))
        assert len(files)==2
        for path in files:
            with uproot.open(path) as f:
                assert not any("_HTXS_" in k for k in f.keys())
                assert len([k for k in f.keys() if k.startswith("ggH_hmm_THU_ggH_")])==18
                np.testing.assert_allclose(f["ggH_hmm_THU_ggH_VBF3jUp"].values(),[1.36,2.47])
                assert len([k for k in f.keys() if k.startswith("qqH_hmm_THU_VBF_")])==20
                up = f["qqH_hmm_THU_VBF_Jet01Up"].values()
                assert up[0]<2<up[1]
                np.testing.assert_allclose(up+f["qqH_hmm_THU_VBF_Jet01Down"].values(),[4,4])
                assert not any("RateShape" in k for k in f.keys())

                np.testing.assert_allclose(f["qqH_hmm_VBFPSDown"].values(),[2,0])
                assert "EWKZ_ISRUp" not in f
                assert "EWKZ_alphaSDown" not in f
                assert "EWKZ_pdf_hessian_EWKZUp" in f
                np.testing.assert_allclose(f["qqH_hmm_alphaSAcceptanceUp"].values(),[2.03]*2)
                assert "data_obs_jerbarrelUp" not in f
                for key, expected in {"qqH_hmm_ISRUp":[2.2]*2,"EWKZ_EWKPSUp":[2,4],
                        "qqH_hmm_VBFPSUp":[2,4],"DYJ01_jerbarrelUp":[2,2],
                        "DYJ2_QCDscale_DYJ2Up":[2,2],"qqH_hmm_migrationUp":[2.3]*2,
                        "qqH_hmm_pdf_hessian_qqH_hmmUp":[2.04]*2}.items():
                    np.testing.assert_allclose(f[key].values(),expected)
                np.testing.assert_allclose(f["qqH_hmm"].variances(),[2,2])
                assert np.isclose(f["qqH_hmm_PDFqqH_hmm_hessian1Down"].values().sum(),4)


if __name__=="__main__":
    test_shapes()
