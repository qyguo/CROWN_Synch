"""End-to-end synthetic regression for all three PDF modes."""
import json
import sys
import tempfile
from pathlib import Path
from unittest.mock import patch
import numpy as np
import uproot
import combine_vbf as c
import generate_vbf_datacards_v2 as cards


def test_all():
    with tempfile.TemporaryDirectory() as tmp:
        p = Path(tmp)
        cfg = dict(ggh_thu=True,vbf_thu=True,files={k:[k] for k in cards.PROCESSES+("data_obs",)},
                   edges=[0,.25,.5,.75,1])
        (p/"config.json").write_text(json.dumps(cfg))
        v = np.ones(8)
        d = {"diMufsr_kit_BSC_mass":np.repeat([125.,140.],4),
             "dnn_t":np.tile([.1,.3,.6,.9],2),"eventWeight":v,
             "HTXS_njets30":2*v,"HTXS_Higgs_pt":120*v,"HTXS_stage_1_pTjet30":101*v,
             c.FINE:209*v,c.CAT:209*v}
        for up,down in c.RATIOS.values():
            d[up],d[down] = v*1.01,v*.99
        pdf = 1+np.random.default_rng(11).normal(0,.002,(8,103))
        pdf[:,0]=1
        for name in list(cfg["files"])+[a[1] for a in c.ALT.values()]:
            d[c.MATCH] = v if name=="DYJ01" else v*2
            with uproot.recreate(p/(name+".root")) as f:
                f[c.TREE] = dict(d,LHE_pdf_weights=pdf,LHE_scale_weights=np.ones((8,9)),
                                 PS_weights=np.ones((8,4)))
                for k in cards.shape_nuisances("2024"):
                    if k.startswith(("jer","jes")):
                        for side in ("Up","Down"):
                            f[c.TREE+"__"+k+side] = d
        with patch.object(sys,"argv",["combine","-i",tmp,"-o",str(p/"out"),"-y","2024",
                                       "--config",str(p/"config.json"),"--pdf-mode","all"]):
            c.main()
        with patch.object(sys,"argv",["cards","--era","2024","--shape-dir",str(p/"out"),
                                      "--output-dir",tmp,"--pdf-mode","all","--exclude-rare"]):
            cards.main()
        assert len(list(p.glob("*.txt")))==3
        for card in p.glob("*.txt"):
            text = card.read_text()
            for group in ("theory","experimental","PDF","NormDYJ01"):
                assert group+" group =" in text
        for path in (p/"out").glob("*.json"):
            r = json.loads(path.read_text())["pdf_closure"]["DYJ2"]
            assert r["B"]["covariance_relative_error"]<1e-11
            for region in ("SR","SB"):
                a=r["A"][region]
                np.testing.assert_allclose(a["model_rate_sigma"],a["raw_rate_sigma"])
        with uproot.open(next(p.glob("*_B.inputs.root"))) as f:
            modes = np.vstack([np.hstack([f[f"vbf_ch3_24_vbfHmm_{region}/DYJ2_PDFPC{i}DY_2024Up"].values()-1
                                          for region in ("SR","SB")]) for i in range(8)])
            diff=pdf[:,1:101]-1
            np.testing.assert_allclose(modes.T@modes,diff@diff.T,atol=1e-12)


if __name__=="__main__":
    test_all()
