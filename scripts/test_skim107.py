import tempfile
from types import SimpleNamespace
from skim_vbf import *


def test_skim():
    cli = ["-y","2025","-i", "in.root", "-o", "out.root"]
    assert parse_args(cli).mode == "all"
    assert parse_args(cli + ["--nominal-only"]).mode == "nominal"
    for mode in ("nominal", "all"):
        assert parse_args(cli + ["--mode",mode]).mode == mode
    for alias, era, lumi, label in [("22", "2022", 7990, 2022), ("22EE", "2022EE", 26680, -2022),
                                    ("23", "2023", 17960, 2023), ("23BPix", "2023BPix", 9680, -2023)]:
        assert parse_args(["-i","in","-o","out","-y",alias]).year == era
        assert LUMI[era] == lumi and SOURCE_YEAR[era] == label
    a = np.array([[5.],[3.],[0.],[4.]])
    b = np.array([[5.],[0.],[4.],[-3.]])
    phi, cos = angles(a,b,np.array([-1]))
    assert np.allclose(angles(b,a,np.array([1])), (phi,cos))
    assert np.isclose(cos[0], 70/np.sqrt(74*99))
    with tempfile.TemporaryDirectory() as tmp:
        args = SimpleNamespace(year="2025",input=tmp+"/in.root",output=tmp+"/out.root",chunksize=1,
                               xs_pb=None,lumi_pb=1.,sumw=1.,dy_filter=None)
        one = np.ones(2)
        d = {k:one for k in JETS}
        d.update(event=np.array([1,2]), trg_single_mu24=one, is_vbf_leading=np.array([1,0]),
                 njets=2*one, w_perjet=one, jet1_eta=3*one, jet2_eta=-3*one)
        for k in ("pt","eta","phi","mass"):
            d["dimuon_fsr_kit_bsc_"+k] = 125*one
        d.update(run=one, lumi=one, nmuons=2*one, nelectrons=0*one,
                 SoftActivityJetNjets5=one, w_DY=one, w_wjets=one)
        zero = one*0
        d.update(nmuons=2*one, nelectrons=zero, nbjets_loose=zero, nbjets_medium=zero,
                 nmuon_VHttH_extra=zero, nelectron_VHttH_extra=zero,
                 mu1_fromH_charge=-one, mu1_fromH_ptErr=one, mu2_fromH_ptErr=one,
                 dimuon_fsr_kit_bsc_eta=zero, dimuon_fsr_kit_bsc_pt=20*one,
                 dimuon_fsr_kit_bsc_phi=zero, jet1_pt=50*one, jet2_pt=50*one,
                 jet1_phi=zero, jet2_phi=np.pi*one)
        for i,pt,phi in [(1,70,0),(2,50,np.pi)]:
            for k,v in zip(("pt","eta","phi","mass"),(pt,0,phi,.105)):
                d[f"mu{i}_fsr_kit_bsc_{k}"] = v*one
        assert categories(dict(d,nbjets_medium=one)).tolist() == [3,1]
        assert categories(dict(d,nmuon_VHttH_extra=one)).tolist() == [3,2]
        assert categories(d).tolist() == [3,4]
        for mc in (False,True):
            args.year = "2022EE" if mc else "2023BPix"
            args.mode = "all"
            if mc:
                args.xs_pb = 2.
                d["w_perjet_variations"] = ak.Array([[1.,1.1]]*2)
                d["HTXS_stage1_2_cat_pTjet30GeV"] = (205*one).astype(np.int32)
                d.update(genWeight=-one, puweight=one, puweight_up=one, puweight_down=one, IsoMu24_event_sf_approx=.9*one)
                for k in JETS+["njets","w_perjet"]:
                    d[k+"__JERup"] = d[k]
                d["is_vbf_leading__JERup"] = np.array([0,1])
                for typ in ("id","iso"):
                    for i in (1,2):
                        for s in ("","__MuonEffup","__MuonEffdown"):
                            d[f"{typ}_wgt_mu_{i}"+s] = one
                for k,n in zip(sorted(THEORY),(103,9,4)):
                    d[k] = ak.Array([[1.]*n]*2)
                d["PS_weights"] = ak.Array([[1.1,1.2,.9,.8]]*2)
                d["LHE_scale_weights"] = ak.Array([[1,.7,1,.6,1,1.4,1,1.3,1],
                                                   [1,.7,1,.6,1.4,1,1.3,1]])
                d["LHE_pdf_weights"] = ak.Array([[1.]*101+[.98,1.02]]*2)
                d["id_wgt_mu_1__MuonEffup"] = one*1.05
            with uproot.recreate(args.input) as f:
                f["ntuple"] = d
            skim(args)
            with uproot.open(args.output) as f:
                assert f[TREE]["event"].array().tolist() == [1]
                assert np.isclose(f[TREE]["eventWeight"].array()[0], -1.8 if mc else 1.)
                for name in ([TREE,TREE+"__JERup"] if mc else [TREE]):
                    tree = f[name]
                    assert ("nbjets_medium" in tree) == (name == TREE)
                    assert tree["source_year"].array().tolist() == [SOURCE_YEAR[args.year]]
                    assert set(MODEL) <= set(tree.keys())
                    if name != TREE:
                        assert set(tree.keys()) == set(SHIFT_KEEP)
                        assert np.isclose(tree["R_pT"].array()[0],1/6)
                        continue
                    for k,v in dict(pTMu1oMmm=.56, R_pT=1/6, z_star=0, cate_index=3,
                                    cos_theta_CS=0, phi_CS=np.pi).items():
                        assert np.isclose(abs(tree[k].array()[0]),v)
                    assert np.isclose(tree["1oDiMuResolution"].array()[0],2/np.hypot(1/70,1/50))
                if mc:
                    assert f[TREE+"__JERup"]["event"].array().tolist() == [2]
                    assert len(f[TREE]["LHE_pdf_weights"].array()[0]) == 103


            args.mode = "nominal"
            full = args.output
            args.output = tmp+"/quick.root"
            skim(args)
            with uproot.open(full) as ref, uproot.open(args.output) as f:
                assert f.keys(cycle=False) == [TREE]
                tree = f[TREE]
                assert tree["year"].array().tolist() == [int(args.year[:4])]
                assert set(tree.keys()) == set(ref[TREE].keys())
                assert ("w_perjet_variations" in tree) == mc
                assert ("w_perjet_variations" in ref[TREE]) == mc
                assert {"cate_index", "eventWeight", *MODEL} <= set(tree.keys())
                if mc:
                    for branch, value in dict(id_MuonEffup=1.05, alphaS_up=1.015,
                            alphaS_down=.985, ISR_up=1.1, FSR_down=.8, LHEFac_up=1.4,
                            LHEFac_down=.6, LHERen_up=1.3, LHERen_down=.7).items():
                        assert np.isclose(tree[branch].array()[0], value)
                assert not any(k.startswith("dnn_") for k in tree.keys())
                assert ("HTXS_stage1_2_cat_pTjet30GeV" in tree) == mc
                for k in MODEL + ["eventWeight", "event"]:
                    np.testing.assert_array_equal(tree[k].array(library="np"),
                                                  ref[TREE][k].array(library="np"))
            args.output = full


if __name__ == "__main__":
    test_skim()
