import tempfile
from types import SimpleNamespace
from skim_vbf import *


def test_skim():
    with tempfile.TemporaryDirectory() as tmp:
        args = SimpleNamespace(input=tmp+"/in.root",output=tmp+"/out.root",chunksize=1,
                               xs_pb=None,lumi_pb=1.,sumw=1.,dy_filter=None)
        one = np.ones(2)
        d = {k:one for k in JETS}
        d.update(event=np.array([1,2]), trg_single_mu24=one, is_vbf_leading=np.array([1,0]),
                 njets=2*one, w_perjet=one, jet1_eta=3*one, jet2_eta=-3*one)
        for k in ("pt","eta","phi","mass"):
            d["dimuon_fsr_kit_bsc_"+k] = 125*one
        for mc in (False,True):
            if mc:
                args.xs_pb = 2.
                d.update(genWeight=-one, puweight=one, IsoMu24_event_sf_approx=.9*one)
                for k in JETS+["njets","w_perjet"]:
                    d[k+"__JERup"] = d[k]
                d["is_vbf_leading__JERup"] = np.array([0,1])
                for typ in ("id","iso"):
                    for i in (1,2):
                        for s in ("","__MuonEffup","__MuonEffdown"):
                            d[f"{typ}_wgt_mu_{i}"+s] = one
                for k,n in zip(sorted(THEORY),(103,9,4)):
                    d[k] = ak.Array([[1.]*n]*2)
            with uproot.recreate(args.input) as f:
                f["ntuple"] = d
            skim(args)
            with uproot.open(args.output) as f:
                assert f[TREE]["event"].array().tolist() == [1]
                assert np.isclose(f[TREE]["eventWeight"].array()[0], -1.8 if mc else 1.)
                if mc:
                    assert f[TREE+"__JERup"]["event"].array().tolist() == [2]
                    assert len(f[TREE]["LHE_pdf_weights"].array()[0]) == 103


if __name__ == "__main__":
    test_skim()
