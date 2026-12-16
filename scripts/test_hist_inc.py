import tempfile
import hist_inc as h
from pathlib import Path
import numpy as np
import uproot


def test_hist():
    with tempfile.TemporaryDirectory() as tmp:
        d=Path(tmp)
        for name in sum(h.FILES.values(),[])+list(h.DY):
            a={k:np.ones(4) for k in h.BR.values()}
            a.update(njets=np.array([0,1,2,2]),trg_single_mu24=np.ones(4),
                     eventWeight=np.array([2.,3.,-1.,4.]),dimuon_fsr_kit_bsc_mass=np.array([90.,112.,125.,126.]),
                     mu1_fsr_kit_bsc_pt=np.full(4,160.),jet1_pt=np.full(4,50.),jet2_pt=np.full(4,30.))
            for k,j in zip(h.REG.values(),[0,1,2]):
                a[k]=np.array([0,1,2,2])==j
            a["is_VBF"]=a["njets"]>=2
            a["is_GGH"]=~a["is_VBF"]
            with uproot.recreate(d/(name+".root")) as f:
                f.mktree("ntuple",{k:v.dtype for k,v in a.items()}).extend(a)
        h.run(d,d/"exact.root",step=2)
        with uproot.open(d/"exact.root") as f:
            assert f["DY__ZSB__ggF__mll"].values(flow=True)[0]==2
        h.run(d,d/"out.root",z_mass=True,step=2)
        with uproot.open(d/"out.root") as f:
            assert len(f.keys())==768
            t=f["DY__SR__VBF__mu1_pt"]
            assert t.classname=="TH1D" and t.values()[-1]==6 and t.variances()[-1]==34
            assert f["DY__ZSB__ggF__mll"].values().sum()==2
            assert f["VH__SR__VBF__ptjj"].values().sum()==9
            assert f["TTbar__HSB__ggF__jet2_eta"].values(flow=True).sum()==0
            assert f["Data__SR__VBF__mll"].values().sum()==2


if __name__=="__main__":
    test_hist()
