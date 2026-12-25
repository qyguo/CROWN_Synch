"""Write weighted synchronization TH1Ds from compact sync-v9 ntuples."""
import argparse
import json
from pathlib import Path
import numpy as np
import uproot
from uproot.writing.identify import to_TH1x, to_TAxis

CFG = Path(__file__).with_name("binning.json")
REG = ("ZSB", "HSB", "SR")
CAT = {"ggF":"is_GGH", "VBF":"is_VBF"}
FILES = {
    "ggH":["GluGluHToMuMu_M125_amcatnloFXFX"],
    "VBF":["VBFHToMuMu_M125"],
    "VH":["WminusHto2Mu_M-125","WplusHto2Mu_M-125","qqZHto2Mu_M-125"],
    "ttH":["TTHto2Mu_M-125"],
    "TTbar":["TTto4Q","TTtoLNu2Q","TTto2L2Nu"],
    "Data":["data"],
}
DY = {"DYto2Mu_50FxFx":("ZSB",),
      "DY_105To160_Inc_failvbffilter":("HSB","SR"),
      "DY_105To160_Fil-VBF_passvbffilter":("HSB","SR")}
BR = {f"mu{i}_{k}":f"mu{i}_fsr_kit_bsc_{k}" for i in (1,2) for k in ("pt","eta")}
BR.update(mll="dimuon_fsr_kit_bsc_mass",ptll="dimuon_fsr_kit_bsc_pt",
          etall="dimuon_fsr_kit_bsc_eta",mjj="dijet_mass")
BR.update({f"jet{i}_{k}":f"jet{i}_{k}" for i in (1,2) for k in ("pt","eta","phi")})


class Hist:
    def __init__(self, spec, z_mass):
        self.edges = np.asarray(spec["edges"],float)
        if z_mass and self.edges[0] == 110:
            self.edges = np.arange(70.,111.)
        if not np.all(np.diff(self.edges)>0):
            raise ValueError("Invalid edges")
        self.label = spec["label"]
        self.sumw = np.zeros(len(self.edges)+1)
        self.sumw2 = np.zeros_like(self.sumw)
        self.entries = 0
        self.wx = self.wx2 = 0.

    def fill(self,x,w):
        if not np.isfinite(x).all() or not np.isfinite(w).all():
            raise ValueError(f"Nonfinite inputs for {self.label}")
        bins = np.minimum(np.searchsorted(self.edges,x,side="right"),len(self.edges)-1)
        self.sumw += np.bincount(bins,weights=w,minlength=len(self.sumw))
        self.sumw2 += np.bincount(bins,weights=w*w,minlength=len(self.sumw))
        self.entries += len(x)
        valid = bins>0
        self.wx += np.sum((w*x)[valid])
        self.wx2 += np.sum((w*x*x)[valid])

    def root(self,name):
        axis = to_TAxis("xaxis",self.label,len(self.edges)-1,self.edges[0],self.edges[-1],self.edges)
        return to_TH1x(name,self.label,self.sumw,self.entries,self.sumw[1:].sum(),
                       self.sumw2[1:].sum(),self.wx,self.wx2,self.sumw2,axis)


def run(folder,output,config=CFG,z_mass=False,step=100000):
    cfg=json.loads(config.read_text())
    hist={(s,r,c,k):Hist(spec,z_mass and r=="ZSB" and k=="mll")
          for s in cfg["samples"] for r in cfg["regions"] for c in cfg["categories"]
          for k,spec in cfg["variables"].items()}
    inputs=[(s,name,tuple(REG)) for s,names in FILES.items() for name in names]
    inputs.extend(("DY",name,regions) for name,regions in DY.items())
    inputs.extend([("EWKZ", "EWK_LLJJ_M50", ("ZSB",)),
                   ("EWKZ", "EWK_LLJJ_M105To160", ("HSB", "SR"))])
    paths=[folder/(name+".root") for _,name,_ in inputs]
    missing=[str(p) for p in paths if not p.is_file()]
    if missing:
        raise FileNotFoundError("\n".join(missing))
    if output.resolve() in [p.resolve() for p in paths]:
        raise ValueError("Choose a separate ROOT output")
    for (s,name,regions),path in zip(inputs,paths):
        print("[read]",path,regions,flush=True)
        with uproot.open(path) as f:
            tree=f["ntuple"]
            cols=set(BR.values())|set(CAT.values())|{"is_ZCR","njets","trg_single_mu24"}
            if s!="Data":
                cols.add("eventWeight")
            if s=="DY" and "ZSB" not in regions and "genvbffilter_flag" in tree:
                cols.add("genvbffilter_flag")
            if cols-set(tree.keys()):
                raise KeyError(f"{path}: missing {cols-set(tree.keys())}")
            for a in tree.iterate(sorted(cols),step_size=step,library="np",how=dict):
                if "genvbffilter_flag" in a and np.any(a["genvbffilter_flag"]!=int("passvbffilter" in name)):
                    raise ValueError(f"Unexpected DY stitching flag in {name}")
                v={k:a[b] for k,b in BR.items()}
                n=a["njets"]
                w=np.ones(len(n)) if s=="Data" else a["eventWeight"].astype(float)
                two=n>=2
                px,py,pz=np.zeros((3,len(n)))
                for j in ("jet1","jet2"):
                    pt,eta,phi=(v[j+"_"+k][two].astype(float) for k in ("pt","eta","phi"))
                    px[two]+=pt*np.cos(phi)
                    py[two]+=pt*np.sin(phi)
                    pz[two]+=pt*np.sinh(eta)
                v["ptjj"]=np.hypot(px,py)
                v["etajj"]=np.arcsinh(pz/np.maximum(v["ptjj"],1e-12))
                m = v["mll"]
                # Assign both shared endpoints to SR. Blind data in every observable.
                sr = (m >= 120) & (m <= 130)
                region_masks = {"ZSB": a["is_ZCR"] == 1, "SR": sr,
                                "HSB": (m >= 110) & (m <= 150) & ~sr}
                keep = a["trg_single_mu24"] == 1
                if s == "Data":
                    keep &= (m < 115) | (m > 135)
                for r in regions:
                    for c,flag in CAT.items():
                        sel=region_masks[r] & (a[flag] == 1) & keep
                        masks=[sel,sel&(n>=1),sel&two]
                        for k in cfg["variables"]:
                            count=2 if k.endswith("jj") or k.startswith("jet2") else int(k.startswith("jet1"))
                            mask=masks[count]
                            hist[s,r,c,k].fill(v[k][mask],w[mask])
    output.parent.mkdir(parents=True,exist_ok=True)
    with uproot.recreate(output) as out:
        for key,h in hist.items():
            name="__".join(key)
            out[name]=h.root(name)
    print("[done]",len(hist),"histograms",output)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("-i","--input-dir",type=Path,required=True)
    p.add_argument("-o","--output",type=Path,required=True)
    p.add_argument("--config",type=Path,default=CFG)
    p.add_argument("--z-mass-window",action="store_true",help="Use 70-110 GeV for ZSB mll instead of the JSON 110-150 range")
    args=p.parse_args()
    run(args.input_dir,args.output,args.config,args.z_mass_window)
