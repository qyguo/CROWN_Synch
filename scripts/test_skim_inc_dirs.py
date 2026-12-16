import subprocess
import tempfile
from pathlib import Path
import numpy as np
import uproot
from skim_inc import COMPACT, FACTORS
from samples_vbf import XS, INC, LUMI


def test_dirs():
    with tempfile.TemporaryDirectory() as tmp:
        base=Path(tmp)
        for kind,ext in [("105to160",""),("105to160","_ext1-v2"),("105to160_Fil-VBF",""),("50","")]:
            folder=base/f"DYto2Mu-2Jets_Bin-MLL-{kind}_amcatnloFXFX_RunIII2024Summer24{ext}"
            folder.mkdir()
            for n in [0,2]:
                d={k:np.ones(n) for k in (*COMPACT,*FACTORS)}
                for k in ("is_VBF","is_VH","is_TTH","is_SB","is_ZCR"):
                    d[k]*=0
                d["dimuon_fsr_kit_bsc_mass"]*=125
                d["genvbffilter_flag"]=np.arange(n)
                d["w_perjet"]=d.pop("w_jet")*2
                d["w_DY"]*=3
                with uproot.recreate(folder/f"{n}.root") as f:
                    f.mktree("ntuple",{k:v.dtype for k,v in d.items()}).extend(d)
                    f.mktree("conditions",{"genEventSumw":"float64"}).extend({"genEventSumw":np.array([10.])})
        subprocess.run(["bash",str(Path(__file__).with_name("skim_dy_sync_v9.sh")),tmp],check=True)
        paths=list((base/"Inc_compact_none").glob("*.root"))
        assert len(paths)==3
        for path in paths:
            with uproot.open(path) as f:
                flag=f["ntuple"]["genvbffilter_flag"].array(library="np")
                np.testing.assert_equal(flag,[0,1]* (2 if "_Inc" in path.name else 1))
        subprocess.run(["bash",str(Path(__file__).with_name("skim_dy_sync_v9.sh")),"--dy-filter","auto",tmp],check=True)
        paths=list((base/"Inc_compact_auto").glob("*.root"))
        assert len(paths)==3
        for path in paths:
            with uproot.open(path) as f:
                t=f["ntuple"]
                assert t.num_entries==(1 if "pass" in path.name else 2)
                assert len(t.keys())==47
                if "fail" in path.name:
                    np.testing.assert_allclose(t["eventWeight"].array(library="np"),6*XS[INC]*LUMI["2024"]/40)


if __name__=="__main__":
    test_dirs()
