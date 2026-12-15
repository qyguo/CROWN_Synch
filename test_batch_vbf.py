import tempfile
import subprocess
from pathlib import Path
import numpy as np
import uproot
from aaaa_2425 import generate
from scripts.samples_vbf import identify, LUMI, XS, INC, FIL, output_name
from Datasets.Hmumu.Background_22EE import background_files
from Datasets.Hmumu.HToMumu_26 import signal_files

for key, path in {**background_files, **signal_files}.items():
    if key != "DY_105To160_No-VBF-Fil":
        assert identify(path) == key, path

with tempfile.TemporaryDirectory() as tmp:
    src = Path(tmp)/"input files"
    dest = Path(tmp)/"output files"
    src.mkdir()
    ones = np.ones(2)
    d = dict(event=np.array([11,22]), run=ones, lumi=ones, trg_single_mu24=ones,
             is_vbf_leading=ones, nbjets_medium=ones*0, nbjets_loose=ones*0,
             nmuon_VHttH_extra=ones*0, nelectron_VHttH_extra=ones*0,
             nmuons=ones*2, nelectrons=ones*0, SoftActivityJetNjets5=ones,
             mu1_fromH_charge=-ones,mu1_fromH_ptErr=ones,mu2_fromH_ptErr=ones)
    for prefix in ("mu1_fsr_kit_bsc","mu2_fsr_kit_bsc","dimuon_fsr_kit_bsc","jet1","jet2"):
        for k,v in zip(("pt","eta","phi","mass"),(60,1 if "1" in prefix else -1,1,125 if prefix.startswith("di") else 1)):
            d[prefix+"_"+k] = ones*v
    with uproot.recreate(src/"Muon_26C.root") as f:
        f["ntuple"] = d
    for key in [INC,FIL]:
        with uproot.recreate(src/Path(background_files[key]).name.replace("2022EE","2026")) as f:
            f["ntuple"] = dict(d, genWeight=ones, puweight=ones, IsoMu24_event_sf_approx=ones,
                                id_wgt_mu_1=ones,id_wgt_mu_2=ones,iso_wgt_mu_1=ones,
                                iso_wgt_mu_2=ones,genvbffilter_flag=np.array([0,1]))
            f["conditions"] = {"genEventSumw":np.array([100.])}
    cmd = generate("2026","nominal",src,dest)
    subprocess.run(["bash","-c",cmd],check=True)
    for key,events in [(INC,[11]),(FIL,[22]),("data",[11,22])]:
        with uproot.open(dest/output_name("",key)) as f:
            t = f["data_two_jet_m110To150_VBF"]
            assert t["event"].array().tolist() == events
            assert np.all(t["year"].array(library="np")==2026)
            assert np.allclose(t["eventWeight"].array(library="np"),1 if key=="data" else XS[key]*LUMI["2026"]/100)
