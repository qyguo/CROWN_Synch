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

# Summer24 directory contains alternate generators and both merged and split data.
with tempfile.TemporaryDirectory() as tmp:
    src = Path(tmp)
    for stem in """
BBH-Hto2Mu_Par-M-125_powheg
DYto2Mu-2Jets_Bin-MLL-105to160_amcatnloFXFX
DYto2Mu-2Jets_Bin-MLL-105to160_Fil-VBF_amcatnloFXFX
EWK-2L2J_Bin-MLL-50-MJJ-120_TuneCH3_13p6TeV_madgraph-herwig7
EWK-2Mu2J_Bin-M2Mu-105to160-M2J-120_madgraph
EWK-2Mu2J_Bin-MLL-105to160_TuneCH3_13p6TeV_madgraph-herwig7
GluGluH-Hto2Mu_Par-M-125_powheg
GluGluZH-Zto2L-Hto2Mu_Par-M-125_powheg
TbarWplusto2L2Nu_powheg
THQ-ctcvcp-Hto2Mu-4FS_Par-M-125_madgraph
THW-ctcvcp-Hto2Mu-5FS_Par-M-125_madgraph
TTH-Hto2Mu_Par-M-125_powheg
TTto2L2Nu_powheg
TWminusto2L2Nu_powheg
TZQB-Zto2L-4FS_Bin-MLL-30_amcatnlo
VBFH-Hto2Mu_Par-M-125_powheg
VBF-Hto2Mu_Par-M-125_amcatnlo
WminusH-Hto2Mu_Par-M-125_powhegMINLO
WplusH-Hto2Mu_Par-M-125_powhegMINLO
WWto2L2Nu_powheg
WWW-4F_amcatnlo
WWZ-4F_amcatnlo
WZto2L2Q_powheg
WZto3LNu_powheg
WZZ-5F_amcatnlo
ZH-Hto2Mu_Par-M-125_powhegMINLO
ZZto2L2Nu_powheg
ZZto2L2Q_powheg
ZZto4L_powheg
ZZZ-5F_amcatnlo
""".split():
        path = src/(stem+"_RunIII2024Summer24.root")
        assert identify(path) in XS
        path.touch()
    for stream in (0,1):
        for run in "CDEFGHI":
            version = 2 if stream and run in "GH" else 1
            (src/f"Muon{stream}_UL24{run}-MINIv6NANOv15-v{version}.root").touch()
        (src/f"Muon{stream}_UL24I-MINIv6NANOv15_v2-v1.root").touch()
    (src/"Muon_24.root").touch()
    for mode in ("nominal","all"):
        script = generate("2024",mode,src,src/"out")
        assert script.count(" --mode ") == 31 and "Muon_24.root" in script
        assert "Muon0_" not in script and "Muon1_" not in script
        assert script.count("--dy-filter pass")==script.count("--dy-filter fail")==1
        for name in ("EWK_LLJJ_M105To160", "EWK_LLJJ_M105To160_M2J120_madgraph",
                     "VBFHToMuMu_M125", "VBFHToMuMu_M125_amcatnlo"):
            assert "/"+name+".root" in script
