"""Shared Run 3 naming and normalization for premerged CROWN samples."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from Datasets.Hmumu.Background_22EE import xs_bkg
from Datasets.Hmumu.HToMumu_26 import xs_sig
from Datasets.Hmumu.Data_26 import data_samples

LUMI = {"2024":109820., "2025":110840., "2026":25950.}
XS = {**xs_bkg, **xs_sig}
SHORT_NAMES = {
    "DYto2Mu-2Jets_MLL-105To160_": "DY_105To160",
    "EWK_2L2J_":                    "EWK_LLJJ_M50",
    'DYJetsToLL_M-50-madgraphMLM': 'DY_50MLM',
    'DYto2L-2Jets_MLL-50_amcatnloFXFX': 'DY_50FxFx',

    "GluGluHto2Mu_M-125_":         "GluGluHto2Mu_M-125",
    "VBFHto2Mu_M-125_":            "VBFHto2Mu_M-125",
    "TTH_Hto2Mu_M-125_":           "TTHto2Mu_M-125",
    #"WminusH_Hto2Mu_":             "WminusHto2Mu_M-125",
    #"WplusH_Hto2Mu_":              "WplusHto2Mu_M-125",
    "WminusH_Hto2Mu_M-125_":             "WminusHto2Mu_M-125",
    "WplusH_Hto2Mu_M-125_":              "WplusHto2Mu_M-125",
    "WminusH_Hto2Mu_WtoAll_M-125_":      "WminusHto2Mu_M-125",
    "WplusH_Hto2Mu_WtoAll_M-125_":       "WplusHto2Mu_M-125",

    #"ZH_Hto2Mu_":                  "qqZHto2Mu_M-125",
    #"ggZHto2Mu_M-125_":             "ggZHto2Mu_M-125",
    "ZH_Hto2Mu_M-125_":                  "qqZHto2Mu_M-125",
    "ZH_Hto2Mu_ZtoAll_M-125_":           "qqZHto2Mu_M-125",
    "GluGluZH_Zto2L_Hto2Mu_M-125_":      "ggZHto2Mu_M-125",
    "GluGluZH-Zto2L-Hto2Mu_M-125_":      "ggZHto2Mu_M-125",


    "bbHto2Mu_M-125_":              "bbHto2Mu_M-125",
    "BBH-Hto2Mu_M-125_":                 "bbHto2Mu_M-125",
    "THQ-ctcvcp-Hto2Mu-4FS_M-125_":       "tHQ_Hto2Mu_M-125",
    "THW-ctcvcp-Hto2Mu-5FS_M-125_":       "tHW_Hto2Mu_M-125",

    "TTto2L2Nu_":                  "TTTo2L2Nu",
    "TWminusto2L2Nu_":             "ST_tW_top",
    "TbarWplusto2L2Nu_":           "ST_tW_antitop",
    "TZQB-4FS_OnshellZ_":          "tZq",
    "TZQB-Zto2L-4FS_MLL-30_":      "tZq",

    "WWto2L2Nu_":                  "WWTo2L2Nu",
    "WZto2L2Q_":                   "WZTo2L2Q",
    "WZto3LNu_":                   "WZTo3LNu",
    "ZZto2L2Nu_":                  "ZZTo2L2Nu",
    "ZZto2L2Q_":                   "ZZTo2L2Q",
    "ZZto4L_":                     "ZZTo4L",

    "WWW_4F_":                     "WWW",
    "WWZ_4F_":                     "WWZ",
    "WZZ_":                        "WZZ",
    "ZZZ_":                        "ZZZ",
    "Muon":                        "data",
}
INC = "DY_105To160"
FIL = INC+"_VBF-Fil"
FILTER = {INC:"fail", FIL:"pass"}
GG = "GluGluHto2Mu_M-125"
VBF = "VBFHto2Mu_M-125"
OUTPUT = {INC:INC+"_Inc_failvbffilter", FIL:INC+"_Fil-VBF_passvbffilter",
          GG:"GluGluHToMuMu_M125", VBF:"VBFHToMuMu_M125"}
SHORT_NAMES.update({k:k for k in XS})
SHORT_NAMES.update({v:k for k,v in OUTPUT.items()})
SHORT_NAMES.update({"DYto2Mu-2Jets_MLL-50_amcatnloFXFX":"DYto2Mu_50FxFx",
                    "VBFH-Hto2Mu_Par-M-125":VBF, "GluGluH-Hto2Mu_Par-M-125":GG})


def identify(path):
    s = Path(path).stem.lower()
    if s.startswith(("muon","data_")) or s in data_samples:
        return "data"
    if s.startswith("dy") and "105to160" in s:
        if "no-vbf-fil" in s:
            raise ValueError("Pre-filtered No-VBF-Fil is not inclusive DY")
        return FIL if any(k in s for k in ("fil-vbf","vbf-fil","vbffilter")) and "failvbffilter" not in s else INC
    if s.startswith("ewk") and "105to160" in s:
        return "EWK_LLJJ_M105To160"
    for prefix in sorted(SHORT_NAMES, key=len, reverse=True):
        key = prefix.rstrip("_").lower()
        if s == key or s.startswith((key+"_",key+"-")):
            return SHORT_NAMES[prefix]
    raise ValueError(f"Unknown input {path}, add its mapping to scripts/samples_vbf.py")


def output_name(path, sample):
    s = Path(path).stem.lower()
    name = OUTPUT.get(sample,sample)
    if sample == VBF and "herwig" in s:
        name += "_herwig"
    elif sample == VBF and "amcatnlo" in s:
        name += "_amcatnlo"
    elif sample == GG and "amcatnlo" in s:
        name += "_amcatnloFXFX"
    elif sample == "EWK_LLJJ_M105To160" and "pythia8" in s:
        name += "_pythia8"
    return name+".root"
