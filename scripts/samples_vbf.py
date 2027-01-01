"""Shared Run 3 naming and normalization for premerged CROWN samples."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from Datasets.Hmumu.Data_26 import data_samples

if __package__:
    from .xs_lumi import LUMI, XS, SOURCE_YEAR, canonical_year
else:
    from xs_lumi import LUMI, XS, SOURCE_YEAR, canonical_year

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
    "TTto4Q_":                     "TTto4Q",
    "TTtoLNu2Q_":                  "TTtoLNu2Q",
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
SHORT_NAMES["DYto2Mu-2Jets_Bin-MLL-50_amcatnloFXFX"] = "DYto2Mu_50FxFx"
SHORT_NAMES.update({"DYto2Mu-2Jets_MLL-50_amcatnloFXFX":"DYto2Mu_50FxFx",
                    "VBFH-Hto2Mu_Par-M-125":VBF, "GluGluH-Hto2Mu_Par-M-125":GG})


# RunIII2024Summer24 NanoAODv15 dataset prefixes.
SHORT_NAMES.update({
    "BBH-Hto2Mu_Par-M-125": "bbHto2Mu_M-125",
    "GluGluZH-Zto2L-Hto2Mu_Par-M-125": "ggZHto2Mu_M-125",
    "THQ-ctcvcp-Hto2Mu-4FS_Par-M-125": "tHQ_Hto2Mu_M-125",
    "THW-ctcvcp-Hto2Mu-5FS_Par-M-125": "tHW_Hto2Mu_M-125",
    "TTH-Hto2Mu_Par-M-125": "TTHto2Mu_M-125",
    "VBF-Hto2Mu_Par-M-125": VBF,
    "WminusH-Hto2Mu_Par-M-125": "WminusHto2Mu_M-125",
    "WplusH-Hto2Mu_Par-M-125": "WplusHto2Mu_M-125",
    "ZH-Hto2Mu_Par-M-125": "qqZHto2Mu_M-125",
    "EWK-2L2J_Bin-MLL-50-MJJ-120": "EWK_LLJJ_M50",
    "TZQB-Zto2L-4FS_Bin-MLL-30": "tZq",
    "WWW-4F": "WWW",
    "WWZ-4F": "WWZ",
    "WZZ-5F": "WZZ",
    "ZZZ-5F": "ZZZ",
})


def identify(path):
    s = Path(path).stem.lower()
    if s.startswith(("muon","singlemuon","data_")) or s in data_samples:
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
    elif sample == "EWK_LLJJ_M105To160" and "bin-m2mu-105to160-m2j-120" in s:
        name += "_M2J120_madgraph"
    return name+".root"
