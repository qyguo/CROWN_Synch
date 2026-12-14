from pathlib import PurePosixPath
# python3 aaaa.py >>  skim_22_v5_unc_SRSB.sh

SHORT_NAMES = {
    "DYto2Mu-2Jets_MLL-105To160_": "DY_105To160",
    "EWK_2L2J_":                    "EWK_LLJJ_M50",
    'DYJetsToLL_M-50-madgraphMLM': 'DY_50MLM',
    'DYto2L-2Jets_MLL-50_amcatnloFXFX': 'DY_50FxFx',

    "GluGluHto2Mu_M-125_":         "GluGluHto2Mu_M-125",
    "VBFHto2Mu_M-125_":            "VBFHto2Mu_M-125",
    "TTH_Hto2Mu_M-125_":           "TTHto2Mu_M-125",
    "WminusH_Hto2Mu_M-125_":             "WminusHto2Mu_M-125",
    "WplusH_Hto2Mu_M-125_":              "WplusHto2Mu_M-125",
    "WminusH_Hto2Mu_WtoAll_M-125_":      "WminusHto2Mu_M-125",
    "WplusH_Hto2Mu_WtoAll_M-125_":       "WplusHto2Mu_M-125",

    "ZH_Hto2Mu_M-125_":                  "qqZHto2Mu_M-125",
    "ZH_Hto2Mu_ZtoAll_M-125_":           "qqZHto2Mu_M-125",
    "GluGluZH_Zto2L_Hto2Mu_M-125_":      "ggZHto2Mu_M-125",
    "GluGluZH-Zto2L-Hto2Mu_M-125_":      "ggZHto2Mu_M-125",
    "BBH-Hto2Mu_M-125_":                 "bbHto2Mu_M-125",
    "THQ-ctcvcp-Hto2Mu-4FS_M-125_":       "tHQ_Hto2Mu_M-125",
    "THW-ctcvcp-Hto2Mu-5FS_M-125_":       "tHW_Hto2Mu_M-125",

    "TTto2L2Nu_":                  "TTTo2L2Nu",
    "TWminusto2L2Nu_":             "ST_tW_top",
    "TbarWplusto2L2Nu_":           "ST_tW_antitop",
    "TZQB-4FS_OnshellZ_":          "tZq-4FS_OnshellZ",
    "TZQB-Zto2L-4FS_MLL-30_":      "tZq-Zto2L-4FS_MLL-30",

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


def get_short_name(full_name):
    filename = PurePosixPath(full_name).name
    ShortName=None

    # Special samples: check these before the general DY matching.
    if "Fil-VBF" in filename or "VBF-Fil" in filename or "VBFFilter" in filename:
        ShortName = "DY_105To160_VBF-Fil"
    elif (
        "DY_105To160_" in filename
        or "DYto2Mu-2Jets_MLL-105To160_amcatnloFXFX" in filename
    ):
        ShortName = "DY_105To160"
    elif any(pattern in filename for pattern in (
        "EWK_2Mu2J_105to160",
        "EWK_LLJJ_105to160",
        "EWK-2Mu2J_Bin-M2Mu-105to160",
        "EWK-2Mu2J_MLL-105To160",
        "EWK_2Mu2J_Bin-MLL-105to160",
        "EWK-2Mu2J_M2Mu-105to160",
        "EWK-2Mu2J_M2Mu-105To160",
    )):
        ShortName = "EWK_LLJJ_M105To160"

    elif filename.startswith("Muon"):
        ShortName = filename

    if ShortName is not None:
        return ShortName

    for prefix, short_name in SHORT_NAMES.items():
        if filename.startswith(prefix):
            return short_name

    raise ValueError(f"No short name configured for: {filename}")

from pathlib import Path
year_="2025_v5_SRSB_v2"
#year_="2024_v5_SRSB"
#input_dir="/eos/user/j/jiehan/HMuMuShare/"+year_+"/mc/"
#output_dir="/eos/user/j/jiehan/HMuMuShare/skimmed_ntuples/"+year_+"/"
#input_dir="/eos/user/h/hakou/Hmumu_Share/qguo/"+year_+"/After_hadd/"
#output_dir="/eos/user/z/zhangxu/sharing/hmm/skimmed_ntuples/"+year_+"_ggHVBF/"
input_dir="/eos/user/h/hakou/Hmumu_Share/qguo/"+year_+"/After_hadd/"
output_dir="/eos/user/h/hakou/Hmumu_Share/qguo/"+year_+"/skimmed_ntuples/SRSB/"
year_="2026"
input_dir="/eos/user/q/qguo/vbfhmm/"+year_+"_Horn/After_hadd/"
output_dir="/eos/user/q/qguo/vbfhmm/"+year_+"_Horn/skimmed_ntuples/SRSB/"
mc_directory = Path(input_dir)

#script_1="python /afs/cern.ch/work/q/qguo/Hmumu/ML_hmm/hzgml/scripts//skim_ntuples_Hmm_ggH_unc_2223_new.py -i  "
script_1=""
#script_2="python /afs/cern.ch/work/q/qguo/Hmumu/ML_hmm/hzgml/scripts//skim_ntuples_Hmm_ggH_unc_2425_data.py -i  "
#script_1_fail="python /afs/cern.ch/work/q/qguo/Hmumu/ML_hmm/hzgml/scripts//skim_ntuples_Hmm_ggH_unc_2425_DY_Inc_fail.py -i  "
#script_1_pass="python /afs/cern.ch/work/q/qguo/Hmumu/ML_hmm/hzgml/scripts//skim_ntuples_Hmm_ggH_unc_2425_DY_Fil_VBF_pass.py -i  "
script_2="python /afs/cern.ch/work/q/qguo/Hmumu/ML_hmm_new/skim_N/scripts/skim_ntuples_Hmm_ggH_unc_2223_new_sig.py  -i  "
script_1=script_2
script_1_fail="python /afs/cern.ch/work/q/qguo/Hmumu/ML_hmm_new/skim_N/scripts/skim_ntuples_Hmm_ggH_unc_2223_DY_Fil_VBF_fail.py  -i  "
script_1_pass="python /afs/cern.ch/work/q/qguo/Hmumu/ML_hmm_new/skim_N/scripts/skim_ntuples_Hmm_ggH_unc_2223_DY_Fil_VBF_pass.py  -i  "

for full_name in sorted(mc_directory.glob("*.root")):
    short_name = get_short_name(full_name)
    #print(f"{full_name} -> {short_name}")
    #if short_name not in ["DY_105To160","DY_105To160_VBF-Fil",]:  continue
    #if "Hto2Mu" not in short_name:  continue
    #if "ggZHto2Mu_M-125" not in short_name:  continue
    #if short_name not in ["EWK_LLJJ_M105To160","tHQ_Hto2Mu_M-125","tHW_Hto2Mu_M-125","ggZHto2Mu_M-125","WminusHto2Mu_M-125","WplusHto2Mu_M-125","qqZHto2Mu_M-125","bbHto2Mu_M-125","TTHto2Mu_M-125"]:  continue
    if short_name not in ["ggZHto2Mu_M-125"]:  continue
    #if "bbHto2Mu_M-125" not in short_name:  continue
    if short_name == "DY_105To160_VBF-Fil":
        print(f"{script_1_pass} {full_name}  -o {output_dir}/{short_name}_passvbffilter.root -y {year_}")
        continue
    if short_name == "DY_105To160":
        print(f"{script_1_fail} {full_name}  -o {output_dir}/{short_name}_Inc_failvbffilter.root -y {year_}")

    #if short_name not in ["GluGluHto2Mu_M-125","EWK_LLJJ_M105To160",]:  continue
    #if short_name not in ["GluGluHto2Mu_M-125","EWK_LLJJ_M105To160","VBFHto2Mu_M-125"]:  continue
    if short_name == "EWK_LLJJ_M105To160" and "pythia8" in full_name.name:
        print(f"{script_1} {full_name}  -o {output_dir}/{short_name}_pythia8.root -y {year_}")
    elif short_name == "GluGluHto2Mu_M-125" and "amcatnloFXFX" in full_name.name:
        print(f"{script_2} {full_name}  -o {output_dir}/{short_name}_amcatnloFXFX.root -y {year_}")
    elif short_name == "VBFHto2Mu_M-125" and ( "herwig" in full_name.name or "Herwig" in full_name.name):
        print(f"{script_2} {full_name}  -o {output_dir}/{short_name}_herwig.root -y {year_}")
    elif short_name == "VBFHto2Mu_M-125" and "amcatnlo" in full_name.name:
        print(f"{script_2} {full_name}  -o {output_dir}/{short_name}_amcatnlo.root -y {year_}")
    elif "Hto2Mu" not in short_name:
        print(f"{script_1} {full_name}  -o {output_dir}/{short_name}.root -y {year_}")
    elif "Hto2Mu" in short_name:
        print(f"{script_2} {full_name}  -o {output_dir}/{short_name}.root -y {year_}")

#input_data_dir="/eos/user/j/jiehan/HMuMuShare/"+year_+"/data/"
#data_directory = Path(input_data_dir)
#for full_name in sorted(data_directory.glob("*.root")):
#    short_name = get_short_name(full_name)
#    print(f"{script_1} {full_name}  -o {output_dir}/{short_name}.root -y {year_}")
