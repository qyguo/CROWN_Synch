"""Run 3 VBF skim normalization. Edit defaults here for both batch and single-file skims.

MC weight = XS[sample] * LUMI[year] / sumGenWeight.
Signal values already include H -> mu mu. Data has unit weight.
"""

# Integrated luminosity [pb^-1]
LUMI = {
    "2022": 7990.0,
    "2022EE": 26680.0,
    "2023": 17960.0,
    "2023BPix": 9680.0,
    "2024": 109820.0,
    "2025": 110840.0,
    "2026": 25950.0,
}

# Legacy DNN era labels. The year branch retains the calendar year.
SOURCE_YEAR = {era: int(era[:4]) for era in LUMI}
SOURCE_YEAR.update({"2022EE": -2022, "2023BPix": -2023})


def canonical_year(value):
    return {era[2:].lower(): era for era in LUMI}.get(value.lower(), value)


# Background cross sections [pb], migrated from Background_22EE
XS_BKG = {
    "DY_50MLM": 6345.99,
    "DY_50FxFx": 6345.99,
    "DYto2Mu_50FxFx": 2091.7,
    "DYto2Mu_MLL-50to120_powheg": 2219,
    "DYto2Mu_MLL-120to200_powheg": 21.65,
    # Inclusive DY uses its full XS before the gen-level fail selection.
    "DY_105To160": 48.196713,
    "DY_105To160_No-VBF-Fil": 45.146972,
    "DY_105To160_VBF-Fil": 3.049741,
    "EWK_LLJJ_M50": 1.2013304,
    "EWK_LLJJ_M105To160": 0.091062946,
    "ZZTo4L": 1.65,
    "ZZTo2L2Nu": 1.19,
    "WWTo2L2Nu": 12.98,
    "WZTo3LNu": 5.31,
    "ZZTo2L2Q": 8.08,
    "WZTo2L2Q": 8.17,
    "WWW": 0.2328,
    "WWZ": 0.1851,
    "WZZ": 0.06206,
    "ZZZ": 0.01591,
    "TTTo2L2Nu": 97.4488,
    "ST_tW_top": 4.6511,
    "ST_tW_antitop": 4.6511,
    "tZq": 0.0801,
}

# Signal cross sections times branching fractions [pb], migrated from HToMumu_26
XS_SIG = {
    "GluGluHto2Mu_M-125": 0.01117152,
    "VBFHto2Mu_M-125": 0.000888192,
    "VBFHto2Mu_M-125_herwig": 0.000888192,
    "WplusHto2Mu_M-125": 0.000193425,
    "WminusHto2Mu_M-125": 0.000123532,
    "qqZHto2Mu_M-125": 0.000205393,
    "ggZHto2Mu_M-125": 2.8662436e-06,
    "TTHto2Mu_M-125": 0.000124032,
    "bbHto2Mu_M-125": 0.00011399076,
    "tHQ_Hto2Mu_M-125": 1.82248e-05,
    "tHW_Hto2Mu_M-125": 3.7496e-06,
    "GluGluHto2Mu_M-125_powhegMINNLO": 0.0114359,
}

XS = {**XS_BKG, **XS_SIG}
