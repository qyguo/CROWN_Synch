input_dir = "/publicfs/cms/data/hzz/guoqy/Hmumu/2022EE/After_hadd/"
input_dir = "/publicfs/cms/data/hzz/guoqy/Hmumu/2022EE/After_hadd_Inc_nbJetsnMuons/"
input_dir = "/publicfs/cms/data/hzz/guoqy/Hmumu/2022EE/After_hadd_Inc/"

masses = [125]
#prod = ["GluGluHToMuMu","VBFHToMuMu","WplusH HToMuMu","WminusH HToMuMu","ZH HToMuMu","ttHToMuMu"]
prod = ["GluGluHto2Mu","VBFHto2Mu","WplusHto2Mu","WminusHto2Mu","qqZHto2Mu","ggZHto2Mu","TTHto2Mu","bbHto2Mu","tHQ_Hto2Mu","tHW_Hto2Mu"]
# ggH 51.72*2.16e-4
# VBF 4.112*2.16e-4
xs_sig_new = { "GluGluHto2Mu_M-125": 0.011171520,
               "VBFHto2Mu_M-125": 0.00088819200,
               "VBFHto2Mu_M-125_herwig": 0.00088819200,
               "WplusHto2Mu_M-125": 0.000193425,
               "WminusHto2Mu_M-125": 0.000123532,
               "qqZHto2Mu_M-125": 0.000205393,
               "ggZHto2Mu_M-125": 2.8662436e-06,
               "TTHto2Mu_M-125": 0.000124032,
               "bbHto2Mu_M-125": 0.00011399076,
               "tHQ_Hto2Mu_M-125": 1.8224800e-05,
               "tHW_Hto2Mu_M-125": 3.7496000e-06,
}
xs_err_new = { "GluGluHto2Mu_M-125": 0.0,
               "VBFHto2Mu_M-125": 0.0,
               "VBFHto2Mu_M-125_herwig": 0.0,
               "WplusHto2Mu_M-125": 0.0,
               "WminusHto2Mu_M-125": 0.0,
               "qqZHto2Mu_M-125": 0.0,
               "ggZHto2Mu_M-125": 0.0,
               "TTHto2Mu_M-125": 0.0,
               "bbHto2Mu_M-125": 0.0,
               "tHQ_Hto2Mu_M-125": 0.0,
               "tHW_Hto2Mu_M-125": 0.0,
}
#xs_sig_new = {	"GluGluHToMuMu_M125": 0.0114359,
#		"GluGluHToMuMu_M120": 0.,
#		"GluGluHToMuMu_M130": 0.,
#		"VBFHToMuMu_M125": 0.000884275,
#		"VBFHToMuMu_M120": 0.000,
#		"VBFHToMuMu_M130": 0.000,
#		"WplusH HToMuMu WToAll M125": 0.000,
#		"WplusH HToMuMu WToAll M120": 0.000,
#		"WplusH HToMuMu WToAll M130": 0.000,
#		"WminusH HToMuMu WToAll M125": 0.000,
#		"WminusH HToMuMu WToAll M120": 0.000,
#		"WminusH HToMuMu WToAll M130": 0.0000,
#		"ZH HToMuMu ZToAll M125": 0.000,
#		"ZH HToMuMu ZToAll M120": 0.000,
#		"ZH HToMuMu ZToAll M130": 0.000,
#		"ttHToMuMu M125": 0.000,
#		"ttHToMuMu M120": 0.000,
#		"ttHToMuMu M130": 0.0000,
#}
#xs_err_new = {	"GluGluHToMuMu_M125": 0.0,
#		"GluGluHToMuMu_M120": 0.0,
#		"GluGluHToMuMu_M130": 0.0,
#		"VBFHToMuMu_M125": 0.0,
#		"VBFHToMuMu_M120": 0.0,
#		"VBFHToMuMu_M130": 0.0,
#		"WplusH HToMuMu WToAll M125": 0.0,
#		"WplusH HToMuMu WToAll M120": 0.0,
#		"WplusH HToMuMu WToAll M130": 0.0,
#		"WminusH HToMuMu WToAll M125": 0.0,
#		"WminusH HToMuMu WToAll M120": 0.0,
#		"WminusH HToMuMu WToAll M130": 0.0,
#		"ZH HToMuMu ZToAll M125": 0.0,
#		"ZH HToMuMu ZToAll M120": 0.0,
#		"ZH HToMuMu ZToAll M130": 0.0,
#		"ttHToMuMu M125": 0.0,
#		"ttHToMuMu M120": 0.0,
#		"ttHToMuMu M130": 0.0,
#}
xs_sig = {}
xs_err = {}
for p in prod:
    for m in masses:
        xs_sig["%s_M-%i"%(p,m)] = xs_sig_new["%s_M-%i"%(p,m)]
        xs_err["%s_M-%i"%(p,m)] = xs_err_new["%s_M-%i"%(p,m)]
        if m == 125 and p == "VBFHto2Mu":
            xs_sig["%s_M-%i_herwig"%(p,m)] = xs_sig_new["%s_M-%i_herwig"%(p,m)]
            xs_err["%s_M-%i_herwig"%(p,m)] = xs_err_new["%s_M-%i_herwig"%(p,m)]



signal_samples = []
signal_files = {}
for p in prod:
    for m in masses:
        signal_samples.append("%s_M-%i"%(p,m))
        signal_files["%s_M-%i"%(p,m)] = "%s%s_M-%i_powheg_2022EE.root"%(input_dir,p,m)
        #xs_sig["%s_M-%i"%(p,m)] *= 20
        #xs_err["%s_M-%i"%(p,m)] *= 20

##
#for m in masses:
#	signal_samples.append("Wto3l_M%i"%(m))
#	signal_files["Wto3l_M%i"%(m)] = "%sWto3l_M%i.root"%(input_dir,m)
#	#xs_sig["Wto3l_M%i"%(m)] *= 0.01
#	xs_sig["Wto3l_M%i"%(m)] *= 1.3
#	xs_err["Wto3l_M%i"%(m)] *= 1.3
#	sumW_sig["Wto3l_M%i"%(m)] = read_sumW("%ssumW/Wto3l_M%i.txt"%(input_dir,m))
#signal_samples.append("Wto3l_M30_New")
#signal_files["Wto3l_M30_New"] = "%sWto3l_M30_New.root"%(input_dir)
#xs_sig["Wto3l_M30_New"] *= 0.01
#sumW_sig["Wto3l_M30_New"] = read_sumW("%ssumW/Wto3l_M30_New.txt"%(input_dir))
signal_samples.append("GluGluHto2Mu_M-125_powhegMINNLO")
signal_files["GluGluHto2Mu_M-125_powhegMINNLO"] = "%sGluGluHto2Mu_M-125_powhegMINNLO_2024.root"%(input_dir)
xs_sig["GluGluHto2Mu_M-125_powhegMINNLO"] = 0.0114359
xs_err["GluGluHto2Mu_M-125_powhegMINNLO"] = 0.0


signal_vars = [
"Flag_DiMuonFromHiggs",
"Flag_LeptonChargeSumVeto",
#"Flag_dimuon_Zmass_veto",
"dimuon_fsr_kit_bsc_pt",
"dimuon_fsr_kit_bsc_eta",
"dimuon_fsr_kit_bsc_phi",
"dimuon_fsr_kit_bsc_mass",
"mu1_fsr_kit_bsc_pt",
"mu1_fsr_kit_bsc_eta",
"mu1_fsr_kit_bsc_phi",
"mu2_fsr_kit_bsc_pt",
"mu2_fsr_kit_bsc_eta",
"mu2_fsr_kit_bsc_phi",
"mu1_kit_bsc_pt",
"mu1_kit_bsc_eta",
"mu1_kit_bsc_phi",
"mu2_kit_bsc_pt",
"mu2_kit_bsc_eta",
"mu2_kit_bsc_phi",
"mu1_bsc_pt",
"mu1_bsc_eta",
"mu1_bsc_phi",
"mu2_bsc_pt",
"mu2_bsc_eta",
"mu2_bsc_phi",
"mu1_rawpT",
"mu1_raw_eta",
"mu1_raw_phi",
"mu1_raw_mass",
"mu2_rawpT",
"mu2_raw_eta",
"mu2_raw_phi",
"mu2_raw_mass",
#"H_eta",
#"H_mass",
#"H_phi",
#"H_pt",
"dijet_eta",
"dijet_mass",
"event",
"genWeight",
"genmet_phi",
"genmet_pt",
#"is_data",
#"is_diboson",
#"is_dyjets",
#"is_embedding",
#"is_gghmm",
#"is_top",
#"is_triboson",
#"is_vbfhmm",
#"is_vhmm",
#"is_wjets",
#"is_zjjew",
"jet1_eta",
"jet1_mass",
"jet1_phi",
"jet1_pt",
"jet2_eta",
"jet2_mass",
"jet2_phi",
"jet2_pt",
"lumi",
"met_phi",
"met_pt",
#"mu1_fromH_eta",
#"mu1_fromH_phi",
#"mu1_fromH_pt",
"mu1_mu2_dphi",
#"mu2_fromH_eta",
#"mu2_fromH_phi",
#"mu2_fromH_pt",
"mumuH_dR",
"nbjets_loose",
"nbjets_medium",
"nelectrons",
"njets",
"nmuons",
"puweight",
"run",
"trg_single_mu24",
#"trg_single_mu27",
"id_wgt_mu_1",
"id_wgt_mu_2",
"iso_wgt_mu_1",
"iso_wgt_mu_2",
"mu1_fromH_ptErr",
"mu2_fromH_ptErr",
"pt_rc_1",
"pt_rc_2",
#"prefiring_wgt",
"fsrPhoton_pt_1",
"fsrPhoton_eta_1",
"fsrPhoton_phi_1",
"fsrPhoton_dROverEt2_1",
"fsrPhoton_relIso03_1",
"fsrPhoton_pt_2",
"fsrPhoton_eta_2",
"fsrPhoton_phi_2",
"fsrPhoton_dROverEt2_2",
"fsrPhoton_relIso03_2",
"SoftActivityJetNjets5",
#"jet1_qgl",
#"jet2_qgl",
#"jet1_rawMass",
#"jet2_rawMass",
#"jet1_rawpT",
#"jet2_rawpT",
#"BSC_pt_1",
#"BSC_pt_2",
#"BSC_pt_rc_1",
#"BSC_pt_rc_2",
#"BSC_pt_roc_1",
#"BSC_pt_roc_2",
#"pt_roc_1",
#"pt_roc_2",
#"BSC_ptErr_1",
#"BSC_ptErr_2",
#"BSC_Chi2_1",
#"BSC_Chi2_2",
#"PDF_uncertainty_down",
#"PDF_uncertainty_up",
#"qcd_unc_down",
#"qcd_unc_up",
#"id_wgt_mu_1__MuonEffdown",
#"id_wgt_mu_1__MuonEffup",
#"iso_wgt_mu_1__MuonEffdown",
#"iso_wgt_mu_1__MuonEffup",
#"id_wgt_mu_2__MuonEffdown",
#"id_wgt_mu_2__MuonEffup",
#"iso_wgt_mu_2__MuonEffdown",
#"iso_wgt_mu_2__MuonEffup",
#"pt_kit_1",
#"pt_kit_2",
#"BSC_pt_kit_1",
#"BSC_pt_kit_2",
"mu1_fromH_bsConstrainedChi2",
"mu2_fromH_bsConstrainedChi2",
"mu1_fromH_bsConstrainedPt",
"mu2_fromH_bsConstrainedPt",
#"pt_kit_bsc_1",
#"pt_kit_bsc_2",
#"pt_kit_1",
#"pt_kit_2",
#"pt_bsc_1",
#"pt_bsc_2",
#"pt_rc_bsc_1",
#"pt_rc_bsc_2",
]
