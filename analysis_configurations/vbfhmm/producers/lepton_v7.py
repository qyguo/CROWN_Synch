from ..quantities import output as q
from ..quantities import nanoAOD as n
from code_generation.producer import Producer

MuonMask=Producer(name="VHttHMuonMaskV7",call="basefunctions::LooseVHttHMuonMask({df}, {output}, {input}, {veto_muon_min_pt}, {veto_muon_max_eta}, {veto_muon_max_miniiso})",input=[q.Muon_pt_corrected,q.Muon_eta_corrected,n.Muon_isGlobal,n.Muon_isTracker,n.Muon_mediumId,n.Muon_miniPFRelIso_all],output=[q.muon_VHttH_mask],scopes=["global"])
ElectronMask=Producer(name="VHttHElectronMaskV7",call="basefunctions::LooseVHttHElectronMask({df}, {output}, {input}, {veto_electron_min_pt}, {veto_electron_max_eta}, {veto_electron_max_miniiso})",input=[n.Electron_pt,n.Electron_eta,n.Electron_miniPFRelIso_all],output=[q.electron_VHttH_mask],scopes=["global"])
ElectronCount=Producer(name="VHttHElectronCountV7",call="quantities::NumberOfGoodObjects({df}, {output}, {input})",input=[q.electron_VHttH_mask],output=[q.nelectron_VHttH],scopes=["global"])
# Higgs candidate is dimuon, so every electron passing this mask is additional.
ElectronExtra=Producer(name="VHttHElectronExtraV7",call="quantities::NumberOfGoodObjects({df}, {output}, {input})",input=[q.electron_VHttH_mask],output=[q.nelectron_VHttH_extra],scopes=["global"])
