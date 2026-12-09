from ..quantities import output as q
from ..quantities import nanoAOD as n
from code_generation.producer import Producer

Weights = Producer(
    name="PerJetWeightsV2",
    call='basefunctions::PerJetEventWeights({df}, {output}, {input}, "{perjet_weight_file}", {is_dyjets}, {is_wjets})',
    input=[q.good_jet_collection,q.Jet_pt_corrected,n.Jet_eta,n.Jet_associatedGenJet,q.is_vbf_leading,q.dimuon_fsr_kit_bsc_pt],
    output=[q.perjet_weights_v2],scopes=["vbfhmm"],
)
Nominal = Producer(
    name="PerJetWeightV2Nominal",
    call='basefunctions::CollectionWeight({df}, {output}, {input})',
    input=[q.perjet_weights_v2],output=[q.perjet_weight_v2],scopes=["vbfhmm"],
)
