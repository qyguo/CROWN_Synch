"""Shared 2024 sync and SRSB selection."""
from code_generation.producer import Filter, Producer, ProducerGroup, ExtendedVectorProducer
from ..quantities import nanoAOD as n, output as q
from . import electrons, event, jets, lepton_v7, muons, triggers


def global_step(name, source):
    return Producer(name=name, call=source.call, input=list(source.input["vbfhmm"]),
                    output=source.output, scopes=["global"])


# BaseMuonsV6 already applies the complete good-muon selection. Build one pair
# globally so jet cleaning and all candidate observables use identical indices.
GoodMask = Producer(name="SelectedMuons", call="physicsobject::CombineMasks({df}, {output}, {input})",
                    input=[q.base_muons_mask], output=[q.good_muons_mask], scopes=["global"])
Ordered = global_step("OrderedMuons", muons.MuonCollection)
Pair = Producer(name="SelectedDimuon",
    call="basefunctions::HighestPtOSPair({df}, {output}, {input}, {dimuon_mass_low}, {dimuon_mass_high})",
    input=event.Mask_DiMuonPair_BSC.input["vbfhmm"],
    output=[q.dimuon_HiggsCand_collection], scopes=["global"])
Overlap = Producer(
    name="CleanHiggsMuonJets",
    call="basefunctions::CandidateJetMask({df}, {output}, {input}, {deltaR_jet_veto})",
    input=[n.Jet_eta, n.Jet_phi, q.Muon_eta_corrected, q.Muon_phi_corrected,
           q.dimuon_HiggsCand_collection],
    output=[q.jet_overlap_veto_mask], scopes=["global"],
)

# The per-jet calibration is defined for strictly >25 GeV.
JetPt = Producer(name="SelectedJetPt",
    call="basefunctions::AnalysisJetPt({df}, {output}, {input}, {min_jet_pt}, {strict_jet_pt})",
    input=[q.Jet_pt_corrected], output=[], scopes=["global"])
GoodJets = ProducerGroup(
    name="CandidateCleanedJets", call=jets.GoodJets.call, input=[],
    output=[q.good_jets_mask], scopes=["global"],
    subproducers=[JetPt, Producer(name="SelectedJetEta", call=jets.JetEtaCut.call,
        input=[n.Jet_eta], output=[], scopes=["global"]), jets.JetIDCut_v15, Overlap],
)
MapEventFilter = Filter(name="JetMapEventVeto",
    call="physicsobject::jet::FilterJetMapEvents({df}, {input}, {jet_veto_map}, {jet_veto_tag})",
    input=[n.Jet_pt, n.Jet_eta, n.Jet_phi, q.jet_id_v15, n.Jet_neEmEF, n.Jet_chEmEF],
    scopes=["global"], subproducers=[])

_source = jets.JetPtCorrection_2022_v15_v3
JetPtMC = Producer(name="JetPtMC2024",
    call=_source.call[:-1] + ', "{jer_region_tag}", true)',
    input=_source.input["global"], output=[q.Jet_pt_corrected], scopes=["global"])

ElectronMask = ProducerGroup(
    name="AdditionalElectronMask", call=lepton_v7.ElectronMask.call, input=[],
    output=[q.electron_VHttH_mask], scopes=["global"],
    subproducers=[
        Producer(name="ExtraElectron"+step.name, call=step.call,
                 input=step.input["global"], output=[], scopes=["global"])
        for step in (lepton_v7.ElectronKinematicMask, lepton_v7.ElectronGapMask,
                     electrons.ElectronIDCut)
    ],
)


def muon_sf(i, kind):
    return Producer(
        name=f"Muon{i}{kind}SplitSF",
        call=('basefunctions::MuonSplitSF({df}, {output}, {input}, "{muon_sf_file}", '
              '"{low_KIND_sf}", "{high_KIND_sf}", {muon_split}, "{muon_sf_varation}")'
              ).replace("KIND", kind),
        input=[getattr(q, f"mu{i}_fsr_kit_bsc_pt"), getattr(q, f"mu{i}_fsr_kit_bsc_eta")],
        output=[getattr(q, f"{kind}_wgt_mu_{i}")], scopes=["vbfhmm"],
    )


MuonSF = ProducerGroup(name="MuonSplitSF", call=None, input=None, output=None,
    scopes=["vbfhmm"], subproducers=[muon_sf(i, k) for i in (1, 2) for k in ("id", "iso")])

# Keep the kinematic decision internal. The only public flag includes both vetoes.
Dijet = Producer(name="LeadingPairKinematics", call=jets.LeadingDijetSelection.call,
    input=jets.LeadingDijetSelection.input["vbfhmm"],
    output=[q.vbf_leading_index_1, q.vbf_leading_index_2, q.mjj_leading,
            q.deta_jj_leading, q.leading_dijet_kinematics], scopes=["vbfhmm"])

Leading = Producer(name="LeadingVBF",
    call=("basefunctions::VBFWithVetoes({df}, {output}, {input}, "
          "{vetottH_max_nbjets_loose}, {vetottH_max_nbjets_medium})"),
    input=[q.leading_dijet_kinematics, q.nbjets_loose, q.nbjets_medium,
           q.nmuon_VHttH_extra, q.nelectron_VHttH_extra],
    output=[q.is_vbf_leading], scopes=["vbfhmm"])

AnyVBF = Filter(name="AnyLeadingVBF",
    call='basefunctions::FilterFlagsAny({df}, "VBF baseline nominal or shifted", {input})',
    input=[q.is_vbf_leading], scopes=["vbfhmm"], subproducers=[])

TriggerApprox = Producer(name="IsoMu24Approx",
    call="basefunctions::IsoMu24Approx({df}, {output}, {input}, {isomu24_plateau_pt})",
    input=[q.mu1_fsr_kit_bsc_pt, q.mu2_fsr_kit_bsc_pt, q.mu1_IsoMu24_sf, q.mu2_IsoMu24_sf],
    output=[q.IsoMu24_event_sf_approx], scopes=["vbfhmm"])

Factors = [q.w_perjet, q.w_DY, q.w_wjets]
Vectors = [q.w_perjet_variations]
NominalOnly = [q.w_DY, q.w_wjets]
WeightOutputs = [q.IsoMu24_event_sf_approx, *Factors]
UnitWeights = [
    Producer(name="Unit_" + out.name, call="basefunctions::DefineQuantity({df}, {output}, 1.0)",
             input=[], output=[out], scopes=["vbfhmm"]) for out in WeightOutputs
]
JetFactors = Producer(name="IndependentJetFactors",
    call='basefunctions::JetFactors({df}, {output}, {input}, "{perjet_weight_file}")',
    input=[q.good_jet_collection, q.Jet_pt_corrected, n.Jet_eta, n.Jet_associatedGenJet],
    output=Vectors, scopes=["vbfhmm"])
NominalFactors = Producer(name="NominalJetFactors",
    call=JetFactors.call.replace("JetFactors(", "JetFactors<true>("),
    input=JetFactors.input["vbfhmm"], output=[q.w_perjet], scopes=["vbfhmm"])
ProcessFactors = Producer(name="NominalProcessFactors",
    call='basefunctions::ProcessFactors({df}, {output}, {input}, "{perjet_weight_file}")',
    input=[q.good_jet_collection, q.is_vbf_leading, q.dimuon_fsr_kit_bsc_pt],
    output=NominalOnly, scopes=["vbfhmm"])

Trigger = ExtendedVectorProducer(
    name="HiggsPairTrigger", call=triggers.GenerateSingleMuonTriggerFlagsForDiMuChannel_2022.call,
    input=[q.muon_leadingp4_H, q.muon_subleadingp4_H, n.TriggerObject_bit,
           n.TriggerObject_id, n.TriggerObject_pt, n.TriggerObject_eta, n.TriggerObject_phi],
    output="flagname", scope=["vbfhmm"], vec_config="singlemuon_trigger")

TriggerSF = ProducerGroup(name="HiggsPairTriggerSF", call=None, input=None, output=None,
    scopes=["vbfhmm"], subproducers=[
        Producer(name=f"Muon{i}PlateauSF",
            call=('basefunctions::MuonSplitSF({df}, {output}, {input}, "{muon_sf_file}", '
                  '"{muon_trigger_sf_name}", "{medium_trigger_sf_name}", '
                  '{muon_split}, "nominal", {isomu24_plateau_pt})'),
            input=[getattr(q, f"mu{i}_fsr_kit_bsc_pt"), getattr(q, f"mu{i}_fsr_kit_bsc_eta")],
            output=[getattr(q, f"mu{i}_IsoMu24_sf")], scopes=["vbfhmm"])
        for i in (1, 2)])

CompactJets = [
    Producer(name="Selected_" + out.name,
             call="basefunctions::" + fn + "({df}, {output}, {input})",
             input=[q.good_jet_collection, source], output=[out], scopes=["vbfhmm"])
    for out, source, fn in [
        (q.good_jet_pt, q.Jet_pt_corrected, "SelectedJetValues<float>"),
        (q.good_jet_eta, n.Jet_eta, "SelectedJetValues<float>"),
        (q.good_jet_genmatched, n.Jet_associatedGenJet, "SelectedGenMatch"),
    ]
]
