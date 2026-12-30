#ifndef GUARDJETS_H
#define GUARDJETS_H

namespace jet {
ROOT::RDF::RNode 
Calculate_JetDeltaEta(ROOT::RDF::RNode df, const std::string &outputname,
                                 const std::string &particle_pts,
                                 const std::string &particle_etas,
                                 const std::string &particle_phis,
                                 const std::string &particle_masses,
                                 const std::string &goodjets_index);
ROOT::RDF::RNode 
Calculate_JetMass(ROOT::RDF::RNode df, const std::string &outputname,
                                 const std::string &particle_pts,
                                 const std::string &particle_etas,
                                 const std::string &particle_phis,
                                 const std::string &particle_masses,
                                 const std::string &goodjets_index);
ROOT::RDF::RNode
VetoOverlappingJets(ROOT::RDF::RNode df, const std::string &output_col,
                    const std::string &jet_eta, const std::string &jet_phi,
                    const std::string &muon_eta, const std::string &muon_phi, const std::string &muon_mask,
                    const float &deltaRmin);
ROOT::RDF::RNode
VetoOverlappingJets(ROOT::RDF::RNode df, const std::string &output_col,
                    const std::string &jet_eta, const std::string &jet_phi,
                    const std::string &p4_1, const std::string &p4_2,
                    const float &deltaRmin);
ROOT::RDF::RNode
VetoOverlappingJets(ROOT::RDF::RNode df, const std::string &output_col,
                    const std::string &jet_eta, const std::string &jet_phi,
                    const std::string &p4_1, const float &deltaRmin);
ROOT::RDF::RNode VetoOverlappingJetsIsoLepOnly(ROOT::RDF::RNode df,
                                               const std::string &output_col,
                                               const std::string &jet_eta,
                                               const std::string &jet_phi,
                                               const std::string &p4_1,
                                               const std::string &lep_is_iso,
                                               const float &deltaRmin);
ROOT::RDF::RNode OrderJetsByPt(ROOT::RDF::RNode df,
                               const std::string &output_col,
                               const std::string &jet_pt,
                               const std::string &jetmask_name);
// Store original jet indices, mjj, absolute delta eta and an independent VBF flag.
ROOT::RDF::RNode DijetSelection(ROOT::RDF::RNode df,
    const std::string &index1, const std::string &index2,
    const std::string &mjj, const std::string &deta, const std::string &flag,
    const std::string &collection, const std::string &pt,
    const std::string &eta, const std::string &phi, const std::string &mass,
    bool maximum_mass, float min_mass, float min_deta,
    float min_leading_pt, float min_subleading_pt);
ROOT::RDF::RNode PassingDijetSelection(ROOT::RDF::RNode df,
    const std::string &index1, const std::string &index2,
    const std::string &mjj, const std::string &deta, const std::string &flag,
    const std::string &collection, const std::string &pt,
    const std::string &eta, const std::string &phi, const std::string &mass,
    float min_mass, float min_deta,
    float min_leading_pt, float min_subleading_pt);
} // end namespace jet

namespace physicsobject {
namespace jet {

ROOT::RDF::RNode CutID(ROOT::RDF::RNode df, const std::string &maskname,
                       const std::string &nameID, const int &idxID);
ROOT::RDF::RNode CutID(ROOT::RDF::RNode df, const std::string &maskname,
                       const std::string &nameID, const UChar_t &idxID); 
ROOT::RDF::RNode JetIdTightLepVeto_Cut(ROOT::RDF::RNode df,
                                       const std::string &output_col,
                                       const std::string &jet_eta,
                                       const std::string &jet_jetId,
                                       const std::string &jet_neHEF,
                                       const std::string &jet_neEmEF,
                                       const std::string &jet_muEF,
                                       const std::string &jet_chEmEF);
ROOT::RDF::RNode JetIdTightLepVeto_Cut_v12(ROOT::RDF::RNode df,
                                       const std::string &output_col,
                                       const std::string &jet_eta,
                                       const std::string &jet_jetId,
                                       const std::string &jet_neHEF,
                                       const std::string &jet_neEmEF,
                                       const std::string &jet_muEF,
                                       const std::string &jet_chEmEF);
ROOT::RDF::RNode JetIdTightLepVeto_Cut_v15(ROOT::RDF::RNode df,
                                          const std::string &output_col,
                                          const std::string &jet_eta,
                                          const std::string &jet_neHEF,
                                          const std::string &jet_neEmEF,
                                          const std::string &jet_chMultiplicity,
                                          const std::string &jet_neMultiplicity,
                                          const std::string &jet_chHEF,
                                          const std::string &jet_muEF,
                                          const std::string &jet_chEmEF);
ROOT::RDF::RNode CutPUID(ROOT::RDF::RNode df, const std::string &maskname,
                         const std::string &nameID, const std::string &jet_pt,
                         const int &idxID, const float &jet_pt_cut);
ROOT::RDF::RNode
JetPtCorrection(ROOT::RDF::RNode df, const std::string &corrected_jet_pt,
                const std::string &jet_pt, const std::string &jet_eta,
                const std::string &jet_phi, const std::string &jet_area,
                const std::string &jet_rawFactor, const std::string &jet_ID,
                const std::string &gen_jet_pt, const std::string &gen_jet_eta,
                const std::string &gen_jet_phi, const std::string &rho,
                bool reapplyJES,
                const std::vector<std::string> &jes_shift_sources,
                const int &jes_shift, const std::string &jer_shift,
                const std::string &jec_file, const std::string &jer_tag,
                const std::string &jes_tag, const std::string &jec_algo);
ROOT::RDF::RNode
JetPtCorrection_2022(ROOT::RDF::RNode df, const std::string &corrected_jet_pt,
                const std::string &jet_pt, const std::string &jet_eta,
                const std::string &jet_phi, const std::string &jet_area,
                const std::string &jet_rawFactor, const std::string &jet_ID,
                const std::string &gen_jet_pt, const std::string &gen_jet_eta,
                const std::string &gen_jet_phi, const std::string &rho,
                bool reapplyJES,
                const std::vector<std::string> &jes_shift_sources,
                const int &jes_shift, const std::string &jer_shift,
                const std::string &jec_file, const std::string &jer_tag,
                const std::string &jes_tag, const std::string &jec_algo);
ROOT::RDF::RNode
JetPtCorrection_2022(ROOT::RDF::RNode df, const std::string &corrected_jet_pt,
                const std::string &jet_pt, const std::string &jet_eta,
                const std::string &jet_phi, const std::string &jet_area,
                const std::string &jet_rawFactor, const std::string &jet_ID,
                const std::string &gen_jet_pt, const std::string &gen_jet_eta,
                const std::string &gen_jet_phi, const std::string &rho,
                bool reapplyJES,
                const std::vector<std::string> &jes_shift_sources,
                const int &jes_shift, const std::string &jer_shift,
                const std::string &jec_file, const std::string &jer_tag,
                const std::string &jes_tag, const std::string &jec_algo, 
                const std::string &jet_veto_map, const std::string &jet_veto_tag);
ROOT::RDF::RNode
JetPtCorrection_2022_v15(ROOT::RDF::RNode df, const std::string &corrected_jet_pt,
                const std::string &jet_pt, const std::string &jet_eta,
                const std::string &jet_phi, const std::string &jet_area,
                const std::string &jet_rawFactor, const std::string &jet_ID,
                const std::string &jet_neEmEF, const std::string &jet_chEmEF,
                const std::string &gen_jet_pt, const std::string &gen_jet_eta,
                const std::string &gen_jet_phi, const std::string &rho,
                bool reapplyJES,
                const std::vector<std::string> &jes_shift_sources,
                const int &jes_shift, const std::string &jer_shift,
                const std::string &jec_file, const std::string &jer_tag,
                const std::string &jes_tag, const std::string &jec_algo,
                const std::string &jet_veto_map, const std::string &jet_veto_tag);
ROOT::RDF::RNode
FilterJetMapEvents(ROOT::RDF::RNode df, const std::string &pt,
                   const std::string &eta, const std::string &phi,
                   const std::string &id, const std::string &neutral,
                   const std::string &charged, const std::string &file,
                   const std::string &tag);

ROOT::RDF::RNode
JetPtCorrection_data_2024(ROOT::RDF::RNode df,
                             const std::string &corrected_jet_pt,
                             const std::string &jet_pt,
                             const std::string &jet_eta,
                             const std::string &jet_phi,
                             const std::string &jet_area,
                             const std::string &jet_rawFactor,
                             const std::string &jet_ID,
                             const std::string &rho,
                             const std::string &jet_neEmEF,
                             const std::string &jet_chEmEF,
                             const std::string &run,
                             const std::string &jec_file,
                             const std::string &jes_tag,
                             const std::string &jec_algo,
                             const std::string &jet_veto_map,
                             const std::string &jet_veto_tag,
                             bool event_veto = true, bool fix30 = true);
ROOT::RDF::RNode
JetPtCorrection_data_2025(ROOT::RDF::RNode df,
                             const std::string &corrected_jet_pt,
                             const std::string &jet_pt,
                             const std::string &jet_eta,
                             const std::string &jet_phi,
                             const std::string &jet_area,
                             const std::string &jet_rawFactor,
                             const std::string &jet_ID,
                             const std::string &rho,
                             const std::string &jet_neEmEF,
                             const std::string &jet_chEmEF,
                             const std::string &run,
                             const std::string &jec_file,
                             const std::string &jes_tag,
                             const std::string &jec_algo,
                             const std::string &jet_veto_map,
                             const std::string &jet_veto_tag);
ROOT::RDF::RNode
JetPtCorrection_2022_v15_v2(ROOT::RDF::RNode df, const std::string &corrected_jet_pt,
                         const std::string &jet_pt, const std::string &jet_eta,
                         const std::string &jet_phi, const std::string &jet_area,
                         const std::string &jet_rawFactor, const std::string &jet_ID,
                         const std::string &jet_neEmEF, const std::string &jet_chEmEF,
                         const std::string &gen_jet_pt, const std::string &gen_jet_eta,
                         const std::string &gen_jet_phi, const std::string &rho,
                         bool reapplyJES,
                         const std::vector<std::string> &jes_shift_sources,
                         const int &jes_shift, const std::string &jer_shift,
                         const std::string &jec_file, const std::string &jer_tag,
                         const std::string &jes_tag, const std::string &jec_algo,
                         const std::string &jet_veto_map, const std::string &jet_veto_tag);
ROOT::RDF::RNode
JetPtCorrection_2022_v15_v3(ROOT::RDF::RNode df, const std::string &corrected_jet_pt,
                         const std::string &jet_pt, const std::string &jet_eta,
                         const std::string &jet_phi, const std::string &jet_area,
                         const std::string &jet_rawFactor, const std::string &jet_ID,
                         const std::string &jet_neEmEF, const std::string &jet_chEmEF,
                         const std::string &gen_jet_pt, const std::string &gen_jet_eta,
                         const std::string &gen_jet_phi, const std::string &rho,
                         bool reapplyJES,
                         const std::vector<std::string> &jes_shift_sources,
                         const int &jes_shift, const std::string &jer_shift,
                         const std::string &jec_file, const std::string &jer_tag,
                         const std::string &jes_tag, const std::string &jec_algo,
                         const std::string &jet_veto_map, const std::string &jet_veto_tag,
                         const bool &jet_horn_veto, const float &jet_horn_eta_min,
                         const float &jet_horn_eta_max, const float &jet_horn_veto_max_pt,
                         const bool &jet_horn_jer_genmatch_only,
                         const std::string &jer_region = "all",
                         bool jet_only_veto = false);
ROOT::RDF::RNode
JetPtCorrection_2022_GenMatch(ROOT::RDF::RNode df, const std::string &corrected_jet_pt,
                const std::string &jet_pt, const std::string &jet_eta,
                const std::string &jet_phi, const std::string &jet_area,
                const std::string &jet_rawFactor, const std::string &jet_ID,
                const std::string &gen_jet_pt, const std::string &gen_jet_eta,
                const std::string &gen_jet_phi, const std::string &rho,
                bool reapplyJES,
                const std::vector<std::string> &jes_shift_sources,
                const int &jes_shift, const std::string &jer_shift,
                const std::string &jec_file, const std::string &jer_tag,
                const std::string &jes_tag, const std::string &jec_algo, 
                const std::string &jet_veto_map, const std::string &jet_veto_tag);
ROOT::RDF::RNode
JetVetoMap_run3(ROOT::RDF::RNode df, const std::string &jetVetoMap,
                const std::string &jet_pt, const std::string &jet_eta,
                const std::string &jet_phi, const std::string &jet_area,
                const std::string &jet_rawFactor, const std::string &jet_ID,
                const std::string &jet_veto_map, const std::string &jet_veto_tag);
ROOT::RDF::RNode
JetPtCorrection_data_2022(ROOT::RDF::RNode df, const std::string &corrected_jet_pt,
                     const std::string &jet_pt, const std::string &jet_eta, const std::string &jet_phi, 
                     const std::string &jet_area,
                     const std::string &jet_rawFactor, //const std::string &rho,
                     const std::string &jec_file, const std::string &jes_tag,
                     const std::string &jec_algo, 
                     const std::string &jet_veto_map, const std::string &jet_veto_tag);
ROOT::RDF::RNode
JetPtCorrection_data_2022(ROOT::RDF::RNode df, const std::string &corrected_jet_pt,
                     const std::string &jet_pt, const std::string &jet_eta, const std::string &jet_phi,
                     const std::string &jet_area,
                     const std::string &jet_rawFactor, const std::string &jet_ID, //const std::string &rho,
                     const std::string &jet_neEmEF, const std::string &jet_chEmEF,
                     const std::string &jec_file, const std::string &jes_tag,
                     const std::string &jec_algo,
                     const std::string &jet_veto_map, const std::string &jet_veto_tag);
ROOT::RDF::RNode
JetPtCorrection_data(ROOT::RDF::RNode df, const std::string &corrected_jet_pt,
                     const std::string &jet_pt, const std::string &jet_eta,
                     const std::string &jet_area,
                     const std::string &jet_rawFactor, const std::string &rho,
                     const std::string &jec_file, const std::string &jes_tag,
                     const std::string &jec_algo);
ROOT::RDF::RNode CutRawID(ROOT::RDF::RNode df, const std::string &quantity,
                          const std::string &maskname,
                          const float &idThreshold);
ROOT::RDF::RNode AntiCutRawID(ROOT::RDF::RNode df, const std::string &quantity,
                              const std::string &maskname,
                              const float &idThreshold);
//// check the gen VBF filter for DY sample
ROOT::RDF::RNode VBFGenJetFilterFlag(
    ROOT::RDF::RNode df,
    //correctionManager::CorrectionManager &correctionManager,
    const std::string &outputname,
    const std::string &genjet_pt,
    const std::string &genjet_eta,
    const std::string &genjet_phi,
    const std::string &genjet_mass,
    const std::string &genpart_pdgid,
    const std::string &genpart_eta,
    const std::string &genpart_phi,
    const std::string &genpart_statusflags,
    const bool leadJetsNoLepMass);

///check the jet1 and jet2 matched gen jets
ROOT::RDF::RNode MatchedGenJetFloat(
    ROOT::RDF::RNode df,
    //correctionManager::CorrectionManager &correctionManager,
    const std::string &outputname,
    const std::string &jet_collection,
    const std::string &jet_genjetidx,
    const std::string &genjet_var,
    const int jet_pos);

ROOT::RDF::RNode NMatchedGenJetsJet1Jet2(
    ROOT::RDF::RNode df,
    //correctionManager::CorrectionManager &correctionManager,
    const std::string &outputname,
    const std::string &jet_collection,
    const std::string &jet_genjetidx,
    const std::string &genjet_pt);

} // end namespace jet
} // end namespace physicsobject

namespace quantities {
namespace jet {
ROOT::RDF::RNode NumberOfJets(ROOT::RDF::RNode df,
                              const std::string &outputname,
                              const std::string &jetcollection);
ROOT::RDF::RNode btagValue(ROOT::RDF::RNode df, const std::string &outputname,
                           const std::string &btagcolumn,
                           const std::string &jetcollection,
                           const int &position);
ROOT::RDF::RNode flavor(ROOT::RDF::RNode df, const std::string &outputname,
                        const std::string &flavorcolumn,
                        const std::string &jetcollection, const int &position);
} // end namespace jet
} // end namespace quantities
#endif /* GUARDJETS_H */
