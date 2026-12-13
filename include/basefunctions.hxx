#ifndef GUARDBASEFUCTIONS_H
#define GUARDBASEFUCTIONS_H

#include "../include/defaults.hxx"
#include "ROOT/RDFHelpers.hxx"
#include "ROOT/RDataFrame.hxx"
#include "ROOT/RVec.hxx"
#include "utility/Logger.hxx"
#include "utility/RooFunctorThreadsafe.hxx"
#include "utility/utility.hxx"
#include <nlohmann/json.hpp>
#include <cmath>
#include "perjetweights.hxx"
#include "vbf_selection.hxx"
#include <Math/Vector4D.h>

enum Channel { MT = 0, ET = 1, TT = 2, EM = 3 };

namespace basefunctions {
inline ROOT::RDF::RNode LooseVHttHMuonMask(ROOT::RDF::RNode df,const std::string& out,
 const std::string& pt,const std::string& eta,const std::string& global,
 const std::string& tracker,const std::string& medium,const std::string& mini,
 float minpt,float maxeta,float maxiso){
 return df.Define(out,[=](const ROOT::RVec<float>& p,const ROOT::RVec<float>& e,
 const ROOT::RVec<Bool_t>& g,const ROOT::RVec<Bool_t>& t,const ROOT::RVec<Bool_t>& m,
 const ROOT::RVec<float>& iso){ROOT::RVec<int> mask(p.size(),0);
 for(size_t i=0;i<p.size();++i) mask[i]=p[i]>minpt && std::abs(e.at(i))<maxeta &&
 (g.at(i)||t.at(i)) && m.at(i) && iso.at(i)<maxiso;
 return mask;},{pt,eta,global,tracker,medium,mini});
}
inline ROOT::RDF::RNode LooseVHttHElectronMask(ROOT::RDF::RNode df,const std::string& out,
 const std::string& pt,const std::string& eta,const std::string& mini,
 float minpt,float maxeta,float maxiso){
 return df.Define(out,[=](const ROOT::RVec<float>& p,const ROOT::RVec<float>& e,
 const ROOT::RVec<float>& iso){ROOT::RVec<int> mask(p.size(),0);
 for(size_t i=0;i<p.size();++i) mask[i]=p[i]>minpt && std::abs(e.at(i))<maxeta && iso.at(i)<maxiso;
 return mask;},{pt,eta,mini});
}

inline ROOT::RDF::RNode FSRNewIso(ROOT::RDF::RNode df,const std::string& out,
 const std::string& rawpt,const std::string& iso,const std::string& finalpt,
 const std::string& eta,const std::string& phi,const std::string& idx,
 const std::string& ppt,const std::string& pe,const std::string& pf,
 const std::string& pi,const std::string& pd) {
 return df.Define(out,[](const ROOT::RVec<float>& raw,const ROOT::RVec<float>& old,
 const ROOT::RVec<float>& pt,const ROOT::RVec<float>& e,const ROOT::RVec<float>& f,
 const ROOT::RVec<Short_t>& ids,const ROOT::RVec<float>& p,
 const ROOT::RVec<float>& ep,const ROOT::RVec<float>& fp,
 const ROOT::RVec<float>& isolation,const ROOT::RVec<float>& distance) {
 ROOT::RVec<float> result(raw.size());
 for(size_t i=0;i<raw.size();++i){
   float subtract=0; int j=ids.at(i);
   if(j>=0 && size_t(j)<p.size() && isolation.at(j)<1.8f && distance.at(j)<0.012f){
     double dp=std::remainder(double(f.at(i)-fp.at(j)),2*std::acos(-1.));
     double de=e.at(i)-ep.at(j);
     if(de*de+dp*dp<0.16) subtract=p.at(j);
   }
   result[i]=pt.at(i)>0 ? (old.at(i)*raw.at(i)-subtract)/pt.at(i) : 999.f;
 } return result;
 },{rawpt,iso,finalpt,eta,phi,idx,ppt,pe,pf,pi,pd});
}
inline ROOT::RDF::RNode VHttHMuonMask(ROOT::RDF::RNode df,const std::string& out,
 const std::string& pt,const std::string& eta,const std::string& global,
 const std::string& tracker,const std::string& medium,const std::string& dz,
 const std::string& dxy,const std::string& sip,const std::string& mini){
 return df.Define(out,[](const ROOT::RVec<float>& p,const ROOT::RVec<float>& e,
 const ROOT::RVec<Bool_t>& g,const ROOT::RVec<Bool_t>& t,const ROOT::RVec<Bool_t>& m,
 const ROOT::RVec<float>& z,const ROOT::RVec<float>& x,const ROOT::RVec<float>& s,
 const ROOT::RVec<float>& iso){ROOT::RVec<int> mask(p.size(),0);
 for(size_t i=0;i<p.size();++i) mask[i]=p[i]>20 && std::abs(e.at(i))<2.4 && g.at(i) && t.at(i) && m.at(i) && std::abs(z.at(i))<.1 && std::abs(x.at(i))<.05 && std::abs(s.at(i))<8 && iso.at(i)<.4;
 return mask;},{pt,eta,global,tracker,medium,dz,dxy,sip,mini});
}
inline ROOT::RDF::RNode ExtraVHttHMuons(ROOT::RDF::RNode df,const std::string& out,
 const std::string& mask,const std::string& pair){
 return df.Define(out,[](const ROOT::RVec<int>& m,const ROOT::RVec<int>& p){
 int n=0;for(size_t i=0;i<m.size();++i) if(m[i] && std::find(p.begin(),p.end(),int(i))==p.end()) ++n;
 return n;},{mask,pair});
}

// Additional low-pT requirements; medium ID and loose isolation remain upstream.
inline ROOT::RDF::RNode LowPtMuonTightMask(ROOT::RDF::RNode df,
 const std::string &out, const std::string &pt, const std::string &iso,
 const std::string &tight, float split_pt, float tight_iso) {
 return df.Define(out, [split_pt, tight_iso](const ROOT::RVec<float> &p,
                         const ROOT::RVec<Bool_t> &id,
                         const ROOT::RVec<float> &isolation) {
   ROOT::RVec<int> mask(p.size(), 0);
   for (std::size_t i=0; i<p.size(); ++i) {
     mask[i] = std::isfinite(p.at(i)) &&
       (p.at(i) >= split_pt || (id.at(i) && isolation.at(i) < tight_iso));
   }
   return mask;
 }, {pt, tight, iso});
}

// Preserve original LHE members; missing branches become empty vectors.
inline ROOT::RDF::RNode StoreTheoryWeights(ROOT::RDF::RNode df,
 const std::string &out, const std::string &source) {
 const auto columns = df.GetColumnNames();
 if (std::find(columns.begin(), columns.end(), source) == columns.end())
   return df.Define(out, []() { return ROOT::RVec<float>{}; });
 return df.Define(out, [](const ROOT::RVec<float> &w) { return w; }, {source});
}

inline ROOT::RDF::RNode TriggerPassCount(ROOT::RDF::RNode df,
 const std::string &out, const std::string &first, const std::string &second) {
 return df.Define(out, [](bool a, bool b) { return int(a || b); }, {first, second});
}


// Preserve the original NanoAOD index in the final candidate order.
inline ROOT::RDF::RNode CollectionIndex(ROOT::RDF::RNode df,
                                      const std::string &outputname,
                                      const std::string &collection,
                                      int position) {
    return df.Define(outputname,
                     [position](const ROOT::RVec<int> &indices) {
                         return indices.at(position, -1);
                     }, {collection});
}

// vh extension
/// Require events with its quantity to be "?" to the threshold
/// "?" can be set to any comparison ">", "<=", "==" etc.
///
/// \param df The input dataframe
/// \param quantity The quantity to cut on
/// \param threshold The threshold to cut with [int float double]
/// \param filtername The name of the filter, used in the Dataframe report
///
/// \returns a filtered dataframe
inline ROOT::RDF::RNode FilterThreshold(ROOT::RDF::RNode df,
                                           const std::string &quantity,
                                           const double threshold, const std::string relation,
                                           const std::string &filtername) {
    return df.Filter( quantity + " " + relation + " " + std::to_string(threshold), filtername);
}

/**
 * @brief Function to filter events based on their run and luminosity block
 * values
 *
 * @param df the dataframe to filter
 * @param json_path the path to the golden json file containing all valid
 runs
 * ans luminosity blocks
 * @param run th column containing the run value
 * @param luminosity the column containing the luminosity block value
 * @param filtername the name of the filter
 * @return a filtered dataframe
 */
inline ROOT::RDF::RNode JSONFilter(ROOT::RDF::RNode df,
                                   const std::string &json_path,
                                   const std::string &run,
                                   const std::string &luminosity,
                                   const std::string &filtername) {
    std::ifstream i(json_path);
    nlohmann::json golden_json;
    i >> golden_json;
    auto jsonFilterlambda = [golden_json](UInt_t run, UInt_t luminosity) {
        bool matched = false;
        // check if the run exists
        if (golden_json.find(std::to_string(run)) != golden_json.end()) {
            // now loop over all luminosity blocks and check if the event is
            // valid
            for (auto &luminosityrange : golden_json[std::to_string(run)]) {
                if (luminosity >= luminosityrange[0] &&
                    luminosity <= luminosityrange[1]) {
                    matched = true;
                    break;
                }
            }
            if (!matched) {
                Logger::get("JSONFilter")
                    ->debug("Run {} / luminosity {} not in json file", run,
                            luminosity);
            }
        }
        return matched;
    };
    return df.Filter(jsonFilterlambda, {run, luminosity}, filtername);
}

/// Function to add an input quantity under a different name
///
/// \param df the dataframe to add the quantity to
/// \param inputname name of the existing column
/// \param outputname name of the new column
///
/// \returns a dataframe with the new column

template <typename T>
inline ROOT::RDF::RNode rename(ROOT::RDF::RNode df,
                               const std::string &inputname,
                               const std::string &outputname) {
    return df.Define(outputname, [](const T &q) { return q; }, {inputname});
}

/// Function to writeout a variable from a particle. The particle
/// is identified via the index stored in the input vector
///
/// \param df the dataframe to add the quantity to
/// \param outputname name of the new column containing the variable value
/// \param position index of the position in the input vector
/// \param vecname name of the column containing the input vector
/// \param column name of the column containing the variable values
///
/// \returns a dataframe with the new column

template <typename T>
ROOT::RDF::RNode getvar(ROOT::RDF::RNode df, const std::string &outputname,
                        const int &position, const std::string &vecname,
                        const std::string &column) {
    return df.Define(
        outputname,
        [position](const ROOT::RVec<int> &vec, const ROOT::RVec<T> &col) {
            T out = default_value<T>();

            try {
                const int index = vec.at(position);
                out = col.at(index, default_value<T>());
            } catch (const std::out_of_range &e) {
                Logger::get("getvar")->debug(
                    "Index not found, retuning dummy value !");
            }

            return out;
        },
        {vecname, column});
}

///
//template <typename T>
//ROOT::RDF::RNode getvar_try(ROOT::RDF::RNode df, const std::string &outputname,
//                        const std::string &vecname,
//                        const std::string &column) {
//    return df.Define(
//        outputname,
//        [](const int &pos, const ROOT::RVec<T> &col) {
//            T out = default_value<T>();
//
//            try {
//                const int index = pos;
//                out = col.at(index, default_value<T>());
//            } catch (const std::out_of_range &e) {
//                Logger::get("getvar")->debug(
//                    "Index not found, retuning dummy value !");
//            }
//
//            return out;
//        },
//        {vecname, column});
//}

/// Function to writeout a variable from a RVec index to a NanoAOD column.
///
/// \param df the dataframe to add the quantity to
/// \param outputname name of the new column containing the variable value
/// \param position index of the position in the input vector
/// \param column name of the column containing the variable values
///
/// \returns a dataframe with the new column

template <typename T>
ROOT::RDF::RNode getvar(ROOT::RDF::RNode df, const std::string &outputname,
                        const std::string &position,
                        const std::string &column) {
    return df.Define(outputname,
                     [](const int &pos, const ROOT::RVec<T> &col) {
                         return col.at(pos, default_value<T>());
                     },
                     {position, column});
}

/// Function to add a new quantity with a defined value
///
/// \param df the dataframe to add the quantity to
/// \param outputname name of the new column
/// \param value the value to be added
///
/// \returns a dataframe with the new column

template <typename T>
inline ROOT::RDF::RNode DefineQuantity(ROOT::RDF::RNode df,
                                       const std::string &outputname,
                                       T const &value) {
    return df.Define(outputname, [value]() { return value; }, {});
}
/// This function filters events, where neither of the input flags is true.
/// This is used to filter events which do not pass an underlying requirement in
/// any systematic variation.
///
/// \param df The input dataframe
/// \param filtername The name of the filter, used in the Dataframe report
/// \param flags Parameter pack of column names that contain the considered
/// flags of type bool
///
/// \returns a filtered dataframe
template <class... Flags>
inline ROOT::RDF::RNode FilterFlagsAny(ROOT::RDF::RNode df,
                                       const std::string &filtername,
                                       const Flags &...flags) {
    std::vector<std::string> FlagList;
    utility::appendParameterPackToVector(FlagList, flags...);
    const auto nFlags = sizeof...(Flags);
    using namespace ROOT::VecOps;
    return df.Filter(
        utility::PassAsVec<nFlags, bool>(
            [](const ROOT::RVec<bool> &flags) { return Any(flags); }),
        FlagList, filtername);
}

inline ROOT::RDF::RNode VBFJetCutFlag(
    ROOT::RDF::RNode df,
    const std::string &output,
    const std::string &njets,
    const std::string &good_jet_collection,
    const std::string &jet_pt,
    const std::string &jet_eta,
    const std::string &jet_phi,
    const std::string &jet_mass,
    const int &min_njets,
    const float &min_jet1_pt,
    const float &min_jet2_pt,
    const float &min_dijet_mass,
    const float &min_dijet_eta) {
    return df.Define(
        output,
        [min_njets, min_jet1_pt, min_jet2_pt, min_dijet_mass, min_dijet_eta](
            const int &njet, const ROOT::RVec<int> &good_jets,
            const ROOT::RVec<float> &pts, const ROOT::RVec<float> &etas,
            const ROOT::RVec<float> &phis, const ROOT::RVec<float> &masses) {
            if (njet < min_njets || good_jets.size() < 2) {
                return false;
            }

            const int j1 = good_jets.at(0);
            const int j2 = good_jets.at(1);
            if (j1 < 0 || j2 < 0 || j1 >= static_cast<int>(pts.size()) ||
                j2 >= static_cast<int>(pts.size()) ||
                j1 >= static_cast<int>(etas.size()) ||
                j2 >= static_cast<int>(etas.size()) ||
                j1 >= static_cast<int>(phis.size()) ||
                j2 >= static_cast<int>(phis.size()) ||
                j1 >= static_cast<int>(masses.size()) ||
                j2 >= static_cast<int>(masses.size())) {
                return false;
            }

            if (pts.at(j1) <= min_jet1_pt || pts.at(j2) <= min_jet2_pt) {
                return false;
            }

            ROOT::Math::PtEtaPhiMVector jet1(
                pts.at(j1), etas.at(j1), phis.at(j1), masses.at(j1));
            ROOT::Math::PtEtaPhiMVector jet2(
                pts.at(j2), etas.at(j2), phis.at(j2), masses.at(j2));
            const auto mjj = (jet1 + jet2).mass();
            const auto detajj = std::abs(etas.at(j1) - etas.at(j2));

            return mjj > min_dijet_mass && detajj > min_dijet_eta;
        },
        {njets, good_jet_collection, jet_pt, jet_eta, jet_phi, jet_mass});
}


/// This function defines a flag being true if either of the input flags is
/// true.
///
/// \param df The input dataframe
/// \param outputflag The name of the new column
/// \param flags Parameter pack of column names that contain the considered
/// flags of type bool
///
/// \returns a dataframe containing the new column
template <class... Flags>
inline ROOT::RDF::RNode CombineFlagsAny(ROOT::RDF::RNode df,
                                        const std::string &outputflag,
                                        const Flags &...flags) {
    std::vector<std::string> FlagList;
    utility::appendParameterPackToVector(FlagList, flags...);
    const auto nFlags = sizeof...(Flags);
    using namespace ROOT::VecOps;
    return df.Define(
        outputflag,
        utility::PassAsVec<nFlags, bool>(
            [](const ROOT::RVec<bool> &flags) { return Any(flags); }),
        FlagList);
}

/// Function to apply a selection on an integer quantity.
/// Returns true if the value is smaller than the given cut value
///
/// \param df The input dataframe
/// \param quantity The quantity the selection refers to
/// \param selection The values of the quantity that are accepted
/// \param filtername The name of the filter, used in the Dataframe report
///
/// \returns a filtered dataframe
template <typename T>
inline ROOT::RDF::RNode FilterIntSelection(ROOT::RDF::RNode df,
                                           const std::string &quantity,
                                           const std::vector<T> &selection,
                                           const std::string &filtername) {
    return df.Filter(
        [selection](const T probe) {
            return std::find(selection.begin(), selection.end(), probe) !=
                   selection.end();
        },
        {quantity}, filtername);
}

/// Function to evaluate a `RooWorkspace` function and put the output into a new
/// dataframe column
///
/// \param[in] df The dataframe, where the new column should be added
/// \param[in] outputname name of the new column
/// \param[in] function A `RooFunctor` pointer, which has to be loaded from a
/// Roo Workspace \param[in] inputs a paramter pack containing all column names
/// needed to be able to evaluate the workspace function
///
/// \returns a dataframe with the newly defined output column
template <class... Inputs>
inline ROOT::RDF::RNode
evaluateWorkspaceFunction(ROOT::RDF::RNode df, const std::string &outputname,
                          const std::shared_ptr<RooFunctorThreadsafe> &function,
                          const Inputs &...inputs) {
    Logger::get("evaluateWorkspaceFunction")
        ->debug("Starting evaluation for {}", outputname);
    auto getValue = [function](const ROOT::RVec<float> &values) {
        Logger::get("evaluateWorkspaceFunction")
            ->debug("Type: {} ", typeid(function).name());
        std::vector<double> argvalues(values.begin(), values.end());
        auto result = function->eval(argvalues.data());
        Logger::get("evaluateWorkspaceFunction")->debug("result {}", result);
        return result;
    };
    std::vector<std::string> InputList;
    utility::appendParameterPackToVector(InputList, inputs...);
    const auto nInputs = sizeof...(Inputs);
    Logger::get("evaluateWorkspaceFunction")->debug("nInputs: {} ", nInputs);
    auto df1 = df.Define(
        outputname, utility::PassAsVec<nInputs, float>(getValue), InputList);
    // change back to ROOT::RDF as soon as fix is available
    return df1;
}
/// Helper function to recursively define columns for each entry of a vector
/// quantity
///
/// \param df Input dataframe
/// \param name name of the vector quantity
/// \param names vector of names for the new columns
/// \param idx index of the current recursion loop, should not be set outside
/// this function
///
/// \returns a lambda function to be used in RDF Define
template <typename T>
inline ROOT::RDF::RNode
UnrollVectorQuantity(ROOT::RDF::RNode df, const std::string &name,
                     const std::vector<std::string> &names,
                     const size_t &idx = 0) {
    if (idx >= names.size()) {
        return df;
    }
    auto df1 = df.Define(
        names.at(idx),
        [idx](const std::vector<T> &quantities) { return quantities.at(idx); },
        {name});
    return UnrollVectorQuantity<T>(df1, name, names, idx + 1);
}
/// Function to apply a maximal filter requirement to a quantity.
/// Returns true if the value is smaller than the given cut value
///
/// \param cut The cut value of the filter
///
/// \returns a lambda function to be used in RDF Define
inline auto FilterMax(const float &cut) {
    return [cut](const ROOT::RVec<float> &values) {
        ROOT::RVec<int> mask = values < cut;
        return mask;
    };
}

/// Function to apply a maximal filter requirement to an integer quantity.
/// Returns true if the value is smaller than the given cut value
///
/// \param cut The cut value of the filter
///
/// \returns a lambda function to be used in RDF Define
inline auto FilterMaxInt(const int &cut) {
    return [cut](const ROOT::RVec<int> &values) {
        ROOT::RVec<int> mask = values < cut;
        return mask;
    };
}

/// Function to apply a maximal filter requirement to a quantity.
/// Returns true if the absolute value is smaller than the given cut value
///
/// \param cut The cut value of the filter
///
/// \returns a lambda function to be used in RDF Define
inline auto FilterAbsMax(const float &cut) {
    return [cut](const ROOT::RVec<float> &values) {
        ROOT::RVec<int> mask = abs(values) < cut;
        return mask;
    };
}

/// Function to apply a minimal filter requirement to a quantity.
/// Returns true if the value is larger than the given cut value
///
/// \param cut The cut value of the filter
///
/// \returns a lambda function to be used in RDF Define
inline auto FilterMin(const float &cut) {
    // As in ROOT, for min we use >=
    return [cut](const ROOT::RVec<float> &values) {
        ROOT::RVec<int> mask = values >= cut;
        return mask;
    };
}

/// Function to apply a minimal filter requirement to an integer quantity.
/// Returns true if the value is larger than the given cut value
///
/// \param cut The cut value of the filter
///
/// \returns a lambda function to be used in RDF Define
inline auto FilterMinInt(const int &cut) {
    // As in ROOT, for min we use >=
    return [cut](const ROOT::RVec<int> &values) {
        ROOT::RVec<int> mask = values >= cut;
        return mask;
    };
}

/// Function to apply a minimal filter requirement to a quantity.
/// Returns true if the absolute value is larger than the given cut value
///
/// \param cut The cut value of the filter
///
/// \returns a lambda function to be used in RDF Define
inline auto FilterAbsMin(const float &cut) {
    return [cut](const ROOT::RVec<float> &values) {
        ROOT::RVec<int> mask = abs(values) >= cut;
        return mask;
    };
}

/// Function to apply an exact filter requirement to an integer quantity.
/// Returns true if the value is equal to the given value
///
/// \param cut The value of the filter
///
/// \returns a lambda function to be used in RDF Define
inline auto FilterEqualInt(const int &cut) {
    return [cut](const ROOT::RVec<int> &values) {
        ROOT::RVec<int> mask = values == cut;
        return mask;
    };
}

/// Function to combine two RVec Masks by multiplying the two RVec elementwise
///
/// \param mask_1 The first mask
/// \param mask_2 The second mask
///
/// \returns a lambda function which returns the multiplication of the two masks
inline auto MultiplyTwoMasks() {
    return [](const ROOT::RVec<Int_t> &mask_1,
              const ROOT::RVec<Int_t> &mask_2) { return mask_1 * mask_2; };
}

/// Function to filter the Tau ID in NanoAOD. The disciminator output is stored
/// as a bitmask. In order to filter based on a given WP, a bitwise comparison
/// between the given ID and the filtered index is performed. Return true if the
/// working point is passed by a tau.
///
/// \param index The bitmask index to be used for comparison
///
/// \returns a lambda function to be used in RDF Define
inline auto FilterID(const int &index) {
    return [index](const ROOT::RVec<UChar_t> &IDs) {
        ROOT::RVec<int> mask;
        for (auto const ID : IDs) {
            if (index > 0)
                mask.push_back(std::min(1, int(ID & 1 << (index - 1))));
            else
                mask.push_back(int(1));
        }
        return mask;
    };
}
/// Function to filter the Jet ID in NanoAOD. The Jet ID has 3 possible values
/// (for UL): 0==fail tight ID and fail tightLepVeto, 2==pass tight ID and fail
/// tightLepVeto, 6==pass tight ID and pass tightLepVeto
///
/// \param index The bitmask index to be used for comparison
///
/// \returns a lambda function to be used in RDF Define
inline auto FilterJetID(const int &index) {
    return [index](const ROOT::RVec<Int_t> &IDs) {
        ROOT::RVec<int> mask = IDs >= index;
        Logger::get("FilterJetID")->debug("IDs: {}", IDs);
        Logger::get("FilterJetID")->debug("Filtered mask: {}", mask);
        return mask;
    };
}
inline auto FilterJetID(const UChar_t &index) {
    return [index](const ROOT::RVec<UChar_t> &IDs) {
        ROOT::RVec<int> mask = IDs >= index;
        Logger::get("FilterJetID")->debug("IDs: {}", IDs);
        Logger::get("FilterJetID")->debug("Filtered mask: {}", mask);
        return mask;
    };
}
/// Function to filter the Jet pileup ID in NanoAOD. This ID is applied on jets
/// below a given pt threshold. The jet pileup ID has 4 possible values:
/// 0==fail, 4==pass loose, 6==pass loose and medium, 7==pass loose, medium and
/// tight
///
/// \param PUindex The index to be used for comparison
/// \param PUptcut The pt threshold to be used for comparison
///
/// \returns a lambda function to be used in RDF Define
inline auto FilterJetPUID(const int &PUindex, const float &PUptcut) {
    return [PUindex, PUptcut](const ROOT::RVec<Int_t> &PUIDs,
                              const ROOT::RVec<float> &jet_pts) {
        ROOT::RVec<int> tmp_mask1 = PUIDs >= PUindex;
        ROOT::RVec<int> tmp_mask2 = jet_pts >= PUptcut;
        ROOT::RVec<int> mask = (tmp_mask1 + tmp_mask2) > 0;
        Logger::get("FilterJetPUID")->debug("PUIDs: {}", PUIDs);
        Logger::get("FilterJetPUID")->debug("PUID mask: {}", tmp_mask1);
        Logger::get("FilterJetPUID")->debug("jpts: {}", jet_pts);
        Logger::get("FilterJetPUID")->debug("jetpt mask: {}", tmp_mask2);
        Logger::get("FilterJetPUID")->debug("PUID_final mask: {}", mask);
        return mask;
    };
}
} // namespace basefunctions

#endif /* GUARDBASEFUNCTIONS_H */
