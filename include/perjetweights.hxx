#include "checked_correction.hxx"
#include "perjet_payload.hxx"
#ifndef CROWN_PERJETWEIGHTS_HXX
#define CROWN_PERJETWEIGHTS_HXX
#include "ROOT/RDataFrame.hxx"
#include "ROOT/RVec.hxx"
#include "correction.h"
#include <cmath>
#include <stdexcept>
namespace basefunctions {
inline ROOT::RDF::RNode CollectionWeight(ROOT::RDF::RNode df,const std::string& out,const std::string& input){
 return df.Define(out,[](const ROOT::RVec<double>& weights){return weights.at(0);},{input});
}

inline const std::vector<std::string>& PerJetKeys() {
 static const std::vector<std::string> keys={"nominal","stat_rep00_up","stat_rep00_down","stat_rep01_up","stat_rep01_down","stat_rep02_up","stat_rep02_down","stat_rep03_up","stat_rep03_down","stat_rep04_up","stat_rep04_down","stat_rep05_up","stat_rep05_down","stat_rep06_up","stat_rep06_down","stat_rep07_up","stat_rep07_down","stat_rep08_up","stat_rep08_down","stat_rep09_up","stat_rep09_down","nonclosure_Top_up","nonclosure_Top_down","nonclosure_Zmm_up","nonclosure_Zmm_down"};
 return keys;
}

// Retained for legacy configs only.
inline ROOT::RDF::RNode PerJetEventWeights(ROOT::RDF::RNode df,
 const std::string& out,const std::string& collection,const std::string& pt,
 const std::string& eta,const std::string& gen,const std::string& vbf,
 const std::string& ptll,const std::string& filename,bool isdy,bool isw){
 auto cs=crown::loadPerJetPayload(filename);
 auto jw=cs->at("jet_weight"),dy=cs->at("dy_g"),w=cs->at("wjets_g");
 const auto &keys = PerJetKeys();
 return df.Define(out,[=](const ROOT::RVec<int>& indices,const ROOT::RVec<float>& p,
 const ROOT::RVec<float>& e,const ROOT::RVec<short>& g,bool isvbf,float ll){
 ROOT::RVec<double> result;result.reserve(keys.size());
 for(const auto& key:keys){double value=1.;
 for(int i:indices){
 if(!(p.at(i)>25.f) || !(std::abs(e.at(i))<4.7f))
 throw std::runtime_error("Perjet weights require analysis jets pt>25 and abs(eta)<4.7");
 value*=jw->evaluate({key,int(g.at(i)>=0),double(e.at(i)),double(p.at(i))});
 }
 if(isdy)value*=dy->evaluate({key,int(isvbf),double(indices.size()),double(ll)});
 else if(isw)value*=w->evaluate({key,double(indices.size())});
 if(!std::isfinite(value))throw std::runtime_error("Nonfinite perjet event weight");
 result.push_back(value);
 }return result;
 },{collection,pt,eta,gen,vbf,ptll});
}
// Plateau approximation. Below threshold there is no applicable trigger weight.
inline ROOT::RDF::RNode IsoMu24Approx(
    ROOT::RDF::RNode df, const std::string &out, const std::string &pt1,
    const std::string &pt2, const std::string &sf1, const std::string &sf2, float threshold) {
    return df.Define(out, [threshold](float a, float b, double x, double y) {
        if (a > threshold && b > threshold) return 1. - (1. - x) * (1. - y);
        if (a > threshold) return x;
        if (b > threshold) return y;
        return 1.;
    }, {pt1, pt2, sf1, sf2});
}

template <bool nominalOnly, typename Evaluate>
inline auto EvaluateFactors(Evaluate evaluate) {
    if constexpr (nominalOnly) {
        const double value = evaluate("nominal");
        if (!std::isfinite(value)) throw std::runtime_error("Nonfinite nominal jet factor");
        return value;
    } else {
        ROOT::RVec<double> result;
        result.reserve(PerJetKeys().size());
        for (const auto &key : PerJetKeys()) {
            const double value = evaluate(key);
            if (!std::isfinite(value)) throw std::runtime_error("Nonfinite jet factor: " + key);
            result.push_back(value);
        }
        return result;
    }
}

// Only the per-jet product follows JES/JER shifts.
template <bool nominalOnly = false>
inline ROOT::RDF::RNode JetFactors(
    ROOT::RDF::RNode df, const std::string &jetsOut, const std::string &collection,
    const std::string &pt, const std::string &eta, const std::string &gen,
    const std::string &filename) {
    auto jw = crown::loadPerJetPayload(filename)->at("jet_weight");
    return df.Define(jetsOut, [jw](const ROOT::RVec<int> &indices,
                         const ROOT::RVec<float> &p, const ROOT::RVec<float> &e,
                         const ROOT::RVec<short> &g) {
        return EvaluateFactors<nominalOnly>([&](const std::string &key) {
            double product = 1.;
            for (int i : indices) {
                product *= crown::evaluate(jw, {key, int(g.at(i) >= 0), double(e.at(i)), double(p.at(i))});
            }
            return product;
        });
    }, {collection, pt, eta, gen});
}

inline ROOT::RDF::RNode ProcessFactors(
    ROOT::RDF::RNode df, const std::string &dyOut, const std::string &wOut,
    const std::string &collection, const std::string &vbf,
    const std::string &ptll, const std::string &filename) {
    auto cs = crown::loadPerJetPayload(filename);
    auto dy = cs->at("dy_g"), w = cs->at("wjets_g");
    auto withDY = df.Define(dyOut, [dy](const ROOT::RVec<int> &indices, bool flag, float ll) {
        return EvaluateFactors<true>([&](const std::string &key) {
            return crown::evaluate(dy, {key, int(flag), double(indices.size()), double(ll)});
        });
    }, {collection, vbf, ptll});
    return withDY.Define(wOut, [w](const ROOT::RVec<int> &indices) {
        return EvaluateFactors<true>([&](const std::string &key) {
            return crown::evaluate(w, {key, double(indices.size())});
        });
    }, {collection});
}
}
#endif
