#pragma once
#include "ROOT/RDataFrame.hxx"
#include "correction.h"
#include <cmath>
#include <stdexcept>

namespace basefunctions {
inline ROOT::RDF::RNode CandidateJetMask(
    ROOT::RDF::RNode df, const std::string &out, const std::string &jetEta,
    const std::string &jetPhi, const std::string &muEta, const std::string &muPhi,
    const std::string &pair, double radius) {
    return df.Define(out, [radius](const ROOT::RVec<float> &je, const ROOT::RVec<float> &jp,
                                  const ROOT::RVec<float> &me, const ROOT::RVec<float> &mp,
                                  const ROOT::RVec<int> &indices) {
        ROOT::RVec<int> keep(je.size(), 1);
        for (int m : indices) {
            if (m < 0) continue; // No valid pair, rejected by the dimuon filter.
            for (size_t i = 0; i < je.size(); ++i) {
                double dphi = std::remainder(double(jp.at(i)) - mp.at(m), 2 * std::acos(-1.));
                if (std::hypot(double(je[i]) - me.at(m), dphi) <= radius) keep[i] = 0;
            }
        }
        return keep;
    }, {jetEta, jetPhi, muEta, muPhi, pair});
}

inline ROOT::RDF::RNode MuonSplitSF(
    ROOT::RDF::RNode df, const std::string &out, const std::string &pt,
    const std::string &eta, const std::string &file, const std::string &low,
    const std::string &high, float split, const std::string &variation) {
    auto corrections = correction::CorrectionSet::from_file(file);
    auto tight = corrections->at(low), loose = corrections->at(high);
    return df.Define(out, [=](float p, float e) {
        const auto &sf = p < split ? tight : loose;
        const double result = sf->evaluate({std::abs(double(e)), double(p), variation});
        if (!std::isfinite(result)) throw std::runtime_error("Invalid muon SF");
        return result;
    }, {pt, eta});
}

inline ROOT::RDF::RNode AnalysisJetPt(ROOT::RDF::RNode df, const std::string &out,
                                   const std::string &pt, float threshold, bool strict) {
    return df.Define(out, [threshold, strict](const ROOT::RVec<float> &p) {
        return strict ? p > threshold : p >= threshold;
    }, {pt});
}
}
