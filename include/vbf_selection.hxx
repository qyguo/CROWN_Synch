#include "checked_correction.hxx"
#pragma once
#include "ROOT/RDataFrame.hxx"
#include <Math/Vector4D.h>
#include "correction.h"
#include "muon_sf_payload.hxx"
#include <cmath>
#include <stdexcept>

namespace basefunctions {
// Select the OS pair with the largest scalar pT sum before applying the
// mass window. The leading positive and negative muons maximize that sum.
inline ROOT::RDF::RNode HighestPtOSPair(
    ROOT::RDF::RNode df, const std::string &out, const std::string &pt,
    const std::string &eta, const std::string &phi, const std::string &mass,
    const std::string &charge, const std::string &indices, double low, double high) {
    return df.Define(out, [low, high](const ROOT::RVec<float> &p, const ROOT::RVec<float> &e,
                       const ROOT::RVec<float> &f, const ROOT::RVec<float> &m,
                       const ROOT::RVec<int> &q, const ROOT::RVec<int> &good) {
        int pos = -1, neg = -1;
        for (int i : good) {
            if (q.at(i) == 1 && (pos < 0 || p.at(i) > p.at(pos))) pos = i;
            if (q.at(i) == -1 && (neg < 0 || p.at(i) > p.at(neg))) neg = i;
        }
        ROOT::RVec<int> pair{-1, -1};
        if (pos < 0 || neg < 0) return pair;
        auto p4 = [&](int i) {
            return ROOT::Math::PtEtaPhiMVector(p.at(i), e.at(i), f.at(i), m.at(i));
        };
        const double mm = (p4(pos) + p4(neg)).M();
        if (mm >= low && mm <= high) {
            pair = {pos, neg};
            if (p.at(neg) > p.at(pos)) std::swap(pair[0], pair[1]);
        }
        return pair;
    }, {pt, eta, phi, mass, charge, indices});
}

inline ROOT::RDF::RNode VBFWithVetoes(
    ROOT::RDF::RNode df, const std::string &out, const std::string &leading,
    const std::string &loose, const std::string &medium, const std::string &extraMu,
    const std::string &extraEle, int maxLoose, int maxMedium) {
    return df.Define(out, [=](bool pass, int nl, int nm, int mu, int ele) {
        return pass && nl <= maxLoose && nm <= maxMedium && mu == 0 && ele == 0;
    }, {leading, loose, medium, extraMu, extraEle});
}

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
    const std::string &high, float split, const std::string &variation, float plateau = -1.f) {
    auto corrections = crown::loadMuonSF(file);
    auto tight = corrections->at(low), loose = corrections->at(high);
    return df.Define(out, [=](float p, float e) {
        if (plateau >= 0 && (!(p > plateau) || !(std::abs(e) < 2.4))) return 1.;
        const auto &sf = p < split ? tight : loose;
        const double result = crown::evaluate(sf, {std::abs(double(e)), double(p), variation});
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

namespace basefunctions {
template <typename T>
inline ROOT::RDF::RNode SelectedJetValues(ROOT::RDF::RNode df, const std::string &out,
        const std::string &indices, const std::string &values) {
    return df.Define(out, [](const ROOT::RVec<int> &idx, const ROOT::RVec<T> &v) {
        ROOT::RVec<T> selected;
        selected.reserve(idx.size());
        for (int i : idx) selected.push_back(v.at(i));
        return selected;
    }, {indices, values});
}

inline ROOT::RDF::RNode SelectedGenMatch(ROOT::RDF::RNode df, const std::string &out,
        const std::string &indices, const std::string &gen) {
    return df.Define(out, [](const ROOT::RVec<int> &idx, const ROOT::RVec<short> &v) {
        ROOT::RVec<unsigned char> selected;
        selected.reserve(idx.size());
        for (int i : idx) selected.push_back(v.at(i) >= 0);
        return selected;
    }, {indices, gen});
}
}
