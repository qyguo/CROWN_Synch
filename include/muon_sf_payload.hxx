#pragma once
#include "correction.h"
#include <nlohmann/json.hpp>
#include <zlib.h>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>

namespace crown {
// Older correctionlib parsers require numeric bin edges. The replacement
// exceeds every finite float pT accepted by MuonSplitSF.
inline void normalizeMuonEdges(nlohmann::json &node) {
    if (node.is_object() && node.contains("edges") &&
        (node.value("nodetype", "") == "binning" ||
         node.value("nodetype", "") == "multibinning")) {
        auto fix = [](nlohmann::json &axis) {
            if (axis.is_array() && !axis.empty() && axis.back() == "inf")
                axis.back() = std::numeric_limits<double>::max();
        };
        auto &edges = node.at("edges");
        if (node.at("nodetype") == "binning") fix(edges);
        else for (auto &axis : edges) fix(axis);
    }
    if (node.is_structured())
        for (auto &child : node) normalizeMuonEdges(child);
}

inline std::unique_ptr<correction::CorrectionSet>
loadLegacyMuonSF(const std::string &path) {
    std::unique_ptr<gzFile_s, decltype(&gzclose)> file(gzopen(path.c_str(), "rb"), gzclose);
    if (!file) throw std::runtime_error("Cannot open " + path);
    std::string text;
    char buf[32768];
    int n;
    while ((n = gzread(file.get(), buf, sizeof(buf))) > 0) text.append(buf, n);
    if (n < 0) throw std::runtime_error("Cannot read " + path);
    auto schema = nlohmann::json::parse(text);
    normalizeMuonEdges(schema);
    return correction::CorrectionSet::from_string(schema.dump().c_str());
}
inline std::unique_ptr<correction::CorrectionSet>
loadMuonSF(const std::string &path) {
    try {
        return correction::CorrectionSet::from_file(path);
    } catch (const std::runtime_error &err) {
        if (std::string(err.what()).find("Invalid edges array type") == std::string::npos)
            throw;
    }
    return loadLegacyMuonSF(path);
}
} // namespace crown
