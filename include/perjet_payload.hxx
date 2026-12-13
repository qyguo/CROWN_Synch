#pragma once

#include "correction.h"
#include <nlohmann/json.hpp>
#include <zlib.h>
#include <map>
#include <memory>
#include <mutex>
#include <stdexcept>
#include <string>

namespace crown {
// correctionlib 2.2.2 reads MultiBinning coordinates as doubles, even when
// the input schema declares njet as int. Keep integer category keys intact.
inline std::shared_ptr<const correction::CorrectionSet>
loadPerJetPayload(const std::string &path) {
    static std::mutex mutex;
    static std::map<std::string, std::shared_ptr<const correction::CorrectionSet>> cache;
    std::lock_guard<std::mutex> lock(mutex);
    const auto found = cache.find(path);
    if (found != cache.end()) return found->second;

    // gzread also handles uncompressed JSON.
    std::unique_ptr<gzFile_s, decltype(&gzclose)> file(gzopen(path.c_str(), "rb"), gzclose);
    if (!file) throw std::runtime_error("Cannot open per-jet payload " + path);
    std::string text;
    char buffer[32768];
    int n;
    while ((n = gzread(file.get(), buffer, sizeof(buffer))) > 0)
        text.append(buffer, n);
    const int status = gzclose(file.release());
    if (n < 0 || status != Z_OK)
        throw std::runtime_error("Failed reading per-jet payload " + path);

    auto schema = nlohmann::json::parse(text);
    for (auto &corr : schema.at("corrections")) {
        if (corr.at("name") != "dy_g" && corr.at("name") != "wjets_g") continue;
        for (auto &input : corr.at("inputs")) {
            if (input.at("name") == "njet" && input.at("type") == "int")
                input["type"] = "real";
        }
    }
    std::shared_ptr<const correction::CorrectionSet> set =
        correction::CorrectionSet::from_string(schema.dump().c_str());
    cache.emplace(path, set);
    return set;
}
} // namespace crown
