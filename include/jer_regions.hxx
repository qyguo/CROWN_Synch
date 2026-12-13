#pragma once
#include <cmath>
#include <string>
namespace jet {
inline std::string jerRegion(float eta, float jecPt) {
    const float a = std::abs(eta);
    if (a < 1.93f) return "barrel";
    if (a < 2.5f) return "endcap1";
    if (a < 3.f) return jecPt >= 50.f ? "endcap2highpt" : "endcap2lowpt";
    return jecPt >= 50.f ? "forwardhighpt" : "forwardlowpt";
}
}
