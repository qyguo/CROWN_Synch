#pragma once
#include "correction.h"
#include <cmath>
#include <limits>
#include <sstream>
#include <stdexcept>

// Match lossless numeric representations to the payload schema. Never
// truncate a continuous coordinate or replace a failed weight with unity.
namespace crown {
inline double evaluate(const correction::Correction::Ref &corr,
                       std::vector<correction::Variable::Type> args) {
    using Kind = correction::Variable::VarType;
    const auto &inputs = corr->inputs();
    try {
        if (args.size() != inputs.size()) throw std::invalid_argument("wrong input count");
        for (size_t i = 0; i < args.size(); ++i) {
            auto &arg = args[i];
            if (inputs[i].type() == Kind::real && arg.index() == 0)
                arg = double(std::get<0>(arg));
            if (inputs[i].type() == Kind::integer && std::holds_alternative<double>(arg)) {
                const double x = std::get<double>(arg);
                if (!std::isfinite(x) || x != std::trunc(x) ||
                    x < std::numeric_limits<int>::min() || x > std::numeric_limits<int>::max())
                    throw std::invalid_argument("cannot convert to integer without loss");
                arg = int(x);
            }
        }
        return corr->evaluate(args);
    } catch (const std::exception &error) {
        std::ostringstream msg;
        msg << "correctionlib " << corr->name() << " failed: " << error.what();
        for (size_t i = 0; i < inputs.size() || i < args.size(); ++i) {
            msg << " [" << i << "] ";
            if (i < inputs.size()) msg << inputs[i].name() << " expected " << inputs[i].typeStr();
            if (i < args.size()) {
                msg << " got " << (args[i].index()==0 ? "int" : args[i].index()==1 ? "real" : "string") << "=";
                std::visit([&msg](const auto &v){ msg << v; }, args[i]);
            }
        }
        throw std::runtime_error(msg.str());
    }
}
}
