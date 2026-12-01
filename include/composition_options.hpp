#pragma once
#include <grlina/hom_generators.hpp>
#include <ostream>

namespace stable_decomposition {

// Current paper names; the metadata also retains the two previous CLI spellings.
inline std::string composition_option_name(std::string name) {
    if (name == "nilpotent-certificates") return "nilpotent";
    if (name == "nilpotent-products") return "nilpotent-sample";
    if (name == "nilpotent-product-rounds") return "nilpotent-sample-rounds";
    if (name == "nilpotent-certificate-visits") return "nilpotent-visits";
    if (name == "structured-action-generators") return "e0-orbit";
    if (name == "broad-action-generators") return "e0-broad-orbit";
    if (name == "scaled-seeds") return "budget-scale";
    if (name.rfind("structured-action-", 0) == 0) return "e0-orbit-" + name.substr(18);
    if (name.rfind("broad-action-", 0) == 0) return "e0-broad-orbit-" + name.substr(13);
    return name;
}

// Shared by the pruning CLI, the Hom benchmark parser, and profile output.
struct CompositionCountOption {
    const char* name;
    std::size_t graded_linalg::CompositionGeneratorOptions::*member;
    const char* help;
    bool graded_linalg::CompositionGeneratorOptions::*enables = nullptr;
    const char* alias = nullptr;
};
inline constexpr CompositionCountOption composition_count_options[] = {
    {"broad-action-rounds", &graded_linalg::CompositionGeneratorOptions::orbit_rounds,
     "Maximum orbit attempts per side (default: 0 = off; positive enables search)",
     &graded_linalg::CompositionGeneratorOptions::e0_broad_orbit, "composition-orbit-rounds"},
    {"broad-action-min-gain", &graded_linalg::CompositionGeneratorOptions::orbit_min_gain,
     "Net maps saved for a productive attempt (default: 1; zero savings always count as low)", nullptr, "composition-orbit-min-gain"},
    {"broad-action-patience", &graded_linalg::CompositionGeneratorOptions::orbit_patience,
     "Stop after this many consecutive low-gain attempts (default: 3; 0 disables early stopping)", nullptr, "composition-orbit-patience"},
    {"broad-action-random-seed", &graded_linalg::CompositionGeneratorOptions::orbit_random_seed,
     "Reproducible orbit seed (default: 923407)", nullptr, "composition-orbit-random-seed"},
    {"broad-action-pair-visits", &graded_linalg::CompositionGeneratorOptions::orbit_max_pair_visits,
     "Total supported orbit pairs per side (default: 0 = rounds * dim End)", nullptr, "composition-orbit-pair-visits"},
    {"broad-action-seed-terms", &graded_linalg::CompositionGeneratorOptions::orbit_max_seed_terms,
     "Input entries per orbit seed (default: 65536)", nullptr, "composition-orbit-seed-terms"},
    {"broad-action-seed-basis", &graded_linalg::CompositionGeneratorOptions::orbit_max_seed_basis,
     "Summands per bounded random orbit seed (default: 0 = broad legacy seeds)", nullptr, "composition-orbit-seed-basis"},
    {"broad-action-time-limit-ms", &graded_linalg::CompositionGeneratorOptions::orbit_time_limit_ms,
     "Elapsed orbit search cap per side in milliseconds (default: 0 = unlimited)", nullptr, "composition-orbit-time-limit-ms"},
    {"broad-action-product-terms", &graded_linalg::CompositionGeneratorOptions::orbit_max_product_terms,
     "Symbolic terms per orbit product (default: 65536)", nullptr, "composition-orbit-product-terms"},
    {"nilpotent-product-rounds", &graded_linalg::CompositionGeneratorOptions::nilpotent_sample_rounds,
     "Maximum lowering-product rounds (default: 0 = off; positive enables search)",
     &graded_linalg::CompositionGeneratorOptions::nilpotent_sample, "composition-nilpotent-rounds"},
    {"nilpotent-certificate-visits", &graded_linalg::CompositionGeneratorOptions::nilpotent_visits,
     "Elementary row/column factor candidates per side (default: 262144; 0 disables)", nullptr, "composition-certificate-visits"},
    {"structured-action-trials", &graded_linalg::CompositionGeneratorOptions::e0_orbit_trials,
     "Small seed attempts per side at dim Q <= 17240 (default: 128; scaled above)", nullptr, "composition-nilpotent-seeds"},
    {"composition-pair-visits", &graded_linalg::CompositionGeneratorOptions::max_pair_visits,
     "Pair-visit budget per side at dim Q <= 17240 (default: 524288; scaled above)", nullptr, "composition-nilpotent-pair-visits"},
    {"structured-action-seed-terms", &graded_linalg::CompositionGeneratorOptions::e0_orbit_seed_terms,
     "Input entries per small seed at dim Q <= 17240 (default: 256; scaled above)", nullptr, "composition-nilpotent-seed-terms"},
    {"composition-product-terms", &graded_linalg::CompositionGeneratorOptions::max_product_terms,
     "Symbolic terms per nilpotent/structured action product (default: 65536)", nullptr, "composition-nilpotent-product-terms"},
};

struct CompositionSwitchOption {
    const char* name;
    bool graded_linalg::CompositionGeneratorOptions::*member;
    const char* help;
    const char* alias = nullptr;
};
inline constexpr CompositionSwitchOption composition_switch_options[] = {
    {"nilpotent-certificates", &graded_linalg::CompositionGeneratorOptions::nilpotent,
     "Module: certify directions in NQ/QN by elementary factors (default: on)", "composition-certificates"},
    {"nilpotent-products", &graded_linalg::CompositionGeneratorOptions::nilpotent_sample,
     "Module: sample products in NQ/QN (default: off; requires positive lowering rounds)", "composition-lowering"},
    {"structured-action-generators", &graded_linalg::CompositionGeneratorOptions::e0_orbit,
     "Module: retain small sums and their ordinary End_0 actions (default: on; independent of nilpotent reduction)", "composition-seeds"},
    {"broad-action-generators", &graded_linalg::CompositionGeneratorOptions::e0_broad_orbit,
     "Module: retain broad/random sums and their ordinary End_0 actions (default: off; requires positive orbit rounds)", "complement-orbit-generators"},
    {"nilpotent-reduction", &graded_linalg::CompositionGeneratorOptions::nilpotent_reduction,
     "Module: group gate for nilpotent certificates/products only; leaves action searches unchanged (default: on)"},
    {"scaled-seeds", &graded_linalg::CompositionGeneratorOptions::budget_scale,
     "Module: scale seed-search base budgets with dim Q (default: on)"},
};

inline void set_composition_count(const CompositionCountOption& option, std::size_t count,
                                  graded_linalg::CompositionGeneratorOptions& options) {
    options.*(option.member) = count;
    if (option.enables) options.*(option.enables) = count != 0;
}

inline void print_composition_options(std::ostream& out, const graded_linalg::CompositionGeneratorOptions& options,
                                      bool master = true) {
    out << "Composition generator search:"
        << " nilpotent=" << (master && options.certificates_enabled())
        << " nilpotent-sample=" << (master && options.lowering_enabled())
        << " e0-orbit=" << (master && options.seeds_enabled())
        << " e0-broad-orbit=" << (master && options.orbit_enabled())
        << " budget-scale=" << options.budget_scale
        << " orbit-scale=" << options.orbit_scale
        << " nilpotent-certificates=" << (master && options.certificates_enabled())
        << " nilpotent-products=" << (master && options.lowering_enabled())
        << " structured-action-generators=" << (master && options.seeds_enabled())
        << " broad-action-generators=" << (master && options.orbit_enabled())
        << " composition-certificates=" << (master && options.certificates_enabled())
        << " composition-lowering=" << (master && options.lowering_enabled())
        << " composition-seeds=" << (master && options.seeds_enabled())
        << " complement-orbit-generators=" << (master && options.orbit_enabled())
        << " scaled-seeds=" << options.budget_scale
        << " scaled-orbit=" << options.orbit_scale
        << " e0-broad-orbit-seed-mode=" << options.orbit_seed_mode
        << " broad-action-seed-mode=" << options.orbit_seed_mode
        << " composition-orbit-seed-mode=" << options.orbit_seed_mode;
    for (const auto& option : composition_count_options) {
        if (composition_option_name(option.name) != option.name)
            out << ' ' << composition_option_name(option.name) << '=' << options.*(option.member);
        out << ' ' << option.name << '=' << options.*(option.member);
        if (option.alias) out << ' ' << option.alias << '=' << options.*(option.member);
    }
    out << " (stage flags are effective; zero work budget = off)\n";
}

inline bool parse_composition_switch(const std::string& flag,
                                     graded_linalg::CompositionGeneratorOptions& options) {
    for (const auto& option : composition_switch_options) {
        const bool positive = flag == "--" + std::string(option.name) ||
            flag == "--" + composition_option_name(option.name) ||
            (option.alias && flag == "--" + std::string(option.alias));
        const bool negative = flag == "--no-" + std::string(option.name) ||
            flag == "--no-" + composition_option_name(option.name) ||
            (option.alias && flag == "--no-" + std::string(option.alias));
        if (positive || negative) {
            options.*(option.member) = positive;
            return true;
        }
    }
    return false;
}

// The standalone benchmark has a small hand-written parser. Reject signs,
// fractions and overflow here rather than silently converting to an unsigned count.
inline bool parse_composition_count(const std::string& name, const std::string& value,
                                    graded_linalg::CompositionGeneratorOptions& options) {
    for (const auto& option : composition_count_options) if (name == "--" + std::string(option.name) ||
            name == "--" + composition_option_name(option.name) ||
            (option.alias && name == "--" + std::string(option.alias))) {
        if (value.empty() || value.find_first_not_of("0123456789") != std::string::npos)
            throw std::invalid_argument(name + " requires a nonnegative integer");
        const auto count = std::stoull(value);
        if (count > std::numeric_limits<std::size_t>::max()) throw std::out_of_range(name);
        set_composition_count(option, static_cast<std::size_t>(count), options);
        return true;
    }
    return false;
}

} // namespace stable_decomposition
