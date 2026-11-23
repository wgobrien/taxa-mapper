#ifndef SEED_ALIGNMENT_H
#define SEED_ALIGNMENT_H

#include <cstddef>
#include <functional>
#include <string>
#include <string_view>
#include <unordered_map>
#include <unordered_set>
#include <vector>

inline constexpr std::size_t defaultSeedLength = 28;

struct SeedHash {
    using is_transparent = void;

    std::size_t operator()(std::string_view seed) const {
        return std::hash<std::string_view>{}(seed);
    }
};

using SeedIndex = std::unordered_map<std::string, std::vector<std::size_t>, SeedHash, std::equal_to<>>;
using SeedSet = std::unordered_set<std::string_view>;

void buildSeedIndex(std::string_view reference, std::size_t k, SeedIndex& index,
                    const SeedSet* wanted = nullptr);

int bestSeededAlignmentScore(std::string_view reference, std::string_view forward,
                             std::string_view reverse, const SeedIndex& index, std::size_t k);

#endif
