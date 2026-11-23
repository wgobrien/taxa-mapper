#include "seed_alignment.h"

#include <algorithm>

void buildSeedIndex(std::string_view reference, size_t k, SeedIndex& index,
                    const SeedSet* wanted) {
    if (reference.size() < k) return;
    for (size_t pos = 0; pos <= reference.size() - k; ++pos) {
        const auto seed = reference.substr(pos, k);
        if (wanted && !wanted->contains(seed)) continue;
        auto hit = index.find(seed);
        if (hit == index.end()) hit = index.try_emplace(std::string(seed)).first;
        hit->second.push_back(pos);
    }
}

namespace {
std::vector<size_t> findSeeds(std::string_view read, size_t k, const SeedIndex& index) {
    std::vector<size_t> positions;
    if (read.size() < k) return positions;

    for (size_t i = 0; i <= read.size() - k; ++i) {
        const auto hit = index.find(read.substr(i, k));
        if (hit != index.end()) {
            positions.insert(positions.end(), hit->second.begin(), hit->second.end());
        }
    }

    std::sort(positions.begin(), positions.end());
    positions.erase(std::unique(positions.begin(), positions.end()), positions.end());
    return positions;
}

// Score-only Smith-Waterman in the reference window around a seed.
int alignmentScore(std::string_view ref, std::string_view read, size_t pos) {
    constexpr int matchScore = 3;
    constexpr int mismatchScore = -2;
    constexpr int gapPenalty = -4;

    const size_t margin = read.size() * 2;
    const size_t start = pos > margin ? pos - margin : 0;
    const size_t end = pos + std::min(ref.size() - pos, read.size() + margin);

    std::vector<int> prev(read.size() + 1);
    std::vector<int> curr(read.size() + 1);
    int best = 0;

    for (size_t i = start; i < end; ++i) {
        for (size_t j = 1; j <= read.size(); ++j) {
            const int match = prev[j - 1] + (ref[i] == read[j - 1] ? matchScore : mismatchScore);
            const int ins = curr[j - 1] + gapPenalty;
            const int del = prev[j] + gapPenalty;
            curr[j] = std::max({0, match, ins, del});
            best = std::max(best, curr[j]);
        }
        std::swap(prev, curr);
    }
    return best;
}
} // namespace

int bestSeededAlignmentScore(std::string_view reference, std::string_view forward,
                             std::string_view reverse, const SeedIndex& index, size_t k) {
    int best = 0;
    for (const auto read : {forward, reverse}) {
        for (const size_t pos : findSeeds(read, k, index)) {
            best = std::max(best, alignmentScore(reference, read, pos));
            if (static_cast<size_t>(best) == read.size() * 3) return best;
        }
    }
    return best;
}
