#include <iostream>
#include <string>
#include <tuple>
#include <sstream>
#include <ranges>
#include <algorithm>
#include <numeric>
#include <unordered_map>
#include <vector>
#include <unordered_set>
#include <numeric>

#include "utils.h"

std::string getMinimizer(const std::string& kmer, size_t L) {
    std::string minimizer = kmer.substr(0, L);
    size_t k = kmer.size();
    for (size_t j = 1; j <= k - L; ++j) {
        std::string candidate = kmer.substr(j, L);
        if (candidate < minimizer) {
            minimizer = candidate;
        }
    }
    return minimizer;
}

int PatternCount(std::string Text,
		 std::string Pattern){
    int count = 0;
    for (int i = 0; i <= (Text.length() - Pattern.length()); i++) {
        if (Text.substr(i, Pattern.length()) == Pattern) {
            count += 1;
        }
    }
    return count;
}

typedef std::tuple<int, int, char> Edge;

std::vector<Edge> TrieConstruction(std::vector<std::string> Patterns){
    std::vector<Edge> trie;
    int numNodes = 0;
    std::unordered_map<int, std::unordered_map<char, int>> seen;
    for (const auto& pattern : Patterns) {
        int curNode = 0;
        for (char symbol : pattern) {
            if (seen[curNode].count(symbol)) {
                curNode = seen[curNode][symbol];
            } else { 
                int newNode = ++numNodes;
                seen[curNode][symbol] = newNode;
                trie.push_back({curNode, newNode, symbol});
                curNode = newNode;
            }
        }
    }
    return trie;
}

std::unordered_map <std::string, int> FrequencyTable(std::string Text, int k){
  std::unordered_map<std::string, int> freqMap;
  int n = Text.length();
  for (int i=0; i <= n - k; i++) {
      std::string Pattern = Text.substr(i, k);
      freqMap[Pattern]++;
  }
  return freqMap;
}

std::vector <std::string> FrequentWords(std::string Text, int k){
    auto freqMap = FrequencyTable(Text, k); 
    std::vector <std::string> freqWords = {};
    
    int maxVal = 0;
    for (const auto & [kmer, v] : freqMap) {
        if (v > maxVal) {
            freqWords = {kmer};
            maxVal = v;
        }
        else if (v == maxVal) {
            freqWords.push_back(kmer);
        }
    }
    return freqWords;
}

std::string ReverseComplement(const std::string& Pattern) {
    std::unordered_map<char, char> complement = {
        {'A', 'T'},
        {'T', 'A'},
        {'G', 'C'},
        {'C', 'G'},
    };

    std::string rc(Pattern.rbegin(), Pattern.rend());
    for (char& c : rc) {
        c = complement.at(c);
    }
    return rc;
}

std::vector<std::string> FindClumps(std::string Genome, int k, int L, int t) {
    std::unordered_set<std::string> Patterns;
    int n = Genome.length();

    if (n < L || k > L) {
        return {};
    }

    auto freqMap = FrequencyTable(Genome.substr(0, L), k);

    for (const auto& [kmer, count] : freqMap) {
        if (count >= t) {
            Patterns.insert(kmer);
        }
    }

    for (int i = 1; i <= n - L; i++) {
        std::string outgoingKmer = Genome.substr(i - 1, k);
        freqMap[outgoingKmer]--;
        if (freqMap[outgoingKmer] == 0) {
            freqMap.erase(outgoingKmer);
        }

        std::string incomingKmer = Genome.substr(i + L - k, k);
        freqMap[incomingKmer]++;

        if (freqMap[incomingKmer] >= t) {
            Patterns.insert(incomingKmer);
        }
    }

    return std::vector<std::string>(Patterns.begin(), Patterns.end());
}

std::vector<int> MinimumSkew(std::string Genome){
    std::vector<int> count_vector(Genome.size() + 1, 0);
    std::vector<int> out;
    for (int i = 1; i <= Genome.length(); i++) {
        char c = Genome[i - 1];
        if (c == 'G') {
            count_vector[i] = count_vector[i - 1] + 1;
        } else if (c == 'C') {
            count_vector[i] = count_vector[i - 1] - 1;
        } else {
            count_vector[i] = count_vector[i - 1];
        }
    }

    int min_skew = *std::min_element(count_vector.begin(), count_vector.end());
    for (size_t i = 0; i < count_vector.size(); i++) {
        if (count_vector[i] == min_skew) {
            out.push_back(i);
        }
    }
    return out;
}

int HammingDistance(const std::string& p, const std::string& q) {
    return std::inner_product(
        p.begin(), p.end(), q.begin(), 0,
        std::plus<>(), std::not_equal_to<>()
    );
}

std::vector<int> ApproximatePatternMatching(const std::string& Pattern, const std::string& Text, int d) {
    std::vector<int> out;
    int m = Pattern.length();
    int n = Text.length();

    for (int i = 0; i <= n - m; ++i) {
        int mismatches = 0;
        for (int j = 0; j < m; ++j) {
            if (Text[i + j] != Pattern[j]) {
                ++mismatches;
                if (mismatches > d) break;            }
        }
        if (mismatches <= d) {
            out.push_back(i);
        }
    }
    return out;
}

int ApproximatePatternCount(std::string Pattern, std::string Text, int d){
    int count = 0;
    int n = Pattern.length();
    for (int i = 0; i <= (Text.length() - n); i++) {
        std::string PatternPrime = Text.substr(i, n);
        if (HammingDistance(Pattern, PatternPrime) <= d) {
            count++;
        }
    }
    return count;
}

void NeighborsHelper(
        const std::string& Pattern,
        int d,
        const std::vector<char>& nucleotides,
        std::unordered_set<std::string>& neighborhood,
        std::string current,
        size_t index
    ) {
    if (d == 0 || index == Pattern.size()) {
        if (current.length() == Pattern.length()) {
            neighborhood.insert(current);
        }
        return;
    }
    NeighborsHelper(Pattern, d, nucleotides, neighborhood, current, index + 1);
    char original = current[index];
    for (char symbol : nucleotides) {
        if (symbol != original) {
            current[index] = symbol;
            NeighborsHelper(Pattern, d - 1, nucleotides, neighborhood, current, index + 1);
            current[index] = original;
        }
    }
}

std::unordered_set<std::string> Neighbors(std::string Pattern, int d) {
    std::unordered_set<std::string> neighborhood = {};
    std::vector<char> nucleotides = {'A', 'C', 'G', 'T'};
    NeighborsHelper(Pattern, d, nucleotides, neighborhood, Pattern, 0);
    return neighborhood;
}

std::vector<std::string> FrequentWordsWithMismatches(std::string Text, int k, int d){
    std::vector<std::string> Patterns = {};
    std::unordered_map<std::string, int> freqMap;
    int n = Text.length();
    for (int i=0; i<=n-k; i++) {
        std::string Pattern = Text.substr(i, k);
        std::unordered_set<std::string> neighborhood = Neighbors(Pattern, d);
        for (const auto& neighbor : neighborhood) {
            freqMap[neighbor]++;
        }
    }
    int m = std::max_element(
        freqMap.begin(), freqMap.end(),
        [](const auto& a, const auto& b) {
            return a.second < b.second;
        }
    )->second;
    for (const auto& pair : freqMap) {
        if (pair.second == m) {
            Patterns.push_back(pair.first);
        }
    }
    return Patterns;
}

void hash_combine(std::size_t& seed, std::size_t value) {
    seed ^= value + 0x9e3779b97f4a7c15ULL + (seed << 6) + (seed >> 2);
}
