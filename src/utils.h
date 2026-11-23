#ifndef UTILS_H
#define UTILS_H

#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

std::vector<std::string> FindClumps(std::string Genome, int k, int L, int t);
std::string ReverseComplement(const std::string& Pattern);
std::unordered_set<std::string> Neighbors(std::string Pattern, int d);
void hash_combine(std::size_t& seed, std::size_t value);
std::string getMinimizer(const std::string& kmer, size_t L);
std::vector<int> ApproximatePatternMatching(const std::string& Pattern, const std::string& Text, int d);

#endif
