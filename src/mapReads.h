#ifndef MAPREADS_H
#define MAPREADS_H

#include <string>
#include <unordered_map>
#include <vector>

std::vector<std::string> loadReads(const std::string& filePath, bool paired = false);
std::string loadFastaFile(const std::string& filePath);

#endif

