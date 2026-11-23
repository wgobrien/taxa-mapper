#include <iostream>
#include <string>
#include <vector>
#include <unordered_map>
#include <unordered_set>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <regex>
#include <mutex>
#include <future>
#include <algorithm>
#include <thread>
#include <chrono>
#include <atomic>

#include "mapReads.h"
#include "seed_alignment.h"
#include "utils.h"

struct Prediction {
    int readID;
    std::vector<int> genomeIDs;
    std::string toString() const {
        std::string result = ">read_" + std::to_string(readID);
        for (int gid : genomeIDs) {
            result += "\tGenome_Number_" + std::to_string(gid);
        }
        return result;
    }
};

struct GenomeData {
    std::string sequence;
    SeedIndex kmerIndex;
};

// Parse predictions.txt into vector of Prediction structs
std::vector<Prediction> parsePredictions(const std::string& path) {
    std::vector<Prediction> predictions;
    std::ifstream file(path);
    if (!file.is_open()) {
        throw std::runtime_error("Could not open predictions file: " + path);
    }

    std::string line;
    std::regex genomeRe(R"(Genome_Number_(-?\d+))");

    while (std::getline(file, line)) {
        if (line.empty()) continue;

        Prediction pred;
        std::istringstream iss(line);
        std::string token;

        // Parse ">read_<id>"
        std::getline(iss, token, '\t');
        pred.readID = std::stoi(token.substr(6)); // skip ">read_"

        // Parse genome IDs
        while (std::getline(iss, token, '\t')) {
            std::smatch match;
            if (std::regex_search(token, match, genomeRe)) {
                pred.genomeIDs.push_back(std::stoi(match.str(1)));
            }
        }

        predictions.push_back(std::move(pred));
    }

    return predictions;
}

// Write predictions to file
void writePredictions(const std::vector<Prediction>& predictions, const std::string& outputPath) {
    std::ofstream outFile(outputPath);
    if (!outFile.is_open()) {
        throw std::runtime_error("Could not open file for writing: " + outputPath);
    }
    for (const auto& pred : predictions) {
        outFile << pred.toString() << "\n";
    }
    outFile.close();
}

// Load subset IDs from file
std::unordered_set<int> loadSubsetIDs(const std::string& subsetPath) {
    std::unordered_set<int> ids;
    if (subsetPath.empty()) return ids;

    std::ifstream file(subsetPath);
    if (!file.is_open()) {
        throw std::runtime_error("Could not open subset file: " + subsetPath);
    }

    std::string line;
    while (std::getline(file, line)) {
        if (!line.empty()) {
            ids.insert(std::stoi(line));
        }
    }
    return ids;
}

// Main orchestrator: resolve tied classifications via seed-and-extend alignment
void resolveTies(std::vector<Prediction>& predictions,
                 const std::vector<std::string>& reads,
                 const std::string& refDir,
                 const std::unordered_set<int>& subsetIDs,
                 size_t k,
                 unsigned int numThreads) {
    // 1. Identify tied reads and unmapped reads (-1), collect genome IDs
    bool hasUnmapped = false;
    std::unordered_set<int> tiedGenomeIDs;
    std::vector<size_t> tiedIndices;

    for (size_t i = 0; i < predictions.size(); ++i) {
        bool isTied = predictions[i].genomeIDs.size() > 1;
        bool isUnmapped = std::find(predictions[i].genomeIDs.begin(),
                                     predictions[i].genomeIDs.end(), -1)
                          != predictions[i].genomeIDs.end();

        if (isTied || isUnmapped) {
            tiedIndices.push_back(i);
            if (isUnmapped) hasUnmapped = true;
            for (int gid : predictions[i].genomeIDs) {
                if (gid != -1) tiedGenomeIDs.insert(gid);
            }
        }
    }

    std::cout << "Tied/unmapped reads: " << tiedIndices.size() << "\n";
    std::cout << "Genomes involved in ties: " << tiedGenomeIDs.size() << "\n";
    if (hasUnmapped) std::cout << "Unmapped reads detected — will align against all reference genomes.\n";

    if (tiedIndices.empty()) {
        std::cout << "No ties to resolve.\n";
        return;
    }

    // 2. Discover genome files, filter to only those needed for ties
    std::regex re(R"((\d+)\.fasta$)");
    std::unordered_map<int, std::string> genomeFiles;

    for (const auto& entry : std::filesystem::directory_iterator(refDir)) {
        std::string filepath = entry.path().string();
        std::smatch match;
        if (std::regex_search(filepath, match, re)) {
            int gid = std::stoi(match.str(1));
            if ((tiedGenomeIDs.count(gid) || hasUnmapped) &&
                (subsetIDs.empty() || subsetIDs.count(gid))) {
                genomeFiles[gid] = filepath;
            }
        }
    }

    std::cout << "Loading " << genomeFiles.size() << " genomes...\n";

    // 3. Load and index genomes (parallel, one thread per chunk)
    std::unordered_map<int, GenomeData> genomeDataMap;
    std::mutex genomeMutex;
    std::atomic<size_t> genomeCounter(0);

    std::vector<std::pair<int, std::string>> genomeList(genomeFiles.begin(), genomeFiles.end());
    size_t numGenomes = genomeList.size();
    size_t genomeChunk = (numGenomes + numThreads - 1) / numThreads;

    {
        std::vector<std::future<void>> futures;
        for (unsigned int t = 0; t < numThreads; ++t) {
            size_t startIdx = t * genomeChunk;
            size_t endIdx = std::min(startIdx + genomeChunk, numGenomes);
            if (startIdx >= endIdx) break;

            futures.push_back(std::async(std::launch::async, [&, startIdx, endIdx]() {
                for (size_t i = startIdx; i < endIdx; ++i) {
                    int gid = genomeList[i].first;
                    const std::string& filepath = genomeList[i].second;

                    GenomeData gd;
                    gd.sequence = loadFastaFile(filepath);
                    buildSeedIndex(gd.sequence, k, gd.kmerIndex);

                    {
                        std::lock_guard<std::mutex> lock(genomeMutex);
                        genomeDataMap[gid] = std::move(gd);
                    }
                    ++genomeCounter;
                }
            }));
        }

        while (genomeCounter < numGenomes) {
            std::cout << "Genome loading: "
                      << (100.0 * genomeCounter / numGenomes) << "%\r" << std::flush;
            std::this_thread::sleep_for(std::chrono::milliseconds(500));
        }

        for (auto& f : futures) {
            f.get();
        }
        std::cout << "Genome loading: 100%\n";
    }

    // 3b. Replace -1 genome IDs with all loaded genome IDs
    if (hasUnmapped) {
        std::vector<int> allGenomeIDs;
        allGenomeIDs.reserve(genomeDataMap.size());
        for (const auto& [gid, _] : genomeDataMap) {
            allGenomeIDs.push_back(gid);
        }
        for (size_t idx : tiedIndices) {
            Prediction& pred = predictions[idx];
            if (std::find(pred.genomeIDs.begin(), pred.genomeIDs.end(), -1)
                != pred.genomeIDs.end()) {
                pred.genomeIDs = allGenomeIDs;
            }
        }
        std::cout << "Expanded " << "unmapped reads to " << allGenomeIDs.size() << " candidate genomes.\n";
    }

    // 4. Resolve ties (parallel across tied reads)
    std::atomic<size_t> readCounter(0);
    size_t totalTied = tiedIndices.size();
    size_t readChunk = (totalTied + numThreads - 1) / numThreads;

    {
        std::vector<std::future<void>> futures;
        for (unsigned int t = 0; t < numThreads; ++t) {
            size_t startIdx = t * readChunk;
            size_t endIdx = std::min(startIdx + readChunk, totalTied);
            if (startIdx >= endIdx) break;

            futures.push_back(std::async(std::launch::async, [&, startIdx, endIdx]() {
                for (size_t ti = startIdx; ti < endIdx; ++ti) {
                    size_t predIdx = tiedIndices[ti];
                    Prediction& pred = predictions[predIdx];
                    const std::string& read = reads[pred.readID];

                    int bestScore = 0;
                    int bestGenome = -1;

                    for (int gid : pred.genomeIDs) {
                        auto it = genomeDataMap.find(gid);
                        if (it == genomeDataMap.end()) continue;

                        const auto& genome = it->second;
                        const int score = bestSeededAlignmentScore(
                            genome.sequence, read, ReverseComplement(read), genome.kmerIndex, k);
                        if (score > bestScore) {
                            bestScore = score;
                            bestGenome = gid;
                        }
                    }

                    // Only update if we found a winner; if all scores are 0, keep original
                    if (bestGenome != -1) {
                        pred.genomeIDs = {bestGenome};
                    }

                    ++readCounter;
                }
            }));
        }

        while (readCounter < totalTied) {
            std::cout << "Tiebreak progress: "
                      << (100.0 * readCounter / totalTied) << "%\r" << std::flush;
            std::this_thread::sleep_for(std::chrono::milliseconds(500));
        }

        for (auto& f : futures) {
            f.get();
        }
        std::cout << "Tiebreak progress: 100%\n";
    }
}

int main(int argc, char* argv[]) {
    if (argc < 3) {
        std::cerr << "Usage: " << argv[0]
                  << " <reference_dir> <reads_fasta>"
                  << " --predictions <path>"
                  << " [--subset <file>] [--k <kmer_size>] [--threads <n>]"
                  << std::endl;
        return 1;
    }

    std::string refDir = argv[1];
    std::string readsPath = argv[2];
    std::string predictionsPath;
    std::string subsetPath;
    size_t k = defaultSeedLength;
    unsigned int numThreads = std::thread::hardware_concurrency();

    for (int i = 3; i < argc; ++i) {
        std::string arg = argv[i];
        if (arg == "--predictions") {
            if (i + 1 < argc) predictionsPath = argv[++i];
        } else if (arg == "--subset") {
            if (i + 1 < argc) subsetPath = argv[++i];
        } else if (arg == "--k") {
            if (i + 1 < argc) k = std::stoi(argv[++i]);
        } else if (arg == "--threads") {
            if (i + 1 < argc) numThreads = std::stoi(argv[++i]);
        }
    }

    if (predictionsPath.empty()) {
        std::cerr << "Error: --predictions <path> is required." << std::endl;
        return 1;
    }

    try {
        std::cout << "Loading reads...\n";
        std::vector<std::string> reads = loadReads(readsPath);
        std::cout << "Loaded " << reads.size() << " reads.\n";

        std::cout << "Parsing predictions...\n";
        std::vector<Prediction> predictions = parsePredictions(predictionsPath);
        std::cout << "Parsed " << predictions.size() << " predictions.\n";

        std::unordered_set<int> subsetIDs = loadSubsetIDs(subsetPath);

        std::cout << "Resolving ties (k=" << k << ", threads=" << numThreads << ")...\n";
        resolveTies(predictions, reads, refDir, subsetIDs, k, numThreads);

        std::string outputPath = "results/predictions.txt";
        writePredictions(predictions, outputPath);
        std::cout << "Wrote predictions to " << outputPath << "\n";

    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << std::endl;
        return 1;
    }

    return 0;
}
