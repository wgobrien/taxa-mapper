#include <iostream>
#include <string>
#include <vector>
#include <filesystem>
#include <map>
#include <unordered_map>
#include <unordered_set>
#include <regex>
#include <fstream>
#include <mutex>
#include <future>
#include <algorithm>
#include <cmath>
#include <chrono>

#include "mapReads.h"
#include "utils.h"

struct Classification {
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
struct Genome {
    const int id;
    const std::string filepath;
    std::unordered_set<std::string> mers;
    std::unordered_map<std::string, double> merCounts;
    Genome(int id_, std::string path) : id(id_), filepath(std::move(path)) {}
    
};

struct ScorePair {
    int score;
    int tieBreaker;
};

struct Database {
    std::mutex kmer_mutex;
    std::unordered_map<std::string, std::vector<int>> kmerToReference;
    std::unordered_map<int, Genome> genomes;
};

void scanReads(Database& db, const std::vector<std::string>& reads, size_t k, size_t L) {
    int numKmers = 0;
    for (const auto& read : reads) {
        if (read.size() < k) continue;
        for (size_t i = 0; i <= read.size() - k; ++i) {
            std::string kmer = read.substr(i, k);
            std::string minimizer = getMinimizer(kmer, L);
            numKmers++;
            db.kmerToReference.insert({minimizer, {}});
        }
    }
}

int intersectionSize(const std::unordered_set<std::string>& set1, const std::unordered_set<std::string>& set2) {
    int count = 0;
    for (std::string elem : set1) {
        if (set2.count(elem)) {
            count++;
        }
    }
    return count;
}

void processGenome(Genome& genome, Database& db, size_t k, size_t L, std::atomic<size_t>& counter) {
    std::string genomeString = loadFastaFile(genome.filepath);
    int totalKmers = 0;

    for (size_t i = 0; i + k <= genomeString.size(); ++i) {
        std::string kmer = genomeString.substr(i, k);
        std::string minimizer = getMinimizer(kmer, L);

        genome.mers.insert(minimizer);
        genome.merCounts[minimizer] += 1;  
        totalKmers++;
    }

    /*for (auto& [kmer, count] : genome.merCounts) {*/
    /*    count = count / totalKmers; */
    /*}*/

    {
        std::lock_guard<std::mutex> lock(db.kmer_mutex);
        for (const auto& kmer : genome.mers) {
            auto it = db.kmerToReference.find(kmer);
            if (it != db.kmerToReference.end()) {
                it->second.push_back(genome.id);
            }
        }
        db.genomes.emplace(genome.id, genome);
    }

    ++counter;
}

std::unordered_set<int> loadRefSubset(const std::string& subsetPath) {
    std::unordered_set<int> refSubset;
    if (subsetPath.empty()) {
        return refSubset;
    }

    std::ifstream subsetFile(subsetPath);
    if (!subsetFile.is_open()) {
        throw std::runtime_error("Could not open file: " + subsetPath);
    }

    std::string line;
    while (std::getline(subsetFile, line)) {
        refSubset.insert(std::stoi(line));
    }

    return refSubset;
}

void buildDatabase(Database& db, const std::string& referencePathPrefix,
                   const std::string& subsetPath, const std::vector<std::string>& reads,
                   size_t k, size_t L, unsigned int numThreads)
{
    std::regex re(R"((\d+)\.fasta$)");
    std::atomic<size_t> counter(0);

    std::unordered_set<int> refSubset = loadRefSubset(subsetPath);

    std::vector<Genome> refInfo;
    for (const auto& entry : std::filesystem::directory_iterator(referencePathPrefix)) {
        std::string referenceFilePath = entry.path().string();
        std::smatch match;
        if (std::regex_search(referenceFilePath, match, re)) {
            int genomeID = std::stoi(match.str(1));
            if (refSubset.empty() || refSubset.count(genomeID)) {
                refInfo.emplace_back(genomeID, referenceFilePath);
            }
        }
    }

    size_t numGenomes = refInfo.size();
    std::cout << "Number of genomes: " << numGenomes << std::endl;

    size_t chunkSize = (numGenomes + numThreads - 1) / numThreads;
    std::vector<std::future<void>> futures;
    for (unsigned int t = 0; t < numThreads; ++t) {
        size_t startIdx = t * chunkSize;
        size_t endIdx   = std::min(startIdx + chunkSize, numGenomes);
        if (startIdx >= endIdx) break;

        futures.push_back(std::async(std::launch::async, [&, startIdx, endIdx]() {
            for (size_t i = startIdx; i < endIdx; ++i) {
                std::cout << refInfo[i].id << " " << refInfo[i].filepath << "\n";
                processGenome(refInfo[i], db, k, L, counter);
            }
        }));
    }

    while (counter < numGenomes) {
        std::cout << "Database build progress: " 
                  << (100.0 * counter / numGenomes) << "%\r" << std::flush;
        std::this_thread::sleep_for(std::chrono::milliseconds(500));
    }

    for (auto& f : futures) {
        f.get();
    }

    std::cout << "Database build progress: 100%\n";
}

void classifyReads(std::vector<Classification>& classifications,
                   const std::vector<std::string>& reads,
                   const Database& db, size_t k, size_t L,
                   std::mutex& classifications_mutex,
                   unsigned int numThreads) 
{
    std::atomic<size_t> counter(0);
    classifications.resize(reads.size());

    auto worker = [&](size_t start, size_t end) {
        for (size_t i = start; i < end; ++i) {
            std::unordered_map<int, ScorePair> genomeCounts;
            const std::string& read = reads[i];

            for (size_t j = 0; j + k <= read.size(); ++j) {
                std::string kmer = read.substr(j, k);
                std::string minimizer = getMinimizer(kmer, L);

                auto it = db.kmerToReference.find(minimizer);
                if (it != db.kmerToReference.end()) {
                    for (int genomeID : it->second) {
                        genomeCounts[genomeID].score++;
                        auto gIt = db.genomes.at(genomeID).merCounts.find(minimizer);
                        if (gIt != db.genomes.at(genomeID).merCounts.end()) {
                            genomeCounts[genomeID].tieBreaker += gIt->second;
                        }
                    }
                }
            }

            std::vector<int> tiedIDs;
            int maxScore = -1;
            double bestTie = -1.0;
            
            for (auto& [gid, sp] : genomeCounts) {
                if (sp.score > maxScore ||
                   (sp.score == maxScore && sp.tieBreaker > bestTie)) 
                {
                    maxScore = sp.score;
                    bestTie = sp.tieBreaker;
                }
            }
            
            for (auto& [gid, sp] : genomeCounts) {
                if (sp.score == maxScore && sp.tieBreaker == bestTie) {
                    tiedIDs.push_back(gid);
                }
            }
            
            if (tiedIDs.empty()) tiedIDs.push_back(-1);

            classifications[i] = Classification{static_cast<int>(i), tiedIDs};
            ++counter;
        }
    };

    size_t totalReads = reads.size();
    size_t chunkSize  = (totalReads + numThreads - 1) / numThreads;
    std::vector<std::future<void>> classifyFutures;

    for (unsigned int t = 0; t < numThreads; ++t) {
        size_t start = t * chunkSize;
        size_t end   = std::min(start + chunkSize, totalReads);
        if (start >= end) break;
        classifyFutures.push_back(std::async(std::launch::async, worker, start, end));
    }

    while (counter < totalReads) {
        std::cout << "Classification progress: " 
                  << (100.0 * counter / totalReads) << "%\r" << std::flush;
        std::this_thread::sleep_for(std::chrono::milliseconds(500));
    }
    for (auto& f : classifyFutures) {
        f.get();
    }
    std::cout << "Classification progress: 100%\n";
}int main(int argc, char* argv[]) {
    if (argc < 3) {
        std::cerr << "Usage: " << argv[0]
                  << " <dir_with_references> <path_to_reads>"
                  << " [--k <kmer_size>] [--l <minimizer_size>] [--threads <num_threads>] [--subset <path_to_ref_IDs>]" << std::endl;
        return 1;
    }

    std::string referencePathPrefix = argv[1];
    std::string readsPath = argv[2];
    size_t k = 31;
    size_t L = 15;
    unsigned int numThreads = std::thread::hardware_concurrency();
    std::string subsetPath = "";
    
    for (int i = 3; i < argc; ++i) {
        std::string arg = argv[i];
        if (arg == "--k") {
             if (i+1 < argc) k = std::stoi(argv[++i]);
        } else if (arg == "--l") {
             if (i+1 < argc) L = std::stoi(argv[++i]);
        } else if (arg == "--threads") {
             if (i+1 < argc) numThreads = std::stoi(argv[++i]);
        } else if (arg == "--subset") {
             if (i+1 < argc) subsetPath = argv[++i];
        }
    }
    
    //std::unordered_map<std::string, double> scannedReads;
    // build database
    std::vector<std::string> reads = loadReads(readsPath);
    Database db;
    std::cout << "Scanning reads...\n";
    scanReads(db, reads, k, L);
    std::cout << "Building database...\n";
    buildDatabase(db, referencePathPrefix, subsetPath, reads, k, L, numThreads);
    std::cout << "Classifying reads...\n";
    // classify reads
    std::mutex classificationsMutex;
    std::vector<Classification> classifications;
    classifications.reserve(reads.size());
    classifyReads(classifications, reads, db, k, L, classificationsMutex, numThreads);

    // output classifications
    std::string outputPath = "results/predictions.txt";
    std::ofstream outFile(outputPath);
    if (!outFile.is_open()) {
        throw std::runtime_error("Could not open file for writing: " + outputPath);
    }
    for (auto& c : classifications) {
        outFile << c.toString() << "\n";
    }
    outFile.close();
    return 0;
}
