#include <iostream>
#include <unordered_map>
#include <unordered_set>
#include <vector>
#include <fstream>
#include <string>
#include <stdexcept>
#include <algorithm>
#include <thread>
#include <future>
#include <chrono>
#include <functional>

#include "utils.h"

struct Mutation {
    size_t position;
    char type; // "S", "I", "D"
    std::string edit;
    int score;
    int coverage = 0;

    std::string toString() const {
        return type + std::to_string(position) + " " + edit;
    }
    
    bool operator<(const Mutation& other) const {
        if (position == other.position) {
            return score > other.score;
        }
        return position < other.position;
    }

    bool operator==(const Mutation& other) const {
        return position == other.position && type == other.type && edit == other.edit;
    }
};

struct MutationHash {
    size_t operator()(const Mutation& mut) const {
        std::size_t h1 = std::hash<size_t>()(mut.position);
        std::size_t h2 = std::hash<char>()(mut.type);
        std::size_t h3 = std::hash<std::string>()(mut.edit);

        std::size_t seed = 0;
        hash_combine(seed, h1);
        hash_combine(seed, h2);
        hash_combine(seed, h3);

        return seed;
    }
};

struct PairedReads {
    std::string forward;
    std::string reverse;
};

void buildKmerIndex(const std::string& reference, size_t k, 
                    std::unordered_map<std::string, std::vector<size_t>>& kmerIndex) {
    for (size_t i = 0; i <= reference.size() - k; ++i) {
        std::string kmer = reference.substr(i, k);
        kmerIndex[kmer].push_back(i);
    }
}

std::unordered_set<size_t> findCandidatePositions(const std::string& read, size_t k,
                                           const std::unordered_map<std::string, std::vector<size_t>>& kmerIndex) {
    std::unordered_set<size_t> positions;

    for (size_t i = 0; i <= read.size() - k; ++i) {
        std::string kmer = read.substr(i, k);

        size_t chunkSize = k / 3;
        std::string chunk1 = kmer.substr(0, chunkSize);
        std::string chunk2 = kmer.substr(chunkSize, chunkSize);
        std::string chunk3 = kmer.substr(2 * chunkSize);

        int matches = 0;
        if (!ApproximatePatternMatching(chunk1, kmer, 1).empty()) ++matches;
        if (!ApproximatePatternMatching(chunk2, kmer, 1).empty()) ++matches;
        if (!ApproximatePatternMatching(chunk3, kmer, 1).empty()) ++matches;

        if (matches >= 2) {
            auto it = kmerIndex.find(kmer);
            if (it != kmerIndex.end()) {
                positions.insert(it->second.begin(), it->second.end());
            }
        }
    }

    return positions;
}

std::unordered_set<Mutation, MutationHash> smithWaterman(const std::string& reference, const std::string& read,
                                    size_t candidatePosition, int matchScore=3,
                                    int mismatchScore = -2, int gapPenalty = -4) {
    std::unordered_set<Mutation, MutationHash> mutations;
    const int refLen = reference.length(), readLen = read.length();
    
    int margin = readLen * 2;
    int start = std::max(0, static_cast<int>(candidatePosition - margin));
    int end = std::min(refLen, static_cast<int>(candidatePosition + readLen + margin));
    int length = end - start;
    std::string region = reference.substr(start, length);
    const int regionLen = region.length();
    
    std::vector<std::vector<int>> score(regionLen + 1, std::vector<int>(readLen + 1, 0));
    
    int max_score = 0, max_i = 0, max_j = 0;
    int penalty_total = 0;
    for (size_t i=1; i <= regionLen; ++i) {
        for (size_t j=1; j <= readLen; ++j) {
            int match = score[i-1][j-1] + (region[i-1] == read[j-1] ? matchScore : mismatchScore);
            int ins = score[i][j-1] + gapPenalty;
            int del = score[i-1][j] + gapPenalty;
            score[i][j] = std::max({0, match, ins, del});
            penalty_total += std::max({0, ins, del});
            if (score[i][j] > max_score) {
                max_score = score[i][j];
                max_i = i;
                max_j = j;
            } 
        } 
    }
    size_t i = max_i, j = max_j;
    
    while (i > 0 && j > 0 && score[i][j] > 0) {
        int subScore = score[i - 1][j - 1] + 
            ((region[i - 1] == read[j - 1]) ? matchScore : mismatchScore);
        int delScore = score[i - 1][j] + gapPenalty;
        int insScore = score[i][j - 1] + gapPenalty;
        
        size_t pos = start + i - 1; 

        if (score[i][j] == subScore) {
            if (region[i-1] != read[j-1]) {
                mutations.insert({pos, 'S', std::string(1, region[i-1]) + " " + std::string(1, read[j-1]), max_score});
            }
            --i; --j;
        } else if (score[i][j] == delScore) {
            mutations.insert({pos, 'D', std::string(1, region[i-1]), max_score});
            --i;
        } else if (score[i][j] == insScore) {
            mutations.insert({pos, 'I', std::string(1, read[j-1]), max_score});
            --j;
        }
        else {
            break;
        }
    }
    return mutations;
}

void updateMutations(std::unordered_set<Mutation, MutationHash>& bestMutations, 
                     const std::unordered_set<Mutation, MutationHash>& mutations) { 
    for (const auto& mut : mutations) { 
        auto it = bestMutations.find(mut);
        if (it != bestMutations.end()) {
            Mutation updatedMut = *it;
            updatedMut.coverage++;
            if (mut.score > updatedMut.score) {
                updatedMut.score = mut.score;
            }
            bestMutations.erase(it);
            bestMutations.insert(updatedMut);
        } else {
            bestMutations.insert(mut);
        }
    }
}

std::string loadFastaFile(const std::string& filePath) {
    std::ifstream file(filePath);
    if (!file.is_open()) {
        throw std::runtime_error("Could not open file: " + filePath);
    }

    std::string reference;
    std::string line;
    while (std::getline(file, line)) {
        if (line.empty() || line[0] == '>') {
            continue;
        }
        reference += line;
    }
    return reference;
}

std::vector<std::string> loadReads(const std::string& filePath, bool paired = false) {
    std::ifstream file(filePath);
    if (!file.is_open()) {
        throw std::runtime_error("Could not open file: " + filePath);
    }

    std::vector<std::string> reads;
    std::string line;
    std::string currentRead;

    while (std::getline(file, line)) {
        if (line.empty()) {
            continue; 
        }
        if (line[0] == '>') { 
            if (!currentRead.empty()) {
                reads.push_back(currentRead);
                currentRead.clear();
            }
        } else {
            currentRead += line; 
        }
    }

    if (!currentRead.empty()) {
        reads.push_back(currentRead);
    }

    return reads;
}

std::vector<PairedReads> loadPairedReads(const std::string& filePath) {
    std::ifstream file(filePath);
    if (!file.is_open()) {
        throw std::runtime_error("Could not open file: " + filePath);
    }

    std::vector<PairedReads> paired;
    std::string line;
    while (true) {
        if (!std::getline(file, line)) break;
        if (line.empty() || line[0] != '>') break; 
        std::string forwardSeq;
        if (!std::getline(file, forwardSeq)) break;

        std::string reverseHeader;
        if (!std::getline(file, reverseHeader)) break;
        if (reverseHeader.empty() || reverseHeader[0] != '>') break;
        
        std::string reverseSeq;
        if (!std::getline(file, reverseSeq)) break;

        forwardSeq.erase(std::remove_if(forwardSeq.begin(), forwardSeq.end(), ::isspace), forwardSeq.end());
        reverseSeq.erase(std::remove_if(reverseSeq.begin(), reverseSeq.end(), ::isspace), reverseSeq.end());
        paired.push_back({ forwardSeq, reverseSeq });
    }
    return paired;
}

void parsePairedReads(const std::vector<PairedReads>& pairedReads,
                      const std::string& reference, size_t k,
                      const std::unordered_map<std::string, std::vector<size_t>>& index,
                      std::unordered_set<Mutation, MutationHash>& bestMutations) {
    std::mutex mutex;
    std::atomic<size_t> counter(0);
    size_t total = pairedReads.size();
    size_t numThreads = std::thread::hardware_concurrency();

    auto worker = [&](size_t start, size_t end) {
        std::unordered_set<Mutation, MutationHash> threadLocalMutations; 

        for (size_t i = start; i < end; ++i) {
            const std::string& forwardRead = pairedReads[i].forward;
            const std::string& reverseRead = pairedReads[i].reverse;

            if (forwardRead.length() >= k) {
                auto candidates = findCandidatePositions(forwardRead, k, index);
                std::unordered_set<Mutation, MutationHash> forwardMutations;
                for (const auto& pos : candidates) {
                    std::unordered_set<Mutation, MutationHash> fwdTmp =
                        smithWaterman(reference, forwardRead, pos);
                    forwardMutations.insert(fwdTmp.begin(), fwdTmp.end());
                }
                updateMutations(threadLocalMutations, forwardMutations);
            }

            if (reverseRead.length() >= k) {
                auto reverseCandidates = findCandidatePositions(reverseRead, k, index);
                std::unordered_set<Mutation, MutationHash> reverseMutations;
                for (const auto& pos : reverseCandidates) {
                    std::unordered_set<Mutation, MutationHash> tmp =
                        smithWaterman(reference, reverseRead, pos);
                    reverseMutations.insert(tmp.begin(), tmp.end());
                }
                updateMutations(threadLocalMutations, reverseMutations);
            }
            ++counter;
        }

        {
            std::lock_guard<std::mutex> lock(mutex);
            for (const auto& mut : threadLocalMutations) {
                updateMutations(bestMutations, {mut});
            }
        }
    };


    size_t readsPerThread = total / numThreads;
    size_t remainder = total % numThreads;
    std::vector<std::future<void>> futures;
    size_t start = 0;
    for (size_t t = 0; t < numThreads; ++t) {
        size_t end = start + readsPerThread + ((t < remainder) ? 1 : 0);
        futures.push_back(std::async(std::launch::async, worker, start, end));
        start = end;
    }

    while (counter < total) {
        std::cout << "Progress: " << (100.0 * counter / total) << "%\r" << std::flush;
        std::this_thread::sleep_for(std::chrono::milliseconds(500));
    }

    for (auto& future : futures) {
        future.get();
    }
    std::cout << "Progress: 100%\n";
}

/*void parsePairedReads(const std::vector<PairedReads>& pairedReads, const std::string& reference, size_t k,*/
/*                      const std::unordered_map<std::string, std::vector<size_t>>& index,*/
/*                        std::unordered_set<Mutation, MutationHash>& bestMutations)*/
/*    for (const auto& pr : pairedReads) {*/
/*        std::string forwardRead = pr.forward;*/
/*        std::string reverseRead = pr.reverse;*/
/**/
        /*if (forwardRead.length() >= k) {*/
        /*    auto candidates = findCandidatePositions(forwardRead, k, index);*/
        /*    std::unordered_set<mutation, mutationhash> forwardMutations;*/
        /*    for (const auto& pos : candidates) {*/
        /*        std::unordered_set<mutation, mutationhash> fwdTmp = smithWaterman(reference, forwardRead, pos);*/
        /*        forwardMutations.insert(fwdTmp.begin(), fwdTmp.end());*/
        /*    }*/
        /*    updatemutations(bestMutations, forwardMutations);*/
        /*}*/
        /**/
        /*if (reverseRead.length() >= k) {*/
        /*    auto reverseCandidates = findCandidatePositions(reverseRead, k, index);*/
        /*    std::unordered_set<Mutation, MutationHash> reverseMutations;*/
        /*    for (const auto& pos : reverseCandidates) {*/
        /*         std::unordered_set<Mutation, MutationHash> tmp = smithWaterman(reference, reverseRead, pos);*/
        /*         reverseMutations.insert(tmp.begin(), tmp.end());*/
        /*    }*/
        /*    updateMutations(bestMutations, reverseMutations);*/
        /*}*/
/*    }*/
/*}*/

void outputSortedMutations(const std::unordered_set<Mutation, MutationHash>& bestMutations, const std::string& outputPath) {
    std::vector<Mutation> sortedMutations(
        bestMutations.begin(), bestMutations.end()
    );

    std::sort(sortedMutations.begin(), sortedMutations.end(),
        [](const Mutation& a, const Mutation& b) {
            if (a.type != b.type) {
                return a.type > b.type;
            }
            if (a.coverage != b.coverage) {
                return a.coverage > b.coverage;
            }
            if (a.position != b.position) {
                return a.position < b.position; 
            }
            return a.score < b.score;
        });

    std::ofstream outFile(outputPath);
    if (!outFile.is_open()) {
        throw std::runtime_error("Could not open file for writing: " + outputPath);
    }

    for (const auto& mut : sortedMutations) {
        if (mut.coverage > 1 && mut.score > 140) {
            outFile << ">" << mut.toString() << " " + std::to_string(mut.score) + " " + std::to_string(mut.coverage) << "\n";
        }
    }

    outFile.close();
}

/*int main(int argc, char* argv[]) {*/
/*    if (argc < 3) {*/
/*        std::cerr << "Usage: " << argv[0]*/
/*                  << " <path_to_reference> <path_to_reads> [--k <value>] [--paired]" << std::endl;*/
/*        return 1;*/
/*    }*/
/**/
/*    std::string referencePath = argv[1];*/
/*    std::string readsPath = argv[2];*/
/*    size_t k = 28;*/
/*    bool paired = false;*/
/**/
/*    for (int i = 3; i < argc; ++i) {*/
/*        std::string arg = argv[i];*/
/**/
/*        if (arg == "--k") {*/
/*            if (i + 1 < argc) {*/
/*                k = std::stoi(argv[++i]);*/
/*            } else {*/
/*                std::cerr << "Error: --k requires a value." << std::endl;*/
/*                return 1;*/
/*            }*/
/*        } else if (arg == "--paired") {*/
/*            paired = true;*/
/*        } else {*/
/*            std::cerr << "Error: Unrecognized argument " << arg << std::endl;*/
/*            return 1;*/
/*        }*/
/*    }*/
/**/
/*    try {*/
/*        std::string reference = loadFastaFile(referencePath);*/
/**/
/*        // build index*/
/*        std::unordered_map<std::string, std::vector<size_t>> index;*/
/*        buildKmerIndex(reference, k, index);*/
/*        std::unordered_set<Mutation, MutationHash> bestMutations;*/
/**/
/*        // map reads*/
/*        if (!paired) {*/
/*            auto reads = loadReads(readsPath);*/
/*            for (const auto& read : reads) {*/
/*                auto candidates = findCandidatePositions(read, k, index);*/
/*                std::unordered_set<Mutation, MutationHash> mutations;*/
/*                for (const auto& pos : candidates) {*/
/*                    std::unordered_set<Mutation, MutationHash> tmp = smithWaterman(reference, read, pos);*/
/*                    mutations.insert(tmp.begin(), tmp.end());*/
/*                }*/
/*                updateMutations(bestMutations, mutations);*/
/*            }*/
/*        } else {*/
/*            auto pairedReads = loadPairedReads(readsPath);*/
/*            parsePairedReads(pairedReads, reference, k, index, bestMutations);*/
/*        }*/
/**/
/*        // output*/
/*        outputSortedMutations(bestMutations, "results/predictions.txt");*/
/**/
/*    } catch (const std::exception& e) {*/
/*        std::cerr << "Error: " << e.what() << std::endl;*/
/*        return 1;*/
/*    }*/
/**/
/*    return 0;*/
/*}*/
