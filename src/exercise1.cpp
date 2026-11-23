#include <algorithm>
#include <array>
#include <charconv>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <future>
#include <iostream>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#include "seed_alignment.h"

namespace {
namespace fs = std::filesystem;

constexpr std::string_view databaseMagic = "READMAPPER1";
constexpr unsigned defaultThreads = 4;
constexpr unsigned maxK = 12;

struct Options {
    fs::path db, inputs, read1, read2, inputDir, out;
    unsigned threads = defaultThreads;
};

void usage(std::ostream& out, std::string_view program, std::string_view command) {
    if (command == "build") {
        out << "Usage: " << program << " build --db DB --inputs FASTA_DIR [--threads THREADS]\n"
            << "  --db DB                   Required database output path\n"
            << "  --inputs FASTA_DIR        Required directory of reference .fasta files\n";
    } else if (command == "classify") {
        out << "Usage: " << program << " classify --db DB --read1 READ1 [--read2 READ2] --out OUTPUT [--threads THREADS]\n"
            << "       " << program << " classify --db DB --input-dir INPUT_DIR --out OUTPUT [--threads THREADS]\n"
            << "  -d, --db DB               Required database created by build\n"
            << "  -1, --read1 READ1         First FASTQ in explicit-file mode\n"
            << "  -2, --read2 READ2         Optional mate FASTQ\n"
            << "  -i, --input-dir INPUT_DIR Directory of FASTQ files with adjacent mates\n"
            << "  --out OUTPUT              Required assignment TSV path\n";
    } else {
        out << "Usage: " << program << " {build|classify} [--help]\n";
        return;
    }
    out << "  -j, --threads THREADS     Worker threads (default " << defaultThreads << ")\n"
        << "  -h, --help                Show this help\n";
}

Options parseOptions(int argc, char* argv[], bool build) {
    Options opts;
    std::unordered_map<std::string_view, fs::path*> paths{{"--db", &opts.db}};
    if (build) {
        paths.emplace("--inputs", &opts.inputs);
    } else {
        paths.insert({{"-d", &opts.db}, {"-1", &opts.read1}, {"--read1", &opts.read1},
                      {"-2", &opts.read2}, {"--read2", &opts.read2},
                      {"-i", &opts.inputDir}, {"--input-dir", &opts.inputDir}, {"--out", &opts.out}});
    }

    for (int i = 2; i < argc; ++i) {
        const std::string_view flag = argv[i];
        const auto path = paths.find(flag);
        const bool threadsFlag = flag == "-j" || flag == "--threads";
        if (path == paths.end() && !threadsFlag) {
            throw std::runtime_error("Unknown option " + std::string(flag));
        }
        if (++i == argc || std::string_view(argv[i]).starts_with("--")) {
            throw std::runtime_error("Missing value for " + std::string(flag));
        }
        const std::string_view value = argv[i];
        if (threadsFlag) {
            const auto end = value.data() + value.size();
            const auto result = std::from_chars(value.data(), end, opts.threads);
            if (result.ec != std::errc{} || result.ptr != end || opts.threads == 0) {
                throw std::runtime_error("--threads requires a positive integer");
            }
        } else {
            *path->second = value;
        }
    }

    if (opts.db.empty()) throw std::runtime_error("--db is required");
    if (build) {
        if (opts.inputs.empty()) throw std::runtime_error("--inputs is required");
    } else {
        if (opts.out.empty()) throw std::runtime_error("--out is required");
        if (opts.read1.empty() == opts.inputDir.empty() ||
            (!opts.read2.empty() && opts.read1.empty())) {
            throw std::runtime_error("Supply either --read1 [--read2] or --input-dir");
        }
    }
    return opts;
}

template <typename Work>
void parallelFor(size_t count, unsigned threads, const Work& work) {
    const size_t workers = std::min<size_t>(count, threads);
    if (workers <= 1) {
        for (size_t i = 0; i < count; ++i) work(i);
        return;
    }

    std::vector<std::future<void>> jobs;
    for (size_t worker = 0; worker < workers; ++worker) {
        jobs.push_back(std::async(std::launch::async, [&, worker] {
            for (size_t i = worker; i < count; i += workers) work(i);
        }));
    }
    for (auto& job : jobs) job.get();
}

std::vector<fs::path> filesWithExtensions(const fs::path& folder, bool fasta) {
    std::vector<fs::path> paths;
    for (const auto& entry : fs::directory_iterator(folder)) {
        const auto ext = entry.path().extension();
        if (entry.is_regular_file() &&
            (fasta ? ext == ".fasta" : ext == ".fastq" || ext == ".fq")) {
            paths.push_back(entry.path());
        }
    }
    std::sort(paths.begin(), paths.end());
    return paths;
}

bool readLine(std::istream& input, std::string& line) {
    if (!std::getline(input, line)) return false;
    if (!line.empty() && line.back() == '\r') line.pop_back();
    return true;
}

std::string loadReference(const fs::path& path) {
    std::ifstream input(path);
    std::string sequence, line;
    bool hasHeader = false;
    while (readLine(input, line)) {
        if (line.starts_with('>')) {
            if (!sequence.empty()) sequence += 'N';
            hasHeader = true;
        } else if (!line.empty()) {
            if (!hasHeader) break;
            for (const char base : line) {
                if (base != ' ' && base != '\t') sequence += base;
            }
        }
    }
    if (!input.eof() || input.bad() || sequence.empty()) {
        throw std::runtime_error("Could not read reference " + path.string());
    }
    return sequence;
}

void writeNumber(std::ostream& out, uint64_t value) {
    for (unsigned shift = 0; shift < 64; shift += 8) {
        out.put(static_cast<char>((value >> shift) & 0xff));
    }
}

uint64_t readNumber(std::istream& in) {
    uint64_t value = 0;
    for (unsigned shift = 0; shift < 64; shift += 8) {
        const int byte = in.get();
        if (byte == std::char_traits<char>::eof()) throw std::runtime_error("Truncated database");
        value |= static_cast<uint64_t>(byte) << shift;
    }
    return value;
}

void writeString(std::ostream& out, const std::string& value) {
    writeNumber(out, value.size());
    out.write(value.data(), value.size());
}

std::string readString(std::istream& in) {
    const uint64_t size = readNumber(in);
    std::string result;
    // Check for truncation as we read, without allocating the full claimed size up front.
    std::array<char, 65536> buffer;
    for (uint64_t offset = 0; offset < size;) {
        const auto chunk = std::min<uint64_t>(buffer.size(), size - offset);
        if (!in.read(buffer.data(), chunk)) throw std::runtime_error("Truncated database");
        result.append(buffer.data(), chunk);
        offset += chunk;
    }
    return result;
}

void buildDatabase(const Options& opts) {
    const auto paths = filesWithExtensions(opts.inputs, true);
    if (paths.empty()) throw std::runtime_error("No .fasta files in " + opts.inputs.string());

    std::ofstream out(opts.db, std::ios::binary);
    if (!out) throw std::runtime_error("Could not open " + opts.db.string());
    out << databaseMagic;
    writeNumber(out, paths.size());
    for (size_t start = 0; start < paths.size();) {
        const size_t count = std::min<size_t>(opts.threads, paths.size() - start);
        std::vector<std::string> sequences(count);
        parallelFor(count, opts.threads, [&](size_t i) {
            sequences[i] = loadReference(paths[start + i]);
        });
        for (size_t i = 0; i < count; ++i) {
            writeString(out, paths[start + i].stem().string());
            writeString(out, sequences[i]);
        }
        if (!out) throw std::runtime_error("Could not write " + opts.db.string());
        start += count;
    }
    out.close();
    if (!out) throw std::runtime_error("Could not finish writing " + opts.db.string());
}

struct Read {
    std::string name, sequence;
};

struct ReadGroup {
    Read first;
    std::optional<Read> mate;
};

class FastqReader {
public:
    explicit FastqReader(const fs::path& path) : path(path), input(path) {
        if (!input) throw std::runtime_error("Could not open " + path.string());
    }

    bool next(Read& read) {
        std::string line;
        if (!readLine(input, line)) {
            if (input.eof() && !input.bad()) return false;
            invalid();
        }
        if (!line.starts_with('@')) invalid();
        const std::string_view header(line.data() + 1, line.size() - 1);
        read.name = header.substr(0, header.find_first_of(" \t"));
        if (read.name.empty()) invalid();

        read.sequence.clear();
        while (readLine(input, line) && !line.starts_with('+')) read.sequence += line;
        if (!input || read.sequence.empty()) invalid();

        size_t qualityLength = 0;
        while (qualityLength < read.sequence.size() && readLine(input, line)) {
            qualityLength += line.size();
        }
        if (qualityLength != read.sequence.size()) invalid();
        return true;
    }

private:
    [[noreturn]] void invalid() const {
        throw std::runtime_error("Malformed FASTQ record in " + path.string());
    }

    fs::path path;
    std::ifstream input;
};

std::string_view mateKey(std::string_view name) {
    if (name.ends_with("/1") || name.ends_with("/2")) name.remove_suffix(2);
    return name;
}

bool matchingMates(const Read& first, const Read& second) {
    return first.name == second.name ||
           (mateKey(first.name) == mateKey(second.name) &&
            first.name.size() == second.name.size());
}

std::vector<ReadGroup> loadReads(const Options& opts) {
    std::vector<ReadGroup> groups;
    if (!opts.inputDir.empty()) {
        for (const auto& path : filesWithExtensions(opts.inputDir, false)) {
            FastqReader input(path);
            std::optional<Read> pending;
            for (Read read; input.next(read);) {
                if (pending && matchingMates(*pending, read)) {
                    groups.push_back({std::move(*pending), std::move(read)});
                    pending.reset();
                } else {
                    if (pending) groups.push_back({std::move(*pending), {}});
                    pending = std::move(read);
                }
            }
            if (pending) groups.push_back({std::move(*pending), {}});
        }
    } else {
        FastqReader input(opts.read1);
        for (Read read; input.next(read);) groups.push_back({std::move(read), {}});
        if (!opts.read2.empty()) {
            std::unordered_map<std::string_view, size_t> firstByName;
            for (size_t i = 0; i < groups.size(); ++i) {
                firstByName.emplace(mateKey(groups[i].first.name), i);
            }

            FastqReader mates(opts.read2);
            std::vector<Read> unmatched;
            for (Read read; mates.next(read);) {
                const auto found = firstByName.find(mateKey(read.name));
                if (found != firstByName.end() && matchingMates(groups[found->second].first, read)) {
                    groups[found->second].mate = std::move(read);
                    firstByName.erase(found);
                } else {
                    unmatched.push_back(std::move(read));
                }
            }
            // firstByName borrows the names in groups, so append only after the lookup is done.
            firstByName.clear();
            for (auto& read : unmatched) groups.push_back({std::move(read), {}});
        }
    }

    std::unordered_set<std::string_view> names;
    auto checkName = [&](const std::string& name) {
        if (!names.insert(name).second) throw std::runtime_error("Duplicate read name " + name);
    };
    for (const auto& group : groups) {
        checkName(group.first.name);
        if (group.mate && group.mate->name != group.first.name) checkName(group.mate->name);
    }
    return groups;
}

unsigned baseCode(char base) {
    switch (base) {
        case 'a': case 'A': return 0;
        case 'c': case 'C': return 1;
        case 'g': case 'G': return 2;
        case 't': case 'T': return 3;
        default: return 4;
    }
}

template <typename Visit>
void forEachKmer(std::string_view sequence, unsigned k, const Visit& visit) {
    const uint32_t mask = (1u << (2 * k)) - 1;
    uint32_t forward = 0, reverse = 0;
    unsigned valid = 0;
    for (const char base : sequence) {
        const unsigned code = baseCode(base);
        if (code == 4) {
            valid = 0;
            continue;
        }
        forward = ((forward << 2) | code) & mask;
        reverse = (reverse >> 2) | ((3u - code) << (2 * (k - 1)));
        if (valid < k) ++valid;
        if (valid == k) visit(std::min(forward, reverse));
    }
}

struct Kmer {
    unsigned length;
    uint32_t code;
};

void collectKmers(const Read& read, std::vector<Kmer>& kmers) {
    unsigned longest = 0, current = 0;
    for (const char base : read.sequence) {
        current = baseCode(base) == 4 ? 0 : current + 1;
        longest = std::max(longest, current);
        if (longest == maxK) break;
    }
    if (longest > 0) {
        forEachKmer(read.sequence, longest, [&](uint32_t code) {
            kmers.push_back({longest, code});
        });
    }
}

struct ReferenceHit {
    size_t genome;
    size_t occurrences;
};

using HitIndex = std::array<std::unordered_map<uint32_t, std::vector<ReferenceHit>>, maxK + 1>;

char normalizedBase(char base) {
    return "ACGTN"[baseCode(base)];
}

struct AlignmentRead {
    std::string forward, reverse;

    explicit AlignmentRead(std::string_view sequence = {}) : forward(sequence), reverse(sequence) {
        for (size_t i = 0; i < sequence.size(); ++i) {
            forward[i] = normalizedBase(sequence[i]);
            reverse[sequence.size() - 1 - i] = "TGCAN"[baseCode(sequence[i])];
        }
    }
};

struct AlignmentGroup {
    size_t groupIndex;
    std::array<AlignmentRead, 2> reads;
};

void resolveTies(std::istream& db, const std::vector<std::streampos>& offsets,
                 const std::vector<ReadGroup>& groups,
                 const std::vector<std::vector<size_t>>& candidates,
                 std::vector<size_t>& assignments, unsigned threads) {
    if (offsets.size() < 2) return;

    std::vector<AlignmentGroup> alignmentGroups;
    for (size_t i = 0; i < groups.size(); ++i) {
        if (candidates[i].size() == 1) continue;
        const auto& group = groups[i];
        const std::string_view mate = group.mate ? std::string_view(group.mate->sequence) : std::string_view{};
        if (std::max(group.first.sequence.size(), mate.size()) >= defaultSeedLength) {
            alignmentGroups.push_back({i, {AlignmentRead(group.first.sequence), AlignmentRead(mate)}});
        }
    }

    // Seeds borrow the normalized read strings. Keep those strings stable during lookup.
    SeedSet wanted;
    std::vector<std::vector<size_t>> byGenome(offsets.size());
    std::vector<size_t> unmapped;
    for (size_t i = 0; i < alignmentGroups.size(); ++i) {
        const auto& group = alignmentGroups[i];
        bool hasSeed = false;
        for (const auto& read : group.reads) {
            for (const std::string_view strand : {std::string_view(read.forward), std::string_view(read.reverse)}) {
                for (size_t pos = 0; pos + defaultSeedLength <= strand.size(); ++pos) {
                    const auto seed = strand.substr(pos, defaultSeedLength);
                    if (seed.find('N') == std::string_view::npos) {
                        wanted.insert(seed);
                        hasSeed = true;
                    }
                }
            }
        }
        if (!hasSeed) continue;
        const auto& tied = candidates[group.groupIndex];
        if (tied.empty()) {
            unmapped.push_back(i);
        } else {
            for (const size_t genome : tied) byGenome[genome].push_back(i);
        }
    }
    if (wanted.empty()) return;

    struct Job {
        size_t genome;
        std::string sequence;
        std::vector<std::pair<size_t, int>> scores;
    };

    std::vector<int> bestScores(groups.size());
    for (size_t genome = 0; genome < offsets.size();) {
        std::vector<Job> jobs;
        for (; genome < offsets.size() && jobs.size() < threads; ++genome) {
            if (byGenome[genome].empty() && unmapped.empty()) continue;
            db.seekg(offsets[genome]);
            jobs.push_back({genome, readString(db), {}});
        }
        parallelFor(jobs.size(), threads, [&](size_t i) {
            auto& job = jobs[i];
            std::transform(job.sequence.begin(), job.sequence.end(), job.sequence.begin(), normalizedBase);
            SeedIndex index;
            buildSeedIndex(job.sequence, defaultSeedLength, index, &wanted);
            if (index.empty()) return;

            for (const auto* reads : {&byGenome[job.genome], &unmapped}) {
                for (const size_t readIndex : *reads) {
                    const auto& group = alignmentGroups[readIndex];
                    int score = 0;
                    for (const auto& read : group.reads) {
                        score += bestSeededAlignmentScore(job.sequence, read.forward, read.reverse,
                                                          index, defaultSeedLength);
                    }
                    if (score > 0) job.scores.emplace_back(group.groupIndex, score);
                }
            }
        });

        for (const auto& job : jobs) {
            for (const auto& [read, score] : job.scores) {
                if (score > bestScores[read]) {
                    bestScores[read] = score;
                    assignments[read] = job.genome;
                }
            }
        }
    }
}

void classify(const Options& opts) {
    const auto groups = loadReads(opts);
    std::vector<std::vector<Kmer>> queries(groups.size());
    parallelFor(groups.size(), opts.threads, [&](size_t i) {
        collectKmers(groups[i].first, queries[i]);
        if (groups[i].mate) collectKmers(*groups[i].mate, queries[i]);
    });

    // As in the original classifier, only keep reference hits for k-mers in the reads.
    HitIndex hits;
    std::array<std::vector<bool>, maxK + 1> wanted;
    for (const auto& query : queries) {
        for (const auto kmer : query) {
            hits[kmer.length].try_emplace(kmer.code);
        }
    }
    for (unsigned k = 1; k <= maxK; ++k) {
        if (hits[k].empty()) continue;
        wanted[k].resize(1u << (2 * k));
        for (const auto& entry : hits[k]) wanted[k][entry.first] = true;
    }

    std::ifstream db(opts.db, std::ios::binary);
    std::string magic(databaseMagic.size(), '\0');
    if (!db.read(magic.data(), magic.size()) || magic != databaseMagic) {
        throw std::runtime_error("Could not read database " + opts.db.string());
    }
    const uint64_t genomeCount = readNumber(db);
    if (genomeCount == 0) throw std::runtime_error("Database has no references");

    std::vector<std::string> genomes;
    std::vector<std::streampos> offsets;
    using KmerCounts = std::array<std::unordered_map<uint32_t, size_t>, maxK + 1>;
    for (uint64_t start = 0; start < genomeCount;) {
        const size_t count = std::min<uint64_t>(opts.threads, genomeCount - start);
        std::vector<std::string> sequences(count);
        for (auto& sequence : sequences) {
            genomes.push_back(readString(db));
            offsets.push_back(db.tellg());
            sequence = readString(db);
        }
        std::vector<KmerCounts> referenceCounts(count);
        parallelFor(count, opts.threads, [&](size_t i) {
            for (unsigned k = 1; k <= maxK; ++k) {
                if (wanted[k].empty()) continue;
                auto& counts = referenceCounts[i][k];
                forEachKmer(sequences[i], k, [&](uint32_t code) {
                    if (wanted[k][code]) ++counts[code];
                });
            }
        });
        for (size_t i = 0; i < count; ++i) {
            for (unsigned k = 1; k <= maxK; ++k) {
                for (const auto& [code, occurrences] : referenceCounts[i][k]) {
                    hits[k].at(code).push_back({start + i, occurrences});
                }
            }
        }
        start += count;
    }

    std::vector<size_t> assignments(groups.size());
    std::vector<std::vector<size_t>> candidates(groups.size());
    parallelFor(groups.size(), opts.threads, [&](size_t i) {
        // Rank by the number of shared k-mers, then their reference abundance.
        using Score = std::pair<size_t, size_t>;
        std::unordered_map<size_t, Score> scores;
        for (const auto kmer : queries[i]) {
            for (const auto& hit : hits[kmer.length].at(kmer.code)) {
                auto& [matches, abundance] = scores[hit.genome];
                ++matches;
                abundance += hit.occurrences;
            }
        }

        Score best{};
        auto& tied = candidates[i];
        for (const auto& [genome, score] : scores) {
            if (score > best) {
                best = score;
                tied.clear();
            }
            if (score == best) tied.push_back(genome);
        }
        if (!tied.empty()) assignments[i] = *std::min_element(tied.begin(), tied.end());
    });
    resolveTies(db, offsets, groups, candidates, assignments, opts.threads);

    std::ofstream out(opts.out);
    if (!out) throw std::runtime_error("Could not open " + opts.out.string());
    for (size_t i = 0; i < groups.size(); ++i) {
        const auto& group = groups[i];
        const auto& genome = genomes[assignments[i]];
        out << '>' << group.first.name << '\t' << genome << '\n';
        if (group.mate && group.mate->name != group.first.name) {
            out << '>' << group.mate->name << '\t' << genome << '\n';
        }
    }
    out.close();
    if (!out) throw std::runtime_error("Could not finish writing " + opts.out.string());
}
} // namespace

int main(int argc, char* argv[]) {
    const std::string_view command = argc > 1 ? argv[1] : "";
    if (command == "--help" || command == "-h") {
        usage(std::cout, argv[0], {});
        return 0;
    }
    if (command != "build" && command != "classify") {
        usage(std::cerr, argv[0], {});
        return 1;
    }
    if (argc == 3 && (std::string_view(argv[2]) == "--help" || std::string_view(argv[2]) == "-h")) {
        usage(std::cout, argv[0], command);
        return 0;
    }

    try {
        const bool build = command == "build";
        const auto opts = parseOptions(argc, argv, build);
        if (build) buildDatabase(opts);
        else classify(opts);
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
