#include <algorithm>
#include <array>
#include <charconv>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <future>
#include <iostream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#include <unistd.h>
#include <zlib.h>

namespace {
namespace fs = std::filesystem;
using Taxid = uint32_t;
using Taxon = uint32_t; // Index into the database's compact taxonomy. Zero means no hit.
constexpr std::string_view databaseMagic = "TAXAMAPPER2";
constexpr size_t shardCount = 256;
constexpr unsigned defaultThreads = 4;
constexpr Taxid rootTaxid = 1;
constexpr Taxid humanTaxid = 9606;

struct Options {
    fs::path db, inputs, accessionMap, nodes, names, read, out;
    unsigned threads = defaultThreads;
    unsigned k = 19;
    unsigned sampleBits = 2;
    unsigned minHits = 1;
};

void usage(std::ostream& out, std::string_view command) {
    if (command == "build") {
        out << "Usage: run build --db DB --inputs FASTA_DIR --accession2taxid MAP --nodes NODES --names NAMES"
               " [--threads THREADS] [--k K] [--sample-bits BITS]\n"
            << "  --db DB                 Database output file\n"
            << "  --inputs FASTA_DIR      Directory containing .fna files\n"
            << "  --accession2taxid MAP   Versioned accession to taxid TSV\n"
            << "  --nodes NODES           NCBI nodes.dmp\n"
            << "  --names NAMES           NCBI names.dmp\n"
            << "  --k K                   K-mer length (1–32, default 19)\n"
            << "  --sample-bits BITS      Keep hashes with BITS zero low bits (0–12, default 2)\n";
    } else if (command == "classify") {
        out << "Usage: run classify --db DB --read1 READ1 --out OUTPUT [--threads THREADS] [--min-hits COUNT]\n"
            << "  -d, --db DB             Database created by build\n"
            << "  -1, --read1 READ1       FASTQ file, optionally gzip-compressed\n"
            << "  --out OUTPUT            Taxid assignment TSV\n"
            << "  --min-hits COUNT        Minimum distinct indexed k-mers (default 1)\n";
    } else {
        out << "Usage: run {build|classify} [--help]\n";
        return;
    }
    out << "  -j, --threads THREADS   Worker threads (default " << defaultThreads << ")\n"
        << "  -h, --help              Show this help\n";
}

uint32_t parseNumber(std::string_view value, std::string_view field) {
    uint32_t number = 0;
    const auto end = value.data() + value.size();
    const auto result = std::from_chars(value.data(), end, number);
    if (result.ec != std::errc{} || result.ptr != end) {
        throw std::runtime_error("Invalid decimal value for " + std::string(field));
    }
    return number;
}

Options parseOptions(int argc, char* argv[], bool build) {
    Options opts;
    std::unordered_map<std::string_view, fs::path*> paths{{"--db", &opts.db}};
    if (build) {
        paths.insert({{"--inputs", &opts.inputs}, {"--accession2taxid", &opts.accessionMap},
                      {"--nodes", &opts.nodes}, {"--names", &opts.names}});
    } else {
        paths.insert({{"-d", &opts.db}, {"-1", &opts.read}, {"--read1", &opts.read}, {"--out", &opts.out}});
    }

    for (int i = 2; i < argc; ++i) {
        const std::string_view flag = argv[i];
        const auto path = paths.find(flag);
        if (++i == argc || std::string_view(argv[i]).starts_with('-')) {
            throw std::runtime_error("Missing value for " + std::string(flag));
        }
        const std::string_view value = argv[i];
        if (path != paths.end()) *path->second = value;
        else if (flag == "-j" || flag == "--threads") opts.threads = parseNumber(value, flag);
        else if (build && flag == "--k") opts.k = parseNumber(value, flag);
        else if (build && flag == "--sample-bits") opts.sampleBits = parseNumber(value, flag);
        else if (!build && flag == "--min-hits") opts.minHits = parseNumber(value, flag);
        else throw std::runtime_error("Unknown option " + std::string(flag));
    }

    if (opts.db.empty()) throw std::runtime_error("--db is required");
    if (build && (opts.inputs.empty() || opts.accessionMap.empty() || opts.nodes.empty() || opts.names.empty())) {
        throw std::runtime_error("Build requires --inputs, --accession2taxid, --nodes, and --names");
    }
    if (!build && (opts.read.empty() || opts.out.empty())) {
        throw std::runtime_error("Classify requires --read1 and --out");
    }
    if (opts.threads == 0 || opts.minHits == 0 || opts.k == 0 || opts.k > 32 || opts.sampleBits > 12) {
        throw std::runtime_error("Expected positive thread and hit counts, 1 <= k <= 32, and 0 <= sample-bits <= 12");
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

std::ifstream inputFile(const fs::path& path) {
    std::ifstream input(path, std::ios::binary);
    if (!input) throw std::runtime_error("Could not open " + path.string());
    return input;
}

bool readLine(std::istream& input, std::string& line) {
    if (!std::getline(input, line)) return false;
    if (!line.empty() && line.back() == '\r') line.pop_back();
    return true;
}

std::string_view identifier(std::string_view header) {
    constexpr std::string_view whitespace = " \t\r\n\f\v";
    const auto start = header.find_first_not_of(whitespace);
    if (start == std::string_view::npos) return {};
    header.remove_prefix(start);
    return header.substr(0, header.find_first_of(whitespace));
}

struct Node {
    Taxid taxid;
    Taxon parent;
    uint32_t depth;
};

using Taxonomy = std::vector<Node>;

Taxon lca(const Taxonomy& nodes, Taxon a, Taxon b) {
    if (a == 0 || a == b) return b;
    if (b == 0) return a;
    while (nodes[a].depth > nodes[b].depth) a = nodes[a].parent;
    while (nodes[b].depth > nodes[a].depth) b = nodes[b].parent;
    while (a != b) {
        a = nodes[a].parent;
        b = nodes[b].parent;
    }
    return a;
}

struct ReferenceTaxonomy {
    Taxonomy nodes;
    std::unordered_map<std::string, Taxon> byAccession;
};

ReferenceTaxonomy loadReferenceTaxonomy(const Options& opts) {
    auto names = inputFile(opts.names); // Names are supplied by the CLI. Output uses numeric IDs.
    auto input = inputFile(opts.nodes);
    std::unordered_map<Taxid, Taxid> parents;
    std::string line;
    constexpr std::string_view separator = "\t|\t";
    while (readLine(input, line)) {
        const auto first = line.find(separator);
        const auto second = first == std::string::npos ? first : line.find(separator, first + separator.size());
        if (second == std::string::npos) throw std::runtime_error("Malformed nodes.dmp row");
        const std::string_view row(line);
        const Taxid taxid = parseNumber(row.substr(0, first), "nodes.dmp taxid");
        const Taxid parent = parseNumber(row.substr(first + separator.size(), second - first - separator.size()),
                                         "nodes.dmp parent");
        if (taxid == 0 || parent == 0 || !parents.emplace(taxid, parent).second) {
            throw std::runtime_error("Invalid or duplicate taxid in nodes.dmp");
        }
    }
    if (input.bad() || !parents.contains(1) || parents.at(1) != 1) {
        throw std::runtime_error("nodes.dmp must contain the self-parented NCBI root");
    }

    ReferenceTaxonomy result{{{0, 0, 0}, {1, 1, 0}}, {}};
    std::unordered_map<Taxid, Taxon> compact{{1, 1}};
    auto taxonFor = [&](Taxid taxid) {
        std::vector<Taxid> lineage;
        std::unordered_set<Taxid> seen;
        auto known = compact.find(taxid);
        while (known == compact.end()) {
            if (!parents.contains(taxid) || !seen.insert(taxid).second) return Taxon{0};
            lineage.push_back(taxid);
            taxid = parents.at(taxid);
            known = compact.find(taxid);
        }
        Taxon parent = known->second;
        for (auto id = lineage.rbegin(); id != lineage.rend(); ++id) {
            const auto node = static_cast<Taxon>(result.nodes.size());
            result.nodes.push_back({*id, parent, result.nodes[parent].depth + 1});
            compact.emplace(*id, node);
            parent = node;
        }
        return parent;
    };

    auto map = inputFile(opts.accessionMap);
    if (!readLine(map, line) || line != "accession.version\ttaxid") {
        throw std::runtime_error("Expected accession.version and taxid columns in the accession map");
    }
    size_t unresolved = 0;
    while (readLine(map, line)) {
        const auto tab = line.find('\t');
        if (tab == std::string::npos || tab == 0) throw std::runtime_error("Malformed accession map row");
        const Taxid taxid = parseNumber(std::string_view(line).substr(tab + 1), "accession map taxid");
        const Taxon taxon = taxonFor(taxid);
        if (taxon == 0) {
            ++unresolved;
            continue;
        }
        const auto [entry, inserted] = result.byAccession.emplace(line.substr(0, tab), taxon);
        if (!inserted && entry->second != taxon) throw std::runtime_error("Conflicting accession map rows");
    }
    if (map.bad()) throw std::runtime_error("Could not finish reading the accession map");
    if (unresolved) std::cerr << "Skipped " << unresolved << " accession mappings without a complete lineage\n";
    return result;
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

// Each step is a permutation of uint64_t, so different canonical k-mers have different keys.
uint64_t mix(uint64_t value) {
    value = (value ^ (value >> 30)) * UINT64_C(0xbf58476d1ce4e5b9);
    value = (value ^ (value >> 27)) * UINT64_C(0x94d049bb133111eb);
    return value ^ (value >> 31);
}

template <typename Visit>
void forEachKey(std::string_view sequence, unsigned k, unsigned sampleBits, const Visit& visit) {
    const uint64_t kmerMask = UINT64_MAX >> (64 - 2 * k);
    const uint64_t sampleMask = (uint64_t{1} << sampleBits) - 1;
    uint64_t forward = 0, reverse = 0;
    unsigned valid = 0;
    for (const char base : sequence) {
        const unsigned code = baseCode(base);
        if (code == 4) {
            valid = 0;
            continue;
        }
        forward = ((forward << 2) | code) & kmerMask;
        reverse = (reverse >> 2) | (uint64_t{3u - code} << (2 * (k - 1)));
        if (valid < k) ++valid;
        if (valid == k) {
            const auto key = mix(std::min(forward, reverse));
            if ((key & sampleMask) == 0) visit(key);
        }
    }
}

struct Entry {
    uint64_t key;
    Taxon taxon;
    uint32_t reserved = 0;
};
static_assert(sizeof(Entry) == 16);
static_assert(sizeof(Node) == 12);
using Shards = std::array<std::vector<Entry>, shardCount>;

size_t shardFor(uint64_t key) {
    return key >> 56;
}

struct Chunk {
    Taxon taxon;
    std::string sequence;
};

void indexReferences(const Options& opts, const ReferenceTaxonomy& references, Shards& shards) {
    constexpr size_t chunkSize = 2 * 1024 * 1024;
    constexpr size_t batchSize = 64 * 1024 * 1024;
    constexpr size_t batchRecords = 8192;
    std::vector<fs::path> paths;
    for (const auto& entry : fs::directory_iterator(opts.inputs)) {
        if (entry.is_regular_file() && entry.path().extension() == ".fna") paths.push_back(entry.path());
    }
    if (paths.empty()) throw std::runtime_error("No .fna files in " + opts.inputs.string());
    std::sort(paths.begin(), paths.end());

    std::vector<Chunk> chunks;
    size_t batchBases = 0;
    auto flush = [&] {
        const size_t workers = std::min<size_t>(opts.threads, chunks.size());
        if (workers == 0) return;
        std::vector<Shards> local(workers);
        parallelFor(workers, opts.threads, [&](size_t worker) {
            for (size_t i = worker; i < chunks.size(); i += workers) {
                const auto& [taxon, sequence] = chunks[i];
                forEachKey(sequence, opts.k, opts.sampleBits, [&](uint64_t key) {
                    local[worker][shardFor(key)].push_back({key, taxon});
                });
            }
        });

        parallelFor(shards.size(), opts.threads, [&](size_t shard) {
            auto& target = shards[shard];
            for (const auto& worker : local) {
                const auto& entries = worker[shard];
                target.insert(target.end(), entries.begin(), entries.end());
            }
        });
        chunks.clear();
        batchBases = 0;
    };

    for (const auto& path : paths) {
        auto input = inputFile(path);
        std::string sequence, line;
        Taxon taxon = 0;
        bool hasHeader = false;
        auto add = [&](std::string_view bases) {
            if (bases.size() < opts.k) return;
            chunks.push_back({taxon, std::string(bases)});
            batchBases += bases.size();
            if (batchBases >= batchSize || chunks.size() >= batchRecords) flush();
        };
        while (readLine(input, line)) {
            if (line.starts_with('>')) {
                add(sequence);
                sequence.clear();
                const auto accession = identifier(std::string_view(line).substr(1));
                if (accession.empty()) throw std::runtime_error("Empty FASTA header in " + path.string());
                const auto found = references.byAccession.find(std::string(accession));
                taxon = found == references.byAccession.end() ? 0 : found->second;
                hasHeader = true;
            } else if (!line.empty()) {
                if (!hasHeader) throw std::runtime_error("Expected FASTA header in " + path.string());
                if (taxon == 0) continue;
                for (const char base : line) {
                    if (base == ' ' || base == '\t') continue;
                    sequence.push_back(base);
                    if (sequence.size() == chunkSize) {
                        add(sequence);
                        // Keep boundary-spanning k-mers while emitting each start once.
                        sequence.erase(0, sequence.size() - (opts.k - 1));
                    }
                }
            }
        }
        if (input.bad() || !hasHeader) throw std::runtime_error("Could not read FASTA " + path.string());
        add(sequence);
    }
    flush();

    parallelFor(shards.size(), opts.threads, [&](size_t i) {
        auto& entries = shards[i];
        std::sort(entries.begin(), entries.end(), [](const Entry& a, const Entry& b) { return a.key < b.key; });
        size_t unique = 0;
        for (const Entry entry : entries) {
            if (unique && entries[unique - 1].key == entry.key) {
                auto& stored = entries[unique - 1].taxon;
                stored = lca(references.nodes, stored, entry.taxon);
            } else {
                entries[unique++] = entry;
            }
        }
        entries.resize(unique);
    });
}

template <typename T>
void writeValues(std::ostream& out, const T* data, size_t count) {
    if (count) out.write(reinterpret_cast<const char*>(data), count * sizeof(T));
}

template <typename T>
void readValues(std::istream& in, T* data, size_t count) {
    if (count && !in.read(reinterpret_cast<char*>(data), count * sizeof(T))) {
        throw std::runtime_error("Truncated taxonomy database");
    }
}

template <typename Write>
void writeAtomic(const fs::path& path, const Write& write) {
    std::string temporary = path.string() + ".XXXXXX";
    const int fd = mkstemp(temporary.data());
    if (fd < 0) throw std::runtime_error("Could not create output for " + path.string());
    close(fd);
    try {
        std::ofstream out(temporary, std::ios::binary);
        out.exceptions(std::ios::badbit | std::ios::failbit);
        write(out);
        out.close();
        fs::rename(temporary, path);
    } catch (...) {
        std::error_code ignored;
        fs::remove(temporary, ignored);
        throw;
    }
}

void buildDatabase(const Options& opts) {
    const auto refs = loadReferenceTaxonomy(opts);
    Shards shards;
    indexReferences(opts, refs, shards);
    writeAtomic(opts.db, [&](std::ostream& out) {
        out << databaseMagic;
        const uint32_t settings[]{opts.k, opts.sampleBits, static_cast<uint32_t>(refs.nodes.size())};
        writeValues(out, settings, std::size(settings));
        writeValues(out, refs.nodes.data(), refs.nodes.size());
        for (const auto& shard : shards) {
            const uint64_t size = shard.size();
            writeValues(out, &size, 1);
            writeValues(out, shard.data(), size);
        }
    });
}

struct Database {
    unsigned k, sampleBits;
    Taxonomy nodes;
    Shards shards;

    explicit Database(const fs::path& path) {
        auto input = inputFile(path);
        uint64_t remaining = fs::file_size(path);
        auto read = [&](auto* data, uint64_t count) {
            if (count > remaining / sizeof(*data)) throw std::runtime_error("Truncated taxonomy database");
            readValues(input, data, count);
            remaining -= count * sizeof(*data);
        };

        std::string magic(databaseMagic.size(), '\0');
        read(magic.data(), magic.size());
        if (magic != databaseMagic) throw std::runtime_error("Expected a taxa-mapper database");
        uint32_t settings[3]{};
        read(settings, std::size(settings));
        k = settings[0];
        sampleBits = settings[1];
        if (k == 0 || k > 32 || sampleBits > 12 || settings[2] < 2 || settings[2] > remaining / sizeof(Node)) {
            throw std::runtime_error("Invalid database settings");
        }
        nodes.resize(settings[2]);
        read(nodes.data(), nodes.size());
        if (nodes[1].taxid != 1 || nodes[1].parent != 1 || nodes[1].depth != 0) {
            throw std::runtime_error("Invalid database taxonomy root");
        }
        for (size_t i = 2; i < nodes.size(); ++i) {
            const auto& node = nodes[i];
            if (!node.taxid || !node.parent || node.parent >= i || node.depth != nodes[node.parent].depth + 1) {
                throw std::runtime_error("Invalid database taxonomy node");
            }
        }
        for (auto& shard : shards) {
            uint64_t count = 0;
            read(&count, 1);
            if (count > remaining / sizeof(Entry)) throw std::runtime_error("Truncated taxonomy database");
            shard.resize(count);
            read(shard.data(), count);
        }
        if (remaining != 0) throw std::runtime_error("Unexpected data at the end of the database");
    }

    Taxon lookup(uint64_t key) const {
        const auto& entries = shards[shardFor(key)];
        const auto found = std::lower_bound(entries.begin(), entries.end(), key,
                                            [](const Entry& entry, uint64_t value) { return entry.key < value; });
        if (found == entries.end() || found->key != key) return 0;
        if (found->taxon >= nodes.size()) throw std::runtime_error("Invalid database index entry");
        return found->taxon;
    }
};

struct Read {
    std::string name, sequence;
};

class FastqReader {
public:
    explicit FastqReader(const fs::path& path) : path(path), input(gzopen(path.c_str(), "rb")) {
        if (!input) throw std::runtime_error("Could not open " + path.string());
    }

    ~FastqReader() { gzclose(input); }
    FastqReader(const FastqReader&) = delete;
    FastqReader& operator=(const FastqReader&) = delete;

    bool next(Read& read) {
        std::string line;
        if (!nextLine(line)) return false;
        if (!line.starts_with('@')) invalid();
        read.name = identifier(std::string_view(line).substr(1));
        if (read.name.empty()) invalid();

        read.sequence.clear();
        while (nextLine(line) && !line.starts_with('+')) read.sequence += line;
        if (!line.starts_with('+') || read.sequence.empty()) invalid();

        size_t qualityLength = 0;
        while (qualityLength < read.sequence.size() && nextLine(line)) qualityLength += line.size();
        if (qualityLength != read.sequence.size()) invalid();
        return true;
    }

private:
    bool nextLine(std::string& line) {
        line.clear();
        std::array<char, 4096> buffer;
        bool present = false;
        while (gzgets(input, buffer.data(), static_cast<int>(buffer.size()))) {
            present = true;
            line += buffer.data();
            if (line.ends_with('\n')) {
                line.pop_back();
                break;
            }
        }
        int code = Z_OK;
        gzerror(input, &code);
        if (code != Z_OK && code != Z_STREAM_END) {
            throw std::runtime_error("Could not decompress " + path.string());
        }
        if (line.ends_with('\r')) line.pop_back();
        return present;
    }

    [[noreturn]] void invalid() const {
        throw std::runtime_error("Malformed FASTQ record in " + path.string());
    }

    fs::path path;
    gzFile input;
};

Taxid assignRead(const Database& db, const Read& read, unsigned minHits) {
    std::unordered_map<Taxon, unsigned> votes;
    std::unordered_set<uint64_t> matched;
    forEachKey(read.sequence, db.k, db.sampleBits, [&](uint64_t key) {
        const Taxon taxon = db.lookup(key);
        if (taxon && matched.insert(key).second) ++votes[taxon];
    });
    if (matched.size() < minHits) return rootTaxid;

    Taxon best = 0;
    unsigned bestScore = 0;
    bool humanTiedForBest = false;
    for (const auto& [taxon, count] : votes) {
        // A candidate can draw evidence from every hit on its lineage.
        unsigned score = count;
        for (Taxon ancestor = taxon; ancestor != 1;) {
            ancestor = db.nodes[ancestor].parent;
            if (const auto found = votes.find(ancestor); found != votes.end()) score += found->second;
        }
        const bool isHuman = db.nodes[taxon].taxid == humanTaxid;
        if (score > bestScore) {
            bestScore = score;
            best = taxon;
            humanTiedForBest = isHuman;
        } else if (score == bestScore) {
            best = lca(db.nodes, best, taxon);
            humanTiedForBest |= isHuman;
        }
    }
    const Taxid assignment = db.nodes[best].taxid;
    return assignment == rootTaxid && humanTiedForBest ? humanTaxid : assignment;
}

void classify(const Options& opts) {
    const Database db(opts.db);
    FastqReader input(opts.read);
    std::unordered_set<std::string> names;
    writeAtomic(opts.out, [&](std::ostream& out) {
        constexpr size_t batchSize = 8192;
        std::vector<Read> reads;
        std::vector<Taxid> results;
        while (true) {
            reads.clear();
            for (Read read; reads.size() < batchSize && input.next(read);) {
                if (!names.insert(read.name).second) throw std::runtime_error("Duplicate FASTQ ID " + read.name);
                reads.push_back(std::move(read));
            }
            if (reads.empty()) break;
            results.resize(reads.size());
            parallelFor(reads.size(), opts.threads, [&](size_t i) {
                results[i] = assignRead(db, reads[i], opts.minHits);
            });
            for (size_t i = 0; i < reads.size(); ++i) {
                out << '>' << reads[i].name << '\t' << results[i] << '\n';
            }
        }
    });
}
} // namespace

int main(int argc, char* argv[]) {
    const std::string_view command = argc > 1 ? argv[1] : "";
    if (command == "--help" || command == "-h") {
        usage(std::cout, {});
        return 0;
    }
    if (command != "build" && command != "classify") {
        usage(std::cerr, {});
        return 1;
    }
    if (argc == 3 && (std::string_view(argv[2]) == "--help" || std::string_view(argv[2]) == "-h")) {
        usage(std::cout, command);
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
