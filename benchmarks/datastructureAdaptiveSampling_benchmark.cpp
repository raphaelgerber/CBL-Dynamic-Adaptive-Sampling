#include <iostream>
#include <string>
#include <vector>
#include <fstream>
#include <stdexcept>
#include <chrono>
#include <variant>
#include <sstream>

#include "deBruijnGraph.hpp" 
#include "utils.hpp"        

#include <unordered_set>
#include "robin_hood.h"
#include "tsl/hopscotch_set.h"
#include "hash_set8.hpp"
#include "absl/container/flat_hash_set.h"



// Encoding table for DNA bases
std::vector<uint32_t> encodeSequenceToUint32(const std::string& sequence) {
    if (sequence.length() < K) return {};

    std::vector<uint32_t> result;
    result.reserve(sequence.length() - K + 1);

    uint32_t kmer = 0;
    size_t i = 0;

    
    for (; i < K; ++i) {
        kmer = (kmer << 2) | encode_base(sequence[i]);
    }
    result.push_back(kmer);

    uint32_t mask = (1ULL << (2 * K)) - 1;  

    
    for (; i < sequence.size(); ++i) {
        kmer = ((kmer << 2) | encode_base(sequence[i])) & mask;
        result.push_back(kmer);
    }

    return result;
}




void pruneHomopolymers32(std::string& sequence, size_t max_run_length) {
    if (max_run_length == 0 || sequence.empty()) return;
    size_t write_idx = 1;
    char current = sequence[0];
    size_t count = 1;
    for (size_t read_idx = 1; read_idx < sequence.size(); ++read_idx) {
        if (sequence[read_idx] == current) {
            if (++count <= max_run_length) sequence[write_idx++] = sequence[read_idx];
        } else {
            current = sequence[read_idx];
            count = 1;
            sequence[write_idx++] = sequence[read_idx];
        }
    }
    sequence.resize(write_idx);
}

std::vector<std::pair<size_t, size_t>> findGaps32(const std::vector<bool>& presence) {
    std::vector<std::pair<size_t, size_t>> gaps;
    if (presence.empty()) return gaps;
    size_t i = 0;
    while (i < presence.size() && !presence[i]) ++i;
    while (i < presence.size()) {
        while (i < presence.size() && presence[i]) ++i;
        if (i == 0 || i >= presence.size()) { i++; continue; }
        size_t gap_start = i;
        while (i < presence.size() && !presence[i]) ++i;
        size_t gap_end = i;
        if (gap_end < presence.size()) {
            if (gap_end - gap_start == K || gap_end - gap_start == K - 1) {
                gaps.emplace_back(gap_start - 1, gap_end);
            }
        }
    }
    return gaps;
}


std::vector<uint32_t> next_kmers32(uint32_t kmer) {
    uint32_t mask = (1ULL << (2 * (K - 1))) - 1;
    uint32_t prefix = (kmer & mask) << 2;
    return {prefix | 0b00, prefix | 0b01, prefix | 0b10, prefix | 0b11};
}

std::vector<uint32_t> prev_kmers32(uint32_t kmer) {
    uint32_t suffix = kmer >> 2;
    return {suffix | (0b00 << (2 * (K - 1))), suffix | (0b01 << (2 * (K - 1))),
            suffix | (0b10 << (2 * (K - 1))), suffix | (0b11 << (2 * (K - 1)))};
}

template <typename HashSet>
bool compatibleViaNextOrPrev32(uint32_t start_kmer, uint32_t end_kmer, const HashSet& set) {
    for (const auto& next_neighbor : next_kmers32(start_kmer)) {
        for (const auto& prev_neighbor_of_end : prev_kmers32(end_kmer)) {
            if (next_neighbor == prev_neighbor_of_end && set.count(next_neighbor)) {
                return true;
            }
        }
    }
    return false;
}

template <typename HashSet>
double sequenceScore32(const std::string& sequence, const HashSet& set, size_t max_run_length, bool error_correction) {
    std::string pruned_seq = sequence;
    pruneHomopolymers32(pruned_seq, max_run_length);
    if (pruned_seq.size() < K) return 0.0;

    std::vector<uint32_t> encoded_kmers = encodeSequenceToUint32(pruned_seq);
    if (encoded_kmers.empty()) return 0.0;
    
    std::vector<bool> kmer_presence;
    kmer_presence.reserve(encoded_kmers.size());
    for (uint32_t kmer : encoded_kmers) {
        kmer_presence.push_back(set.count(kmer));
    }

    if (error_correction) {
        for (const auto& gap : findGaps32(kmer_presence)) {
            if (compatibleViaNextOrPrev32(encoded_kmers[gap.first], encoded_kmers[gap.second], set)) {
                for (size_t i = gap.first + 1; i < gap.second; ++i) {
                    if (i < kmer_presence.size()) kmer_presence[i] = true;
                }
            }
        }
    }
    
    size_t contained_kmers = 0;
    for (bool present : kmer_presence) {
        if (present) contained_kmers++;
    }
    return static_cast<double>(contained_kmers) / kmer_presence.size();
}

template <typename HashSet>
void parseAndInsertFasta_Sets(const std::string& filepath, HashSet& set, size_t prefix_len, double lower_thresh, double upper_thresh, size_t max_run_length, bool error_correction, bool verbose) {
    std::ifstream infile(filepath);
    if (!infile) throw std::runtime_error("Could not open FASTA file: " + filepath);

    std::string line, sequence;
    size_t i = 0;
    while (std::getline(infile, line)) {
        if (!line.empty() && line[0] == '>') {
            if (!sequence.empty()) {
                bool decision_made = false, insert_read = false;
                size_t current_prefix_len = prefix_len;
                while (!decision_made && current_prefix_len <= sequence.size()) {
                    std::string prefix = sequence.substr(0, current_prefix_len);
                    if (prefix.size() < K) break;
                    double score = sequenceScore32(prefix, set, max_run_length, error_correction);
                    if (score <= lower_thresh) {
                        insert_read = true;
                        decision_made = true;
                    } else if (score >= upper_thresh) {
                        insert_read = false;
                        decision_made = true;
                    } else {
                        current_prefix_len += prefix_len;
                    }
                }
                if (!decision_made) insert_read = true;

                if (insert_read) {
                    std::vector<uint32_t> kmers_to_insert = encodeSequenceToUint32(sequence);
                    for (uint32_t kmer : kmers_to_insert) {
                        set.insert(kmer);
                    }
                }
                if ( ++i % 1000 == 0) {
                    std::cout << "Processed " << i << " reads. Set size: " << set.size() << " k-mers.\n";
                }
                sequence.clear();
            }
        } else if (!line.empty()) {
            if (line.back() == '\r') line.pop_back();
            sequence += line;
        }
    }
    if (!sequence.empty()) {
        std::vector<uint32_t> kmers_to_insert = encodeSequenceToUint32(sequence);
        for (uint32_t kmer : kmers_to_insert) {
            set.insert(kmer);
        }
    }
}

template <typename HashSet>
void run_benchmark_sets(const std::string& file_path) {
    HashSet set;

    size_t prefix_length = 800;
    double lower_threshold = 0.45;
    double upper_threshold = 0.5;
    size_t max_run_length = 5;
    bool error_correction = true;
    bool verbose = false;

    parseAndInsertFasta_Sets(file_path, set, prefix_length, lower_threshold, upper_threshold, max_run_length, error_correction, verbose);
    std::cout << "Benchmark finished. Final k-mer count: " << set.size() << std::endl;
}

int main(int argc, char* argv[]) {
    if (argc < 3) {
        std::cerr << "Usage: " << argv[0] << " \"<structure_id> <file_path>\"" << std::endl;
        return 1;
    }

    size_t structure_id = std::stoul(argv[1]);
    std::string file_path = argv[2];

    if (file_path.empty()) {
        std::cerr << "Error parsing arguments. Expected structure ID and file path." << std::endl;
        return 1;
    }

    switch (structure_id) {
        case 1: {
            std::cout << "Benchmarking CBL..." << std::endl;
            DeBruijnGraph dbg; 
            parseAndInsertFasta(file_path, dbg, false);
            std::cout << "Benchmark finished. Final k-mer count: " << dbg.kmerCount() << std::endl;
            break;
        }
        case 2:
            run_benchmark_sets<std::unordered_set<uint32_t>>(file_path);
            break;
        case 3:
            run_benchmark_sets<robin_hood::unordered_set<uint32_t>>(file_path);
            break;
        case 4:
        std::cout << "Benchmarking hopscotch..." << std::endl;
            run_benchmark_sets<tsl::hopscotch_set<uint32_t>>(file_path);
            break;
        case 5:
            run_benchmark_sets<emhash8::HashSet<uint32_t>>(file_path);
            break;
        case 6:
            run_benchmark_sets<absl::flat_hash_set<uint32_t>>(file_path);
            break;
        default:
            std::cerr << "Unknown structure ID: " << structure_id << std::endl;
            return 1;
    }

    return 0;
}