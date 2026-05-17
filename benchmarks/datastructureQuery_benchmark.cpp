#include <random>
#include <chrono>
#include <iostream>
#include <unordered_set>
#include "deBruijnGraph.hpp"
#include "utils.hpp"
#include "robin_hood.h"
#include "tsl/hopscotch_set.h"
#include "hash_set8.hpp"
#include "absl/container/flat_hash_set.h"
#include <cstdlib>
#include <immintrin.h>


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

std::string randomDNA(size_t len) {
    static std::mt19937 generator(24082025);
    std::uniform_int_distribution<unsigned int> dist;

    std::string result(len, '\0');
    char* data = &result[0];

    const __m256i lookup = _mm256_setr_epi8(
        'A', 'C', 'G', 'T', 'A', 'C', 'G', 'T', 
        'A', 'C', 'G', 'T', 'A', 'C', 'G', 'T', 
        'A', 'C', 'G', 'T', 'A', 'C', 'G', 'T', 
        'A', 'C', 'G', 'T', 'A', 'C', 'G', 'T'
    );
    
    const __m256i mask = _mm256_set1_epi8(0x03);

    size_t i = 0;
    
    for (; i + 32 <= len; i += 32) {
        __m256i r_chunk;
        char* p = (char*)&r_chunk;
        for (int j = 0; j < 32; j += 4) {
            *(unsigned int*)(p + j) = dist(generator);
        }

        __m256i indices = _mm256_and_si256(r_chunk, mask);

        __m256i chars = _mm256_shuffle_epi8(lookup, indices);

        _mm256_storeu_si256((__m256i*)(data + i), chars);
    }

    
    for (; i < len; ++i) {
        data[i] = "ACGT"[dist(generator) % 4];
    }

    return result;
}

template <typename HashSetType>
void benchmark_queries(size_t num_kmers, const std::string& label, bool positive_queries) {
    HashSetType set;

    std::string sequence = randomDNA(num_kmers + K - 1);
    std::vector<uint32_t> kmer_vec = encodeSequenceToUint32(sequence);

    for (uint32_t kmer : kmer_vec) {
        set.insert(kmer);
    }

    std::vector<uint32_t> query_kmers;
    if (positive_queries) {
        query_kmers = kmer_vec;  
    } else {
        std::string random_query_seq = randomDNA(num_kmers + K - 1);
        query_kmers = encodeSequenceToUint32(random_query_seq);  
    }

    auto start = std::chrono::high_resolution_clock::now();
    volatile size_t found = 0;
    for (uint32_t kmer : query_kmers) {
        found += set.count(kmer);
    }
    auto end = std::chrono::high_resolution_clock::now();
    std::chrono::duration<double, std::nano> duration = end - start;

    double avg_ns = duration.count() / query_kmers.size();
    std::cout << label << ",queries=" << query_kmers.size() << ",avg_ns_per_query=" << avg_ns << "\n";

    std::ofstream out("results/datastructureComparison/query/outputs/query_log.csv", std::ios::app);
    out << label << "," << (positive_queries ? "positive" : "negative") << "," << num_kmers << "," << avg_ns << "\n";
    out.close();
}

int main() {
    

    for (size_t structure = 1; structure <= 6; ++structure) {
        for (size_t num_kmers = 1000000; num_kmers <= 500000000; num_kmers += 50000000) {
            if (structure == 1) {
                DeBruijnGraph dbg(false, 0);
                std::string sequence = randomDNA(num_kmers);
                dbg.insert(sequence);
                std::vector<uint32_t> queries = encodeSequenceToUint32(sequence);
                std::vector<uint64_t> queries64 = encodeSequenceToUint64(sequence);

                auto start = std::chrono::high_resolution_clock::now();
                volatile size_t found = 0;
                for (uint64_t kmer : queries64) {
                    found += dbg.containsKmer(decodeUint64KmerToString(kmer));
                }
                auto end = std::chrono::high_resolution_clock::now();
                std::chrono::duration<double, std::nano> duration = end - start;

                double avg_ns = duration.count() / queries.size();
                std::cout << "CBL,queries=" << queries.size() << ",avg_ns_per_query=" << avg_ns << "\n";

                std::ofstream out("results/datastructureComparison/query/outputs/query_log.csv", std::ios::app);
                out << "CBL," << "positive" << "," << num_kmers << "," << avg_ns << "\n";

                // Negative queries
                std::string random_query_seq = randomDNA(num_kmers + K - 1);
                std::vector<uint64_t> random_queries = encodeSequenceToUint64(random_query_seq);

                auto start_neg = std::chrono::high_resolution_clock::now();
                volatile size_t found_neg = 0;
                for (uint64_t kmer : random_queries) {
                    found_neg += dbg.containsKmer(decodeUint64KmerToString(kmer));
                }
                auto end_neg = std::chrono::high_resolution_clock::now();
                std::chrono::duration<double, std::nano> duration_neg = end_neg - start_neg;
                double avg_ns_neg = duration_neg.count() / random_queries.size();

                std::cout << "CBL,negative,queries=" << random_queries.size() << ",avg_ns_per_query=" << avg_ns_neg << "\n";
                out << "CBL,negative," << num_kmers << "," << avg_ns_neg << "\n";
                out.close();
                out.close();

            } else {
                std::string label;
                switch (structure) {
                    
                    case 2:
                        label = "Unordered Set";
                        benchmark_queries<std::unordered_set<uint32_t>>(num_kmers, label, true);
                        benchmark_queries<std::unordered_set<uint32_t>>(num_kmers, label, false);
                        break;
                    case 3:
                        label = "Robin Hood";
                        benchmark_queries<robin_hood::unordered_set<uint32_t>>(num_kmers, label, true);
                        benchmark_queries<robin_hood::unordered_set<uint32_t>>(num_kmers, label, false);
                        break;
                    case 4:
                        label = "Hopscotch";
                        benchmark_queries<tsl::hopscotch_set<uint32_t>>(num_kmers, label, true);
                        benchmark_queries<tsl::hopscotch_set<uint32_t>>(num_kmers, label, false);
                        break;
                    case 5:
                        label = "Emhash";
                        benchmark_queries<emhash8::HashSet<uint32_t>>(num_kmers, label, true);
                        benchmark_queries<emhash8::HashSet<uint32_t>>(num_kmers, label, false);
                        break;
                    case 6:
                        label = "Abseil";
                        benchmark_queries<absl::flat_hash_set<uint32_t>>(num_kmers, label, true);
                        benchmark_queries<absl::flat_hash_set<uint32_t>>(num_kmers, label, false);
                        break;
                    default:
                        std::cerr << "Invalid datastructure ID" << std::endl;
                }
            }
        }
    }
    

    return 0;
}