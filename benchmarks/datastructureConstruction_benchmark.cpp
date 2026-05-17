#include <random>
#include "deBruijnGraph.hpp"
#include "utils.hpp" 
#include <chrono>
#include "robin_hood.h"
#include "tsl/hopscotch_set.h"
#include "hash_set8.hpp"
#include "absl/container/flat_hash_set.h"
#include <cstdlib>
#include <immintrin.h>

// --- Helpers ---

inline uint32_t encode_base32(char c) {
    uint8_t val = encoding_table[static_cast<uint8_t>(c)];
    if (val > 0b11 && c != 'A')
        throw std::invalid_argument("Invalid base");
    return val;
}

std::vector<uint32_t> encodeSequenceToUint32(const std::string& sequence) {
    if (sequence.length() < K) return {};

    std::vector<uint32_t> result;
    result.reserve(sequence.length() - K + 1);

    uint32_t kmer = 0;
    size_t i = 0;

    
    for (; i < K; ++i) {
        kmer = (kmer << 2) | encode_base32(sequence[i]);
    }
    result.push_back(kmer);

    uint32_t mask = (1ULL << (2 * K)) - 1;  

    
    for (; i < sequence.size(); ++i) {
        kmer = ((kmer << 2) | encode_base32(sequence[i])) & mask;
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

        // Use bitwise AND with our mask to get indices (0-3)
        __m256i indices = _mm256_and_si256(r_chunk, mask);

        // Perform 32 parallel lookups
        __m256i chars = _mm256_shuffle_epi8(lookup, indices);

        // Store the 32 resulting characters directly into the string
        _mm256_storeu_si256((__m256i*)(data + i), chars);
    }

    
    for (; i < len; ++i) {
        data[i] = "ACGT"[dist(generator) % 4];
    }

    return result;
}


template <typename HashSetType>
void benchmark_set(size_t num_kmers, std::string structure_string) {

    HashSetType kmer_set;
    std::string sequence;
    std::vector<uint32_t> sequence_vec;
    time_t start_time, end_time, total_time;
    total_time = 0;

    sequence = randomDNA(num_kmers);
    start_time = std::chrono::system_clock::to_time_t(std::chrono::system_clock::now());
    sequence_vec = encodeSequenceToUint32(sequence);
    size_t i = 0;
    for (const uint32_t kmer: sequence_vec) {
        if (++i % 1000000 == 0) std::cout << "inserted " << i << "kmers\n";
        kmer_set.insert(kmer);
    }
    end_time = std::chrono::system_clock::to_time_t(std::chrono::system_clock::now());
    total_time += std::difftime(end_time, start_time);
    std::cout << "Graph constructed in " << total_time << " seconds for datastructure " << structure_string << std::endl;
}


int main(int argc, char* argvP[]) {
    if (argc < 3) {
        std::cerr << "Not enough Arguments!" << std::endl;
        return 1;
    }

    
    const size_t structure = std::stoul(argvP[1]);
    size_t num_kmers = std::stoul(argvP[2]);
    std::string structure_string = structure == 1 ? "CBL" : 
                                   structure == 2 ? "Standard Unordered Set" : 
                                   structure == 3 ? "Robin Hood Unordered Set" :
                                   structure == 4 ? "TSL Hopscotch Set" :
                                   structure == 5 ? "Emhash HashSet" :
                                                    "Abseil Flat Hash Set";
    std::cout << "Construction benchmark of " << structure_string << " with " << num_kmers << " started...\n";
    switch (structure) {
        case 1: {
            std::string sequence;
            time_t start_time, end_time, total_time;
            total_time = 0;

            sequence = randomDNA(num_kmers);

            start_time = std::chrono::system_clock::to_time_t(std::chrono::system_clock::now());
            DeBruijnGraph dbg(false, 0);
            dbg.insert(sequence);
            end_time = std::chrono::system_clock::to_time_t(std::chrono::system_clock::now());
            total_time += std::difftime(end_time, start_time);
            std::cout << "Graph constructed in " << total_time << " seconds for datastructure " << structure_string << std::endl;
            break;
        }
        case 2: {
            benchmark_set<std::unordered_set<uint32_t>>(num_kmers, structure_string);
            break;
        }
        case 3: {
            benchmark_set<robin_hood::unordered_set<uint32_t>>(num_kmers, structure_string);
            break;
        }
        case 4: {
            benchmark_set<tsl::hopscotch_set<uint32_t>>(num_kmers, structure_string);
            break;
        }
        case 5: {
            benchmark_set<emhash8::HashSet<uint32_t>>(num_kmers, structure_string);
            break;
        }
        case 6: {
            benchmark_set<absl::flat_hash_set<uint32_t>>(num_kmers, structure_string);
            break;
        }
        default : std::cerr << "Invalid datastructure!";
    }
    return 0;
    
}
