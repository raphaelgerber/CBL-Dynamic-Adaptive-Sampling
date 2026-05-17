#pragma once
#include "utils.hpp"
#include "deBruijnGraph.hpp"

// Represents a contiguous run of k-mers from the read found in the graph.
struct Seed {
    size_t id;                      
    size_t start_kmer_idx;
    size_t end_kmer_idx; 
    bool is_absorbed = false;      

    
    bool operator<(const Seed& other) const {
        return (end_kmer_idx - start_kmer_idx) < (other.end_kmer_idx - other.start_kmer_idx);
    }
};

// Stores the final result of a successful alignment.
struct AlignmentInfo {
    int score;                          // edit distance of the alignment
    double match_score;                 // Score actual score (alignment length - errors) / alignment length
    std::string path_label;             // The reconstructed sequence from the graph path
    uint64_t start_kmer;                // The first k-mer in the graph path
    uint64_t end_kmer;                  // The last k-mer in the graph path
    size_t query_start;                 // Start position of the alignment on the read
    size_t query_end;                   // End position of the alignment on the read
    bool success;                       // Flag indicating if an alignment was found
    std::vector<uint64_t> path;         // The actual path of k-mers
    std::vector<size_t> absorbed_seed_ids; // IDs of seeds absorbed during extension

    // Default constructor to initialize members and prevent warnings.
    AlignmentInfo() : score(std::numeric_limits<int>::max()), match_score(-1.0), start_kmer(0), end_kmer(0), query_start(0), query_end(0), success(false) {}
};

/**
 * @brief Performs a directional, score-banded DP alignment with seed absorption.
 * 
 * @param dbg The de Bruijn graph to align against.
 * @param read_kmers The read as a vector of uint64_t encoded k-mers
 * @param start_pos The starting index on the read for the alignment.
 * @param start_kmer The starting k-mer on the graph for alignment
 * @param forward If true, aligns forward from the start position; if false, aligns backward.
 * @param bandwidth The maximum allowed score difference from the best path.
 * @param seeds A reference to the vector of all seeds, to check for and mark absorptions.
 * @param current_seed_id The ID of the seed this extension is starting from.
 * @return An AlignmentInfo struct containing the result of the directional alignment.
 */
AlignmentInfo runGraphAlignment(const DeBruijnGraph& dbg, const std::vector<uint64_t>& read_kmers,
                                size_t start_pos, uint64_t start_kmer, bool forward, int bandwidth,
                                std::vector<Seed>& seeds, size_t current_seed_id);

/**
 * @brief Identifies seeds from a k-mer presence vector.
 * @param presence A boolean vector indicating the presence of each k-mer of a read within the graph.
 * @return A vector of Seed objects, each representing a continuous region of matching k-mers.
 */
std::vector<Seed> extractSeeds(const std::vector<bool>& presence);

/**
 * @brief Reconstructs the full DNA sequence from an ordered path of k-mers.
 * @param path The vector of uint64 encoded k-mers representing the path.
 * @return The reconstructed DNA sequence as a string.
 */
std::string reconstructLabelFromPath(const std::vector<uint64_t>& path);

/**
 * @brief Aligns a single read to the de Bruijn Graph using a seed-and-extend strategy.
 * @param read The DNA sequence string to align.
 * @param dbg The DeBruijnGraph object to align against.
 * @param bandwidth The width of the dynamic band for the DP algorithm.
 * @return An AlignmentInfo struct containing the details of the best alignment.
 */
AlignmentInfo alignReadWithGraph(std::string& read, const DeBruijnGraph& dbg, int bandwidth);
