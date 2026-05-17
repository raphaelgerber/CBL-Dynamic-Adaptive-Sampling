#pragma once
#include <unordered_map>
#include <iostream>
#include <fstream>
#include <vector>
#include <chrono>
#include <string>
#include <functional>
#include <utility>
#include <type_traits>
#include <unordered_set>
#include <queue>
#include <limits>
#include <bitset>
#include <algorithm>
#include <optional>
#include <stack>
#include <future>
#include <optional>
#include <cstdint>
#include <iomanip>
#include <list>
#include <map>

const int K = 15;

class DeBruijnGraph;


/**
 * @brief Parses a FASTA file and inserts sequences into a De Bruijn graph.
 * 
 * @param filepath The path to the FASTA file.
 * @param dbg The De Bruijn graph into which the sequences will be inserted.
 * @param verbose If verbose, will periodically print how many reads have been processed and how many k-mers are in the graph
 * @throws std::runtime_error if the file cannot be opened.
 */
void parseAndInsertFasta(const std::string& filepath, DeBruijnGraph& dbg, bool verbose = false);

/**
 * @brief Parses a FASTA file and inserts sequences into a De Bruijn graph, while keeping track of inserted and discarded sequences.
 * 
 * @param filepath The path to the FASTA file.
 * @param dbg The De Bruijn graph into which the sequences will be inserted.
 * @param sequences_added Reference to a counter that counts how many sequences were added.
 * @param sequences_discarded Reference to a counter that counts how many sequences were discarded.
 * @param verbose If verbose, will periodically print how many reads have been processed and how many k-mers are in the graph
 * @throws std::runtime_error if the file cannot be opened.
 */
void parseAndInsertFastaTracked(const std::string& filepath, DeBruijnGraph& dbg, size_t& sequences_added, size_t& sequences_discarded, bool verbose = false);


const std::array<uint8_t, 256> encoding_table = []{
    std::array<uint8_t, 256> table = {};
    table['A'] = 0b00;
    table['C'] = 0b01;
    table['G'] = 0b11;
    table['T'] = 0b10;
    return table;
}();

/**
 * @brief Encodes a single DNA base character into a 2-bit representation.
 * 
 * @param c The DNA base character
 * @return A 2-bit encoded value for the base.
 * @throws std::invalid_argument if the character is not a valid DNA base.
 */
inline uint64_t encode_base(char c) {
    uint8_t val = encoding_table[static_cast<uint8_t>(c)];
    if (val > 0b11 && c != 'A')
        throw std::invalid_argument("Invalid base");
    return val;
}

/// Used stores the encodings of each DNA base as a 64-bit integer (A=0b00, B=0b01, G=0b11, T=0b10)
extern const std::array<uint8_t, 256> encoding_table;


/**
 * @brief Encodes a k-mer into a 64 bit integer
 * 
 * @param kmer The input k-mer string to be encoded.
 * @return A 64-bit integer representing the encoded k-mer.
 */
uint64_t encodeKmerToUint64(const std::string& kmer);

/**
 * @brief Encodes a DNA sequence into a vector of 64-bit integers representing k-mers.
 * 
 * This function encodes the sequence into k-mers of length k, where each k-mer is represented as a 64-bit integer.
 * The encoding uses a rolling hash technique to effidciently compute the k-mers.
 * 
 * @param sequence The input DNA sequence to be encoded.
 * @return A vector of 64-bit integers representing the encoded k-mers.
 * If the sequence is shorter than k, an empty vector is returned.
 */
std::vector<uint64_t> encodeSequenceToUint64(const std::string& sequence);


 /**
 * @brief Finds gaps of length k or k - 1 in a boolean vector representing k-mer presence.
 * 
 * This function identifies intervals of k-mers of a sequence that are absent in the graph.
 * It returns a vector of pairs representing the present k-mers before and after the gap.
 * 
 * @param presence A vector of booleans indicating the presence or absence of k-mers.
 * @return A vector of pairs, where each pair contains the indices of the last present k-mer before and the first 
 * present k-mer after the gap.
 */
std::vector<std::pair<size_t, size_t>> findGaps(const std::vector<bool>& presence);

/**
 * @brief Decodes a kmer encoded as a 64-bit integer to a string
 * 
 * @param kmer The k-mer to be decoded
 * @return The k-mer as a string
 */
std::string decodeUint64KmerToString(const uint64_t kmer);