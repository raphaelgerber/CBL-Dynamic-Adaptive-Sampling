#include "utils.hpp"
#include "deBruijnGraph.hpp"

void parseAndInsertFasta(const std::string& filepath, DeBruijnGraph& dbg, bool verbose) {

    std::ifstream infile(filepath);
    if (!infile) {
        throw std::runtime_error("Could not open FASTA file.");
    }

    size_t prefix_length = dbg.prefix_length();
    size_t k = dbg.k();
    double lower = dbg.lower_threshold();
    double upper = dbg.upper_threshold();

    std::string line;
    std::string sequence;
    size_t i = 0;
    while (std::getline(infile, line)) {
        if (!line.empty() && line[0] == '>') {
            if (!sequence.empty()) {

                bool decision_made = false, insert_read = false;
                size_t prefix_end = prefix_length;

                while (!decision_made && prefix_end <= sequence.size()) {
                    std::string prefix = sequence.substr(0, prefix_end);
                    if (prefix.size() < k) break;
                    double score = dbg.sequenceScore(prefix);
                    if (score <= lower) { insert_read = true; decision_made = true; }
                    else if (score >= upper) { insert_read = false; decision_made = true; }
                    else prefix_end += prefix_length;
                }
                if (!decision_made) insert_read = true;

                if (insert_read) {
                    dbg.insert(sequence);
                } 
                if (verbose && ++i % 1000 == 0) std::cout << "Processed " << i << " reads. The graph currently contains " << dbg.kmerCount() << " k-mers.\n";
                sequence.clear();
            }
            continue;
        }

        if (!line.empty() && line.back() == '\r') {
            line.pop_back();
        }
        sequence += line;
    }

    if (!sequence.empty()) {
        dbg.insert(sequence);
    }
}

void parseAndInsertFastaTracked(const std::string& filepath, DeBruijnGraph& dbg, size_t& sequences_added, size_t& sequences_discarded, bool verbose){

    std::ifstream infile(filepath);
    if (!infile) {
        throw std::runtime_error("Could not open FASTA file.");
    }

    size_t prefix_length = dbg.prefix_length();
    size_t k = dbg.k();
    double lower = dbg.lower_threshold();
    double upper = dbg.upper_threshold();

    std::string line;
    std::string sequence;
    size_t i = 0;
    while (std::getline(infile, line)) {
        if (!line.empty() && line[0] == '>') {
            if (!sequence.empty()) {

                bool decision_made = false, insert_read = false;
                size_t prefix_end = prefix_length;

                while (!decision_made && prefix_end <= sequence.size()) {
                    std::string prefix = sequence.substr(0, prefix_end);
                    if (prefix.size() < k) break;
                    double score = dbg.sequenceScore(prefix);
                    if (score <= lower) { insert_read = true; decision_made = true; }
                    else if (score >= upper) { insert_read = false; decision_made = true; }
                    else prefix_end += prefix_length;
                }
                if (!decision_made) insert_read = true;

                if (insert_read) {
                    dbg.insert(sequence);
                    sequences_added++;
                } else {
                    sequences_discarded++;
                }
                if (verbose && ++i % 1000 == 0) std::cout << "Processed " << i << " reads. The graph currently contains " << dbg.kmerCount() << " k-mers.\n";
                sequence.clear();
            }
            continue;
        }

        if (!line.empty() && line.back() == '\r') {
            line.pop_back();
        }
        sequence += line;
    }

    if (!sequence.empty()) {
        dbg.insert(sequence);
        sequences_added++;
    }
}

std::vector<std::pair<size_t, size_t>> findGaps(const std::vector<bool>& presence) {
    std::vector<std::pair<size_t, size_t>> gaps;
    size_t i = 0;
    // skip initial missing k-mers
    while (i < presence.size() && !presence[i]) {
        ++i;
    }
    while (i < presence.size()) {
        // move to first non present k-mer
        while (presence[i]) {
            ++i;
        }

        size_t gap_start = i; // index of first missing k-mer

        // move to first present k-mer after the gap
        while (i < presence.size() && !presence[i]) {
            ++i;
        }

        size_t gap_end = i; // index of first present k-mer after the gap

        // move to next non present k-mer
        while (i < presence.size() - 1 && presence[i]) {
            ++i;
        }
        
        if (gap_end != presence.size() && (gap_end - gap_start == K || gap_end - gap_start == K - 1)) {
            gaps.emplace_back(gap_start - 1, gap_end);
        }
    }
    return gaps;
}

uint64_t encodeKmerToUint64(const std::string& kmer) {
    if (kmer.length() < K) return 0;
    uint64_t kmer_int = 0;
    for (size_t i = 0; i < K; ++i) {
        kmer_int = (kmer_int << 2) | encode_base(kmer[i]);
    }
    return kmer_int;
}

std::vector<uint64_t> encodeSequenceToUint64(const std::string& sequence) {
    if (sequence.length() < K) return {};

    std::vector<uint64_t> result;
    result.reserve(sequence.length() - K + 1);

    uint64_t kmer = 0;
    size_t i = 0;

    
    for (; i < K; ++i) {
        kmer = (kmer << 2) | encode_base(sequence[i]);
    }
    result.push_back(kmer);

    uint64_t mask = (1ULL << (2 * K)) - 1;  

    
    for (; i < sequence.size(); ++i) {
        kmer = ((kmer << 2) | encode_base(sequence[i])) & mask;
        result.push_back(kmer);
    }

    return result;
}


std::string decodeUint64KmerToString(const uint64_t kmer) {
    std::string s(K, 'A');
    for (size_t i = 0; i < K; ++i) {
        uint64_t bits = (kmer >> (2 * (K - 1 - i))) & 0b11;
        s[i] = "ACGT"[bits ^ (bits >> 1)]; 
    }
    return s;
}
