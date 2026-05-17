#include <iostream>
#include <fstream>
#include <unordered_map>
#include <chrono>
#include "deBruijnGraph.hpp"  
#include "utils.hpp"


std::unordered_map<std::string, std::string> loadFasta(const std::string& path, size_t max_bases) {
    std::unordered_map<std::string, std::string> reads;
    std::ifstream file(path);
    std::string line, id, seq;

    while (std::getline(file, line)) {
        if (line.empty()) continue;

        if (line[0] == '>') {
            if (!id.empty()) reads[id] = seq;
            id = line.substr(1);
            seq.clear();
        } else if (seq.size() < max_bases) {
            size_t remaining = max_bases - seq.size();
            seq += line.substr(0, std::min(remaining, line.size()));
        }
    }
    if (!id.empty()) reads[id] = seq;

    return reads;
}

int main() {
    const size_t prefix_length = 750;

    // Load FASTA files
    auto ideal_reads = loadFasta("data/ZymoData/c100/ideal.fasta", prefix_length);
    auto noisy_reads = loadFasta("data/ZymoData/c100/Reads.fasta", prefix_length);

    // Timing and scoring accumulators
    double total_score_pruned = 0.0, total_score_unpruned = 0.0;
    double total_time_pruned = 0.0, total_time_unpruned = 0.0;
    size_t count = 0;
    
    DeBruijnGraph dbg_unpruned(true, 0);

    DeBruijnGraph dbg_pruned(true, 5);
    for (const auto& [id, ideal_seq] : ideal_reads) {
        if (count % 1000 == 0) std::cout << "Processing read " << count  << " with id " << id << std::endl;
        auto it = noisy_reads.find(id);
        if (it == noisy_reads.end()) continue;
        const std::string& noisy_seq = it->second;

        std::string ref = ideal_seq;
        // === Unpruned ===
        dbg_unpruned.insert(ref);
        auto start_unpruned = std::chrono::high_resolution_clock::now();
        double score_unpruned = dbg_unpruned.sequenceScore(noisy_seq);
        auto end_unpruned = std::chrono::high_resolution_clock::now();
        double time_unpruned = std::chrono::duration<double, std::milli>(end_unpruned - start_unpruned).count();
        dbg_unpruned.remove(ref);
        // === Pruned ===
        dbg_pruned.insert(ref);
        auto start_pruned = std::chrono::high_resolution_clock::now();
        double score_pruned = dbg_pruned.sequenceScore(noisy_seq);
        auto end_pruned = std::chrono::high_resolution_clock::now();
        double time_pruned = std::chrono::duration<double, std::milli>(end_pruned - start_pruned).count();
        dbg_pruned.remove(ref);
        total_score_unpruned += score_unpruned;
        total_score_pruned += score_pruned;
        total_time_unpruned += time_unpruned;
        total_time_pruned += time_pruned;
        ++count;
    }

    if (count == 0) {
        std::cerr << "No matching reads or insufficient read length.\n";
        return 1;
    }

    double avg_score_unpruned = total_score_unpruned / count;
    double avg_score_pruned = total_score_pruned / count;
    double avg_time_unpruned = total_time_unpruned / count;
    double avg_time_pruned = total_time_pruned / count;

    std::cout << "== Benchmark Results ==\n";
    std::cout << "Avg Score (unpruned): " << avg_score_unpruned << "\n";
    std::cout << "Avg Score (pruned):   " << avg_score_pruned << "\n";
    std::cout << "Score Difference:     " << (avg_score_pruned - avg_score_unpruned) << "\n";
    std::cout << "Avg Time (unpruned):  " << avg_time_unpruned << " ms\n";
    std::cout << "Avg Time (pruned):    " << avg_time_pruned << " ms\n";
    std::cout << "Time Difference:      " << (avg_time_pruned - avg_time_unpruned) << " ms\n";

    return 0;
}
