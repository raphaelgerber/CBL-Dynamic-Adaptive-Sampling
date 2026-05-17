#include "aligner.hpp"
#include <vector>
#include <string>
#include <algorithm>
#include <iostream>
#include <map>
#include <queue>
#include <list>
#include <limits>

// Helper function to print a live progress bar to the console.
void printProgressBar(int progress, int total) {
    if (total == 0) return;
    const int barWidth = 50;
    float percentage = (float)(progress) / total;
    int pos = barWidth * percentage;

    std::cout << "[";
    for (int i = 0; i < barWidth; ++i) {
        if (i < pos) std::cout << "#";
        else std::cout << " ";
    }
    std::cout << "] " << progress << "/" << total << " (" << int(percentage * 100.0) << " %)\r";
    std::cout.flush();
}


// Represents a contiguous run of k-mers from the read found in the graph.
std::vector<Seed> extractSeeds(const std::vector<bool>& presence) {
    std::vector<Seed> seeds;
    size_t i = 0;
    while (i < presence.size()) {
        if (!presence[i]) {
            i++;
            continue;
        }
        size_t start = i;
        while (i < presence.size() && presence[i]) {
            i++;
        }
        // A seed is a contiguous run of at least 5 k-mers
        if (i - start >= 5) {
            // ID will be assigned later
            seeds.push_back({0, start, i - 1});
        }
    }
    std::cout << "Found " << seeds.size() << " seeds." << std::endl;
    return seeds;
}

// Reconstructs the full DNA sequence from an ordered path of k-mers.
std::string reconstructLabelFromPath(const std::vector<uint64_t>& path) {
    if (path.empty()) {
        return "";
    }
    std::string label = decodeUint64KmerToString(path.front());
    for (size_t i = 1; i < path.size(); ++i) {
        std::string kmer_str = decodeUint64KmerToString(path[i]);
        label += kmer_str.back();
    }
    return label;
}

// Main user-facing alignment function.
AlignmentInfo alignReadWithGraph(std::string& read, const DeBruijnGraph& dbg, int bandwidth) {
    dbg.pruneHomopolymers(read);
    std::vector<uint64_t> read_kmers = encodeSequenceToUint64(read);
    if (read_kmers.empty()) {
        AlignmentInfo result;
        result.success = false;
        result.score = 0;
        return result;
    }

    std::vector<bool> contained = dbg.containedKmerVector(read);
    std::vector<Seed> seeds = extractSeeds(contained);

    if (seeds.empty()) {
        std::cerr << "No valid seeds found for this read." << std::endl;
        AlignmentInfo result;
        result.success = false;
        result.score = 0;
        return result;
    }

    // Sort seeds by length, longest first, and assign unique IDs.
    std::sort(seeds.rbegin(), seeds.rend());
    for(size_t i = 0; i < seeds.size(); ++i) {
        seeds[i].id = i;
    }

    AlignmentInfo best_alignment; // Uses default constructor
    bool alignment_found = false;
    size_t completed_seed_count = 0;


    for (size_t i = 0; i < seeds.size(); ++i) {
        if (seeds[i].is_absorbed) {
            continue;
        }
        
        // --- PROGRESS BAR UPDATE ---
        size_t absorbed_count = 0;
        for(const auto& s : seeds) {
            if(s.is_absorbed) absorbed_count++;
        }
        printProgressBar(completed_seed_count + absorbed_count, seeds.size());
        // --- END PROGRESS BAR UPDATE ---

        const auto& current_seed = seeds[i];

        // Extend forward and backward
        AlignmentInfo fwd_part = runGraphAlignment(dbg, read_kmers, current_seed.end_kmer_idx, read_kmers[current_seed.end_kmer_idx], true, bandwidth, seeds, current_seed.id);
        AlignmentInfo bwd_part = runGraphAlignment(dbg, read_kmers, current_seed.start_kmer_idx, read_kmers[current_seed.start_kmer_idx], false, bandwidth, seeds, current_seed.id);
        
        completed_seed_count++;
        
        if (!fwd_part.success && !bwd_part.success) {
            continue;
        }

        // --- Path Combination ---
        std::vector<uint64_t> full_path;
        std::vector<Seed> chain;
        chain.push_back(current_seed);

        if (bwd_part.success) {
            std::reverse(bwd_part.path.begin(), bwd_part.path.end());
            full_path.insert(full_path.end(), bwd_part.path.begin(), bwd_part.path.end());
            for(size_t id : bwd_part.absorbed_seed_ids) chain.push_back(seeds[id]);
        }
        if (fwd_part.success) {
            for(size_t id : fwd_part.absorbed_seed_ids) chain.push_back(seeds[id]);
        }
        
        
        std::sort(chain.begin(), chain.end(), [](const Seed& a, const Seed& b){ return a.start_kmer_idx < b.start_kmer_idx; });
        
        for(const auto& s : chain){
             if(!full_path.empty() && full_path.back() == read_kmers[s.start_kmer_idx]) full_path.pop_back();
             full_path.insert(full_path.end(), read_kmers.begin() + s.start_kmer_idx, read_kmers.begin() + s.end_kmer_idx + 1);
        }

        if(!fwd_part.path.empty()){
            if(!full_path.empty() && full_path.back() == fwd_part.path.front()) {
                 full_path.insert(full_path.end(), fwd_part.path.begin() + 1, fwd_part.path.end());
            } else {
                 full_path.insert(full_path.end(), fwd_part.path.begin(), fwd_part.path.end());
            }
        }
       
        int final_score = bwd_part.score + fwd_part.score;
        size_t query_start = bwd_part.query_start;
        size_t query_end = fwd_part.query_end;
        size_t alignment_len = (query_end > query_start) ? query_end - query_start : 0;
        
        // --- New Adjusted Score Logic ---
        double identity = (alignment_len > 0) ? (double)(alignment_len - final_score) / alignment_len : 0;
        double coverage = (read_kmers.size() > 0) ? (double)alignment_len / read_kmers.size() : 0;
        double match_score = identity * coverage;


        // --- New Comparison Logic ---
        if (match_score > best_alignment.match_score)
        {
            best_alignment.score = final_score;
            best_alignment.match_score = match_score;
            best_alignment.path_label = reconstructLabelFromPath(full_path);
            best_alignment.start_kmer = !full_path.empty() ? full_path.front() : 0;
            best_alignment.end_kmer = !full_path.empty() ? full_path.back() : 0;
            best_alignment.query_start = query_start;
            best_alignment.query_end = query_end;
            best_alignment.success = true;
            best_alignment.path = full_path;
            alignment_found = true;
        }
    }
    std::cout << std::endl; // Newline after the progress bar is finished

    if (!alignment_found) {
        best_alignment.success = false;
        best_alignment.score = read_kmers.size(); // Meaningful failure score
        best_alignment.match_score = 0.0;
    }
    
    return best_alignment;
}


// Represents a state in the alignment DP search space.
struct AlignmentState {
    uint64_t kmer;
    size_t read_pos;
    int score;
    const AlignmentState* prev;
};

// Entry for the priority queue, containing score and a stable pointer to the state.
struct PQEntry {
    double priority_score; // Lower is better (e.g. error rate)
    int score;
    const AlignmentState* state_ptr;
    bool operator>(const PQEntry& other) const { return priority_score > other.priority_score; }
};

// Core alignment function with seed absorption logic.
AlignmentInfo runGraphAlignment(
    const DeBruijnGraph& dbg,
    const std::vector<uint64_t>& read_kmers,
    size_t start_pos,
    uint64_t start_kmer,
    bool forward,
    int bandwidth,
    std::vector<Seed>& seeds,
    size_t current_seed_id) {

    const size_t TANGLE_LIMIT = 50000;

    std::priority_queue<PQEntry, std::vector<PQEntry>, std::greater<PQEntry>> pq;
    std::list<AlignmentState> state_storage;
    std::map<std::pair<uint64_t, size_t>, int> min_scores;
    std::vector<size_t> absorbed_seed_ids;

    // --- Initialization ---
    state_storage.push_front({start_kmer, start_pos, 0, nullptr});
    const AlignmentState* initial_state_ptr = &state_storage.front();
    pq.push({0.0, 0, initial_state_ptr});
    min_scores[{start_kmer, start_pos}] = 0;

    const AlignmentState* best_final_state = initial_state_ptr;
    size_t states_since_reset = 0;

    int step = forward ? 1 : -1;

    // --- Main Dijkstra Loop ---
    while (!pq.empty()) {
        PQEntry current_entry = pq.top();
        pq.pop();
        const AlignmentState* current_state_ptr = current_entry.state_ptr;

        if (current_state_ptr->score > min_scores.at({current_state_ptr->kmer, current_state_ptr->read_pos})) {
            continue;
        }
        
        if (states_since_reset > TANGLE_LIMIT) {
            break;
        }
        states_since_reset++;

        // --- Update Best State Logic ---
        size_t len_curr = (start_pos > current_state_ptr->read_pos) ? start_pos - current_state_ptr->read_pos : current_state_ptr->read_pos - start_pos;
        size_t len_best = (start_pos > best_final_state->read_pos) ? start_pos - best_final_state->read_pos : best_final_state->read_pos - start_pos;
        double err_rate_curr = (len_curr > 0) ? (double)current_state_ptr->score / len_curr : 0;
        double err_rate_best = (len_best > 0) ? (double)best_final_state->score / len_best : 0;

        if (err_rate_curr < err_rate_best || (err_rate_curr == err_rate_best && len_curr > len_best)) {
           best_final_state = current_state_ptr;
           len_best = (start_pos > best_final_state->read_pos) ? start_pos - best_final_state->read_pos : best_final_state->read_pos - start_pos;
           err_rate_best = (len_best > 0) ? (double)best_final_state->score / len_best : 0;
        }

        // --- Seed Absorption Check ---
        bool seed_was_absorbed = false;
        for (auto& other_seed : seeds) {
            if (other_seed.id == current_seed_id || other_seed.is_absorbed) continue;

            bool hit = false;
            size_t jump_to_pos = 0;
            if (forward && current_state_ptr->read_pos == other_seed.start_kmer_idx) {
                hit = true;
                jump_to_pos = other_seed.end_kmer_idx;
            } else if (!forward && current_state_ptr->read_pos == other_seed.end_kmer_idx) {
                hit = true;
                jump_to_pos = other_seed.start_kmer_idx;
            }
            
            if(hit){
                other_seed.is_absorbed = true;
                absorbed_seed_ids.push_back(other_seed.id);
                states_since_reset = 0;
                
                uint64_t jump_kmer = read_kmers[jump_to_pos];
                state_storage.push_front({jump_kmer, jump_to_pos, current_state_ptr->score, current_state_ptr});
                const AlignmentState* jump_state_ptr = &state_storage.front();
                
                pq = {}; 
                pq.push({err_rate_curr, jump_state_ptr->score, jump_state_ptr});
                min_scores[{jump_kmer, jump_to_pos}] = jump_state_ptr->score;

                seed_was_absorbed = true;
                break;
            }
        }

        if (seed_was_absorbed) {
            continue;
        }

        // --- State Expansion (Explore Neighbors) ---
        size_t next_read_pos = current_state_ptr->read_pos + step;
        bool can_move_on_read = (forward ? (next_read_pos < read_kmers.size()) : (next_read_pos < read_kmers.size())); // size_t wraps around on < 0

        std::string current_kmer_str = decodeUint64KmerToString(current_state_ptr->kmer);
        auto neighbors = forward ? dbg.next(current_kmer_str) : dbg.prev(current_kmer_str);

        // 1. Match/Mismatch (move on read and graph)
        if (can_move_on_read) {
            for (const auto& next_kmer_str : neighbors) {
                uint64_t next_kmer = encodeKmerToUint64(next_kmer_str);
                int cost = (read_kmers[next_read_pos] == next_kmer) ? 0 : 1;
                int new_score = current_state_ptr->score + cost;
                size_t new_len = len_curr + 1;

                if (new_score > (new_len * err_rate_best) + bandwidth) continue;

                if (!min_scores.count({next_kmer, next_read_pos}) || new_score < min_scores.at({next_kmer, next_read_pos})) {
                    min_scores[{next_kmer, next_read_pos}] = new_score;
                    size_t new_len = len_curr + 1;
                    double new_priority_score = (new_len > 0) ? (double)new_score / new_len : 0;
                    state_storage.push_front({next_kmer, next_read_pos, new_score, current_state_ptr});
                    pq.push({new_priority_score, new_score, &state_storage.front()});
                }
            }
        }

        // 2. Deletion (gap in read, move on graph only)
        int del_score = current_state_ptr->score + 1;
        if (del_score <= (len_curr * err_rate_best) + bandwidth) {
            for (const auto& next_kmer_str : neighbors) {
                uint64_t next_kmer = encodeKmerToUint64(next_kmer_str);
                if (!min_scores.count({next_kmer, current_state_ptr->read_pos}) || del_score < min_scores.at({next_kmer, current_state_ptr->read_pos})) {
                    min_scores[{next_kmer, current_state_ptr->read_pos}] = del_score;
                    double new_priority_score = (len_curr > 0) ? (double)del_score / len_curr : 1.0;
                    state_storage.push_front({next_kmer, current_state_ptr->read_pos, del_score, current_state_ptr});
                    pq.push({new_priority_score, del_score, &state_storage.front()});
                }
            }
        }

        // 3. Insertion (gap in graph, move on read only)
        if (can_move_on_read) {
            int ins_score = current_state_ptr->score + 1;
            size_t new_len = len_curr + 1;
            if (ins_score <= (new_len * err_rate_best) + bandwidth) {
                if (!min_scores.count({current_state_ptr->kmer, next_read_pos}) || ins_score < min_scores.at({current_state_ptr->kmer, next_read_pos})) {
                    min_scores[{current_state_ptr->kmer, next_read_pos}] = ins_score;
                    size_t new_len = len_curr + 1;
                    double new_priority_score = (new_len > 0) ? (double)ins_score / new_len : 1.0;
                    state_storage.push_front({current_state_ptr->kmer, next_read_pos, ins_score, current_state_ptr});
                    pq.push({new_priority_score, ins_score, &state_storage.front()});
                }
            }
        }
    }

    // --- Backtrack to find the best path ---
    AlignmentInfo result;
    if (!best_final_state) {
        result.success = false;
        return result;
    }
    
    const AlignmentState* current_node = best_final_state;
    while(current_node != nullptr) {
        result.path.push_back(current_node->kmer);
        current_node = current_node->prev;
    }
    std::reverse(result.path.begin(), result.path.end());

    result.score = best_final_state->score;
    result.path_label = reconstructLabelFromPath(result.path);
    result.start_kmer = result.path.front();
    result.end_kmer = result.path.back();
    size_t final_query_pos = best_final_state->read_pos;
    result.query_start = forward ? start_pos : final_query_pos;
    result.query_end = forward ? final_query_pos : start_pos;
    result.success = true;
    result.absorbed_seed_ids = absorbed_seed_ids;

    return result;
}
