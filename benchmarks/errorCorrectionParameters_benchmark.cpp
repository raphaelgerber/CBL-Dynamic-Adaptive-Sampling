#include <chrono>
#include <thread>
#include <gtest/gtest.h>
#include <fstream>
#include <chrono>
#include <random>
#include "deBruijnGraph.hpp"
#include "utils.hpp" // for randomDNA, introduceErrors
#include <malloc.h>



// --- Helpers ---
std::string randomDNA(size_t len) {
    static const char bases[] = {'A', 'C', 'G', 'T'};
    std::string result;
    result.reserve(len);
    for (size_t i = 0; i < len; ++i) {
        result += bases[rand() % 4];
    }
    return result;
}

std::string introduceErrors(std::string input, double error_rate = 0.10) {
    static thread_local std::mt19937 rng{std::random_device{}()};
    std::uniform_real_distribution<double> prob(0.0, 1.0);
    std::uniform_int_distribution<int> base_dist(0, 3);
    static const char bases[] = {'A', 'C', 'G', 'T'};

    std::string corrupted;
    corrupted.reserve(input.size());

    for (size_t i = 0; i < input.size(); ++i) {
        double r = prob(rng);
        if (r < error_rate) {
            double op = prob(rng);
            if (op < 0.1 && corrupted.size() > 0) {
                // deletion
                continue;
            } else if (op < 0.5) {
                // substitution
                char original = input[i];
                char new_base;
                do {
                    new_base = bases[base_dist(rng)];
                } while (new_base == original);
                corrupted += new_base;
            } else {
                // insertion
                corrupted += input[i];
                corrupted += bases[base_dist(rng)];
            }
        } else {
            // no error
            corrupted += input[i];
        }
    }

    return corrupted;
}

int main() {

    std::cout << "errorCorrectionParameters benchmark started...\n";

    const std::vector<size_t> prefix_lengths = {300, 350, 400, 450, 500, 550, 600, 650, 700, 750, 800, 850, 900, 950, 1000};
    const std::vector<double> error_rates = {0.01, 0.02, 0.03, 0.04, 0.05,
                                             0.06, 0.07, 0.08, 0.09, 0.10,
                                             0.11, 0.12, 0.13, 0.14, 0.15};
    const size_t num_trials = 10000;

    std::ofstream csv("results/errorCorrectionParameters/outputs/error_correction_parameters.csv");
    csv << "PrefixLength,ErrorRate,HomopolymerPruning,AvgScore,AvgTimeMs\n";

    for (size_t prefix_len : prefix_lengths) {
        for (double error_rate : error_rates) {
            for (bool prune : {false, true}) {
                
                double score_sum = 0.0;
                double time_sum_ms = 0.0;
                DeBruijnGraph dbg(true, prune ? 5 : 0, prefix_len);
                for (size_t t = 0; t < num_trials; ++t) {
                    {
                        std::string ref = randomDNA(prefix_len);
                        std::string corrupted = introduceErrors(ref, error_rate);

                        dbg.insert(ref);

                        auto start = std::chrono::high_resolution_clock::now();
                        double score = dbg.sequenceScore(corrupted);
                        auto end = std::chrono::high_resolution_clock::now();

                        score_sum += score;
                        time_sum_ms += std::chrono::duration<double, std::milli>(end - start).count();
                        dbg.remove(ref);

                        
                    } 
                    malloc_trim(0); 
                }
                
                double avg_score = score_sum / num_trials;
                double avg_time = time_sum_ms / num_trials;

                std::cout << "PrefixLength=" << prefix_len
                            << ", ErrorRate=" << error_rate
                            << ", Pruning=" << (prune ? "yes" : "no")
                            << ", AvgScore=" << avg_score
                            << ", AvgTimeMs=" << avg_time << "\n";

                csv << prefix_len << ","
                    << error_rate << ","
                    << (prune ? "yes" : "no") << ","
                    << avg_score << ","
                    << avg_time << "\n";
                
            }
        }
    }
    csv.close();

    std::cout << "\n All experiments complete. CSV results written to results/errorCorrectionParameters/output\n";
    return 0;
}
