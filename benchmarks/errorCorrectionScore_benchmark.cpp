#include "deBruijnGraph.hpp"
#include <random>
#include <assert.h>

// --- Helpers ---
std::string randomDNA(size_t len) {
    static const char bases[] = {'A', 'C', 'G', 'T'};
    std::string result;
    result.reserve(len);
    int run = 0;
    srand(24082025);
    for (size_t i = 0; i < len; ++i) {
        if (run >= 5) {
            result += result[i-1] == 'A' ? 'C' : 'A'; // alternate base to avoid long homopolymers
            run = 1;
        } else {
            result += bases[rand() % 4];
            run++;
        }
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
            corrupted += input[i];
        }
    }

    return corrupted;
}

int main() {

    std::cout << "errorCorrectionScore benchmark started...\n";

    const size_t runs = 10000;
    const std::vector<double> error_rates = {
        0.01, 0.02, 0.03, 0.04, 0.05,
        0.06, 0.07, 0.08, 0.09, 0.10,
        0.11, 0.12, 0.13, 0.14, 0.15
    };

    DeBruijnGraph dbgf(false, 0);
    DeBruijnGraph dbgt(true, 0);

    std::ofstream out("results/errorCorrectionScore/outputs/errorCorrectionScore.csv");
    out << "PrefixLength,ErrorRate,AvgUncorrected,AvgCorrected\n";

    for (size_t L = 300; L <= 1000; L += 50) {


        for (double e : error_rates) {
            double total_uncorrected = 0.0;
            double total_corrected = 0.0;

            std::cout << "Processing random DNA with prefix length " << L << " and error rate " << e << ": ";
    
            for (size_t i = 0; i < runs; ++i) {
                std::string ref = randomDNA(L);
                std::string corrupted = introduceErrors(ref, e);
    
                
                dbgf.insert(ref);
                dbgt.insert(ref);
    
                double score_uncorrected = dbgf.sequenceScore(corrupted);
                double score_corrected = dbgt.sequenceScore(corrupted);
                
                total_uncorrected += score_uncorrected;
                total_corrected += score_corrected;
                dbgf.remove(ref); 
                dbgt.remove(ref);
            }
    
            double avg_uncorrected = total_uncorrected / runs;
            double avg_corrected = total_corrected / runs;
            std::cout << "Corrected score= " << avg_corrected << "; Uncorrected score= " << avg_uncorrected << "; difference= " << (avg_corrected - avg_uncorrected) * 100 << "%.\n";
    
            out << L << "," << e << "," << avg_uncorrected << "," << avg_corrected << "\n";
    
            assert(avg_corrected >= avg_uncorrected);
            assert(avg_corrected > 0.0);
            assert(avg_uncorrected < 1.0);
        }
    }

    std::cout << "\n All experiments complete. CSV results written to results/errorCorrectionScore/output\n";

    out.close();
}
