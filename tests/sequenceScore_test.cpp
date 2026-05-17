#include <gtest/gtest.h>
#include "deBruijnGraph.hpp"
#include <string>
#include <vector>
#include <random>

// --- Helpers ---
std::string randomDNA(size_t len) {
    static const char bases[] = {'A', 'C', 'G', 'T'};
    std::string result;
    result.reserve(len);
    int run = 0;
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
            if (op < 0.33 && corrupted.size() > 0) {
                // deletion: skip this base
                continue;
            } else if (op < 0.66) {
                // substitution: change base
                char original = input[i];
                char new_base;
                do {
                    new_base = bases[base_dist(rng)];
                } while (new_base == original);
                corrupted += new_base;
            } else {
                // insertion: add a random base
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

class SequenceScoreTest : public ::testing::Test {
protected:
    DeBruijnGraph dbgt = DeBruijnGraph(true, 0);
    DeBruijnGraph dbgf = DeBruijnGraph(false, 0);
    const size_t k = 15;

    
};

TEST_F(SequenceScoreTest, EmptySequenceReturnsZero) {
    EXPECT_EQ(dbgf.sequenceScore(""), 0.0);
    EXPECT_EQ(dbgt.sequenceScore(""), 0.0);
}

TEST_F(SequenceScoreTest, SequenceShorterThanKReturnsZero) {
    EXPECT_EQ(dbgf.sequenceScore("ACGTACGTACGT"), 0.0);
    EXPECT_EQ(dbgt.sequenceScore("ACGTACGTACGT"), 0.0);
}

TEST_F(SequenceScoreTest, FullMatchReturnsOne) {
    std::string seq = randomDNA(100);
    dbgf.insert(seq);
    dbgt.insert(seq);
    EXPECT_NEAR(dbgf.sequenceScore(seq), 1.0, 0.001);
    EXPECT_NEAR(dbgt.sequenceScore(seq), 1.0, 0.001);
}

TEST_F(SequenceScoreTest, NoMatchReturnsZero) {
    std::string inserted = randomDNA(100);
    std::string test = std::string(100, 'A'); 
    dbgf.insert(inserted);
    dbgt.insert(inserted);
    EXPECT_EQ(dbgf.sequenceScore(test), 0.0);
    EXPECT_EQ(dbgt.sequenceScore(test), 0.0);
}

TEST_F(SequenceScoreTest, PartialMatchHasLowerScore) {
    std::string seq = randomDNA(100);
    std::string partial = seq.substr(0, 75);
    dbgf.insert(partial);
    double score = dbgf.sequenceScore(seq);
    EXPECT_GT(score, 0.0);
    EXPECT_LT(score, 1.0);
}

TEST_F(SequenceScoreTest, ErrorCorrectionBaseswap) {
    // Create two inserted chunks with a gap between them
    std::string ref = randomDNA(100);
    std::string read = ref.substr(0,50) + "T" + ref.substr(51); 

    dbgf.insert(ref);
    dbgt.insert(ref);

    double score_no_corr = dbgf.sequenceScore(read);
    double score_with_corr = dbgt.sequenceScore(read);
    EXPECT_EQ(score_no_corr, (100.0 - 2 * dbgf.k() + 1)/(100.0 - dbgf.k() + 1));
    EXPECT_EQ(score_with_corr, 1.0);
    EXPECT_LT(score_no_corr, score_with_corr); 
    EXPECT_GT(score_with_corr, 0.0);
}

TEST_F(SequenceScoreTest, ErrorCorrectionInsertion) {
    // Create two inserted chunks with a gap between them
    std::string ref = randomDNA(100);
    std::string read = ref.substr(0,50) + "T" + ref.substr(50);
    std::string kmer1, kmer2;
    kmer1 = ref.substr(50 - dbgt.k(), dbgt.k());
    kmer2 = ref.substr(50, dbgt.k());

    dbgf.insert(ref); 
    dbgt.insert(ref);
    ASSERT_TRUE(dbgt.compatibleViaNextOrPrev(kmer1, kmer2));
    EXPECT_EQ(findGaps(dbgf.containedKmerVector(read)).size(), 1u);
    double score_no_corr = dbgf.sequenceScore(read);
    double score_with_corr = dbgt.sequenceScore(read);
    EXPECT_EQ(score_no_corr, (101.0 - 2 * dbgf.k() + 1) / (101.0 - dbgf.k() + 1));
    EXPECT_EQ(score_with_corr, 1.0);
    EXPECT_LT(score_no_corr, score_with_corr); 
    EXPECT_GT(score_with_corr, 0.0);
}

TEST_F(SequenceScoreTest, ErrorCorrectionDeletion) {
    // Create two inserted chunks with a gap between them
    std::string ref = randomDNA(100);
    std::string read = ref.substr(0,50) + ref.substr(51); 

    dbgf.insert(ref); 
    dbgt.insert(ref);
    double score_no_corr = dbgf.sequenceScore(read);
    double score_with_corr = dbgt.sequenceScore(read);
    EXPECT_EQ(score_no_corr, (99.0 - 2 * dbgf.k() + 2) / (99.0 - dbgf.k() + 1));
    EXPECT_EQ(score_with_corr, 1.0);
    EXPECT_LT(score_no_corr, score_with_corr); 
    EXPECT_GT(score_with_corr, 0.0);
}

TEST_F(SequenceScoreTest, ScoreBetweenZeroAndOne) {
    std::string seq = randomDNA(100);
    std::string prefix = seq.substr(0, 50);
    dbgf.insert(prefix);
    double score = dbgf.sequenceScore(seq);
    EXPECT_GT(score, 0.0);
    EXPECT_LT(score, 1.0);
}


