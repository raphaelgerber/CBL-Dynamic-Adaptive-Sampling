#include <gtest/gtest.h>
#include "deBruijnGraph.hpp"
#include <string>
#include <vector>

// Helper for random DNA sequence generation
std::string randomDNA(size_t len) {
    static const char bases[] = {'A', 'C', 'G', 'T'};
    std::string result;
    result.reserve(len);
    for (size_t i = 0; i < len; ++i) {
        result += bases[rand() % 4];
    }
    return result;
}

class DeBruijnGraphTest : public ::testing::Test {
protected:
    DeBruijnGraph dbg;
    const size_t k = dbg.k();

    std::string embedKmer(const std::string& base, size_t pos) {
        std::string sequence = randomDNA(pos) + base + randomDNA(100 - pos - base.size());
        dbg.insert(sequence);
        return sequence;
    }

    std::vector<std::string> extractKmers(const std::string& seq) {
        std::vector<std::string> kmers;
        for (size_t i = 0; i <= seq.size() - k; ++i) {
            kmers.emplace_back(seq.substr(i, k));
        }
        return kmers;
    }
};

TEST_F(DeBruijnGraphTest, EmptyGraphHasNoKmers) {
    EXPECT_EQ(dbg.kmerCount(), 0u);
    std::string s = "ACGTACGTACGTACGTACGTACGTAC";
    EXPECT_FALSE(dbg.containsSequence(s));
}

TEST_F(DeBruijnGraphTest, InsertSequenceIncreasesKmerCount) {
    std::string seq = randomDNA(100);
    dbg.insert(seq);
    EXPECT_GT(dbg.kmerCount(), 0u);
}

TEST_F(DeBruijnGraphTest, ContainsSequenceFully) {
    std::string seq = randomDNA(100);
    dbg.insert(seq);
    EXPECT_TRUE(dbg.containsSequence(seq));
    EXPECT_EQ(dbg.sequenceScore(seq), 1.0);
}

TEST_F(DeBruijnGraphTest, ContainsSequencePartially) {
    std::string seq = randomDNA(100);
    std::string partial = seq.substr(0, 80);
    dbg.insert(partial);
    double percent = dbg.sequenceScore(seq);
    EXPECT_LT(percent, 1.0);
    EXPECT_GT(percent, 0.0);
}

TEST_F(DeBruijnGraphTest, EmptySequenceReturnsZeroPercentage) {
    EXPECT_EQ(dbg.sequenceScore(""), 0.0);
    std::string s = "";
    EXPECT_TRUE(dbg.containedKmerVector(s).empty());
}

TEST_F(DeBruijnGraphTest, ShorterThanKReturnsZeroPercentage) {
    EXPECT_EQ(dbg.sequenceScore(randomDNA(10)), 0.0);
}

TEST_F(DeBruijnGraphTest, containedKmerVectorCorrectness) {
    std::string seq = randomDNA(100);
    dbg.insert(seq);
    auto contained = dbg.containedKmerVector(seq);
    EXPECT_EQ(contained.size(), seq.size() - k + 1);
    for (bool val : contained) EXPECT_TRUE(val);
}

TEST_F(DeBruijnGraphTest, containedKmerVectorPartial) {
    std::string full = randomDNA(100);
    std::string partial = full.substr(0, 60);
    dbg.insert(partial);
    auto result = dbg.containedKmerVector(full);
    size_t expected_size = full.size() >= k ? full.size() - k + 1 : 0;
    EXPECT_EQ(result.size(), expected_size);
    EXPECT_LT(std::count(result.begin(), result.end(), true), (unsigned) result.size());
}

TEST_F(DeBruijnGraphTest, NextReturnsCorrectSuffixes) {
    std::string base = "ACGTACGTACGTACGTACGTACGTA";
    std::string sequence = base + "C";
    dbg.insert(sequence);
    auto result = dbg.next(base.substr(0,dbg.k()));
    EXPECT_EQ(result.size(), 1u);
    if (result.size() > 0) {
        EXPECT_EQ(result[0], sequence.substr(1,dbg.k()));
    }
}

TEST_F(DeBruijnGraphTest, hasNextPositiveAndNegative) {
    std::string base = "ACGTACGTACGTACGTACGTACGTA";
    std::string s = base + "C";
    dbg.insert(s);
    EXPECT_TRUE(dbg.hasNext(base.substr(0,dbg.k())));
    EXPECT_FALSE(dbg.hasNext("TTTTTTTTTTTTTTTTTTTTTTTTT"));
}


TEST_F(DeBruijnGraphTest, PrevReturnsCorrectPrefixes) {
    std::string base = "ACGTACGTACGTACGTACGTACGTA";
    std::string sequence = base + "C";
    dbg.insert(sequence);
    auto result = dbg.prev(sequence.substr(1,dbg.k()));
    EXPECT_EQ(result.size(), 1u);
    if (result.size() > 0) {
        EXPECT_EQ(result[0], sequence.substr(0,dbg.k()));
    }
}

TEST_F(DeBruijnGraphTest, hasPrevPositiveAndNegative) {
    std::string base = "ACGTACGTACGTACGTACGTACGTA";
    std::string s = base + "C";
    dbg.insert(s);
    EXPECT_TRUE(dbg.hasPrev(s.substr(1,dbg.k())));
    EXPECT_FALSE(dbg.hasPrev("TTTTTTTTTTTTTTTTTTTTTTTTT"));
}

TEST_F(DeBruijnGraphTest, MultipleSequencesAggregateCorrectly) {
    std::string seq1 = randomDNA(100);
    std::string seq2 = randomDNA(100);
    dbg.insert(seq1);
    dbg.insert(seq2);
    EXPECT_TRUE(dbg.containsSequence(seq1));
    EXPECT_TRUE(dbg.containsSequence(seq2));
    EXPECT_GT(dbg.kmerCount(), 0u);
}

