#include <gtest/gtest.h>
#include "cbl.hpp"
#include <string>
#include <vector>
#include "utils.hpp"
#include <filesystem>
#include "deBruijnGraph.hpp"
std::string randomDNA(size_t len) {
    static const char bases[] = {'A', 'C', 'G', 'T'};
    std::string result;
    result.reserve(len);
    for (size_t i = 0; i < len; ++i) {
        result += bases[rand() % 4];
    }
    return result;
}

void checkGapResult(const std::vector<bool>& presence,
                    const std::vector<std::pair<size_t, size_t>>& expected_gaps) {
    auto gaps = findGaps(presence);
    ASSERT_EQ(gaps.size(), expected_gaps.size()) << "Mismatch in number of gaps";
    for (size_t i = 0; i < expected_gaps.size(); ++i) {
        EXPECT_EQ(gaps[i], expected_gaps[i]) << "Mismatch at gap index " << i;
    }
}

void checkNoGaps(const std::vector<bool>& presence) {
    auto gaps = findGaps(presence);
    EXPECT_TRUE(gaps.empty()) << "Expected no gaps, but found some.";
}

TEST(SingleGap, NoGap) {
    DeBruijnGraph dbg;
    auto seq = randomDNA(100);
    dbg.insert(seq);
    auto vec = dbg.containedKmerVector(seq);
    checkNoGaps(vec);
}

TEST(SingleGap, GapLengthKinsert) {
    DeBruijnGraph dbg(false);
    std::string ref = "ACGTACGTACGTACCGTACGTACGTAGCGTACGTACGTGACGTACGTCACGTACTGTACGTACGTAACGTCGATTAGCTGGTACTACACATA";
    dbg.insert(ref);
    std::string read = ref.substr(0, 50) + "A" + ref.substr(50);
    auto vec = dbg.containedKmerVector(read);
    checkGapResult(vec,
                   {{50 - dbg.k(), 50 + 1}});
}

TEST(SingleGap, GapLengthKmissmatch) {
    DeBruijnGraph dbg(false);
    std::string ref = "ACGTACGTACGTACCGTACGTACGTAGCGTACGTACGTGACGTACGTCACGTACTGTACGTACGTAACGTCGATTAGCTGGTACTACACATA";
    dbg.insert(ref);
    std::string read = ref.substr(0, 50) + "T" + ref.substr(51);
    auto vec = dbg.containedKmerVector(read);
    checkGapResult(vec,
                   {{50 - dbg.k(), 50 + 1}});
}

TEST(SingleGap, GapLengthKmin1) {
    DeBruijnGraph dbg(false);
    std::string ref = "ACGTACGTACGTACCGTACGTACGTAGCGTACGTACGTGACGTACGTACGTACGTACGTACGTACGTCGATTACTGGTACTAACATA";
    dbg.insert(ref);
    std::string read = ref.substr(0, 50) + ref.substr(49);
    auto vec = dbg.containedKmerVector(read);
    checkGapResult(vec,
                   {{50 - dbg.k(), 50}});
}

TEST(SingleGap, GapLongerK) {
    DeBruijnGraph dbg(false);
    std::string ref = "ACGTACGTACGTACCGTACGTACGTAGCGTACGTACGTGACGTACGTCACGTACTGTACGTACGTAACGTCGATTAGCTGGTACTACACATA";
    dbg.insert(ref);
    std::string read = ref.substr(0, 50) + "T" + "T" + ref.substr(51);
    auto vec = dbg.containedKmerVector(read);
    checkNoGaps(vec);
}

TEST(SingleGap, GapShorterK) {
    DeBruijnGraph dbg(false);
    auto seq = randomDNA(100);
    dbg.insert(seq);
    seq = seq.substr(0, 50) + "A" + seq.substr(50);
    auto vec = dbg.containedKmerVector(seq);
    vec[50 - dbg.k() + 2] = 1;
    vec[50] = 1;
    checkNoGaps(vec);
}

TEST(SingleGap, GapNoPositive) {
    DeBruijnGraph dbg(false);
    auto seq = randomDNA(100);
    dbg.insert(seq);
    auto seq2 = randomDNA(100);
    auto vec = dbg.containedKmerVector(seq2);
    checkNoGaps(vec);
}

TEST(SingleGap, GapAtStart) {
    DeBruijnGraph dbg(false);
    std::string seq = "ACGTACGTACGTACCGTACGTACGTAGCGTACGTACGTGACGTACGTCACGTACTGTACGTACGTAACGTCGATTAGCTGGTACTACACATA";
    dbg.insert(seq);
    seq = "T" + seq;
    auto vec = dbg.containedKmerVector(seq);
    checkNoGaps(vec);
}

TEST(SingleGap, GapAtEnd) {
    DeBruijnGraph dbg(false);
    std::string seq = "ACGTACGTACGTACCGTACGTACGTAGCGTACGTACGTGACGTACGTCACGTACTGTACGTACGTAACGTCGATTAGCTGGTACTACACATA";
    dbg.insert(seq);
    seq = seq + "A";
    auto vec = dbg.containedKmerVector(seq);
    checkNoGaps(vec);
}
