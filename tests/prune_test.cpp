#include <gtest/gtest.h>
#include "deBruijnGraph.hpp"

class HomopolymerPruneTest : public ::testing::Test {
protected:
    std::string pruneWithMaxRun(const std::string& input, size_t max_run) {
        DeBruijnGraph dbg(false,
                          max_run,
                          0,
                          1.0,
                          0.0);
        std::string seq = input;
        dbg.pruneHomopolymers(seq);
        return seq;
    }
};



TEST_F(HomopolymerPruneTest, MaxRunLengthZeroDoesNothing) {
    EXPECT_EQ(pruneWithMaxRun("", 0), "");
    EXPECT_EQ(pruneWithMaxRun("A", 0), "A");
    EXPECT_EQ(pruneWithMaxRun("AAAA", 0), "AAAA");
    EXPECT_EQ(pruneWithMaxRun("AAGGGTTTCCCAAAGGG", 0), "AAGGGTTTCCCAAAGGG");
}

TEST_F(HomopolymerPruneTest, NoHomopolymersShouldRemainUnchanged) {
    std::string seq = "ACGTACGTACGT";
    for (size_t max_run = 1; max_run <= 10; ++max_run) {
        EXPECT_EQ(pruneWithMaxRun(seq, max_run), seq);
    }
}

TEST_F(HomopolymerPruneTest, SingleLongHomopolymerTrimmed) {
    EXPECT_EQ(pruneWithMaxRun("AAAAAA", 3), "AAA");
    EXPECT_EQ(pruneWithMaxRun("CCCCCC", 1), "C");
    EXPECT_EQ(pruneWithMaxRun("GGGGGG", 0), "GGGGGG"); 
}

TEST_F(HomopolymerPruneTest, MultipleHomopolymersTrimmed) {
    EXPECT_EQ(pruneWithMaxRun("AAAACCCCTTTTGGGG", 2), "AACCTTGG");
    EXPECT_EQ(pruneWithMaxRun("AATTCCGG", 1), "ATCG");
}

TEST_F(HomopolymerPruneTest, MixedSequenceWithAllowedRuns) {
    EXPECT_EQ(pruneWithMaxRun("AAGGTTCC", 2), "AAGGTTCC");
    EXPECT_EQ(pruneWithMaxRun("AAAGGGTTTCC", 3), "AAAGGGTTTCC");
    EXPECT_EQ(pruneWithMaxRun("AAAGGGTTTCC", 2), "AAGGTTCC");
    EXPECT_EQ(pruneWithMaxRun("AAAGGGTTTCC", 1), "AGTC");
}

TEST_F(HomopolymerPruneTest, AlternatingHomopolymers) {
    EXPECT_EQ(pruneWithMaxRun("AAAACCCCGGGGTTTT", 3), "AAACCCGGGTTT");
    EXPECT_EQ(pruneWithMaxRun("AAAACCCCGGGGTTTT", 2), "AACCGGTT");
    EXPECT_EQ(pruneWithMaxRun("AAAACCCCGGGGTTTT", 1), "ACGT");
}

TEST_F(HomopolymerPruneTest, EmptyStringRemainsEmpty) {
    EXPECT_EQ(pruneWithMaxRun("", 1), "");
}

TEST_F(HomopolymerPruneTest, SingleCharacterRemainsUntouched) {
    EXPECT_EQ(pruneWithMaxRun("A", 0), "A");
    EXPECT_EQ(pruneWithMaxRun("T", 5), "T");
}

TEST_F(HomopolymerPruneTest, ShorterThanMaxRunUnchanged) {
    EXPECT_EQ(pruneWithMaxRun("AAA", 5), "AAA");
    EXPECT_EQ(pruneWithMaxRun("CC", 3), "CC");
}

TEST_F(HomopolymerPruneTest, RunExactlyEqualToMaxRun) {
    EXPECT_EQ(pruneWithMaxRun("AAA", 3), "AAA");
    EXPECT_EQ(pruneWithMaxRun("AAAA", 3), "AAA");
    EXPECT_EQ(pruneWithMaxRun("GGGGG", 5), "GGGGG");
    EXPECT_EQ(pruneWithMaxRun("GGGGGG", 5), "GGGGG");
}

TEST_F(HomopolymerPruneTest, RealisticMixedContent) {
    std::string input = "AATTTTGCCCCGT";
    EXPECT_EQ(pruneWithMaxRun(input, 2), "AATTGCCGT");
    EXPECT_EQ(pruneWithMaxRun(input, 3), "AATTTGCCCGT");
}

TEST_F(HomopolymerPruneTest, RandomizedHomopolymerNoise) {
    std::string base = "AAACCCGGGTTTASJDLKJDLKASHJFLKAJSHFLJASFHALJKSRHFKLJARSHKLASJHFKLJHSAFKJHSFASFHJFHFHFFFFFFFFFFFFFFFFFFFFFFHJSKDHKJSADHAKSAAAAAAAAAAAAAAAAAAAAAAAAAADHSJKDHKSDJHAAAAAAAAAAAAAAAAAAAHFJKDHFJKDFHDSFBDSFJHDFFFFFHHJDHFFHFFAAAAA";
    std::string modified = pruneWithMaxRun(base, 2);
    for (size_t i = 1; i < modified.size(); ++i) {
        if (modified[i] == modified[i - 1]) {
            size_t count = 2;
            while (i + 1 < modified.size() && modified[i + 1] == modified[i]) {
                count++;
                i++;
            }
            EXPECT_LE(count, 2u);
        }
    }
}
