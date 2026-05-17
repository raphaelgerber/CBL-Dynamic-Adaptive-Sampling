#include <gtest/gtest.h>
#include "cbl.hpp"
#include <string>
#include <vector>
#include "utils.hpp"
#include <filesystem>

class CBLTest : public ::testing::Test {
protected:
    CBL* cbl;

    void SetUp() override {
        cbl = new CBL();
    }

    void TearDown() override {
        delete cbl;
    }
};

std::string randomKmer(size_t length = K) {
    static const char bases[] = {'A', 'C', 'G', 'T'};

    std::string result;
    result.reserve(length);
    for (size_t i = 0; i < length; ++i) {
        int randomNum = rand() % 4;
        result += bases[randomNum];
    }
    return result;
}

TEST_F(CBLTest, InitIsEmptyAndZeroCount) {
    EXPECT_TRUE(cbl->isEmpty());
    EXPECT_EQ(cbl->kmerCount(), (size_t) 0);
}

TEST_F(CBLTest, InsertKmersAndCheckStatus) {
    EXPECT_TRUE(cbl->insertKmer(randomKmer()));
    EXPECT_TRUE(cbl->insertKmer(randomKmer()));
    EXPECT_FALSE(cbl->isEmpty());
    EXPECT_EQ(cbl->kmerCount(), (long unsigned int) 2);
}

TEST_F(CBLTest, ContainsPositive) {
    std::string kmer = randomKmer();
    cbl->insertKmer(kmer);
    EXPECT_TRUE(cbl->containsKmer(kmer));
    EXPECT_TRUE(cbl->containsAll(kmer));
    std::vector<bool> result = cbl->containsSeq(kmer);
    ASSERT_EQ(result.size(), (long unsigned int) 1);
    EXPECT_TRUE(result[0]);
}

TEST_F(CBLTest, ContainsNegative) {
    std::string newkmer = randomKmer();
    EXPECT_FALSE(cbl->containsKmer(newkmer));
    EXPECT_FALSE(cbl->containsAll(newkmer));
    std::vector<bool> result = cbl->containsSeq(newkmer);
    ASSERT_EQ(result.size(), (long unsigned int) 1);
    EXPECT_FALSE(result[0]);
}

TEST_F(CBLTest, InsertAndRemoveSequence) {
    std::string seq = randomKmer(100);
    cbl->insertSeq(seq);
    EXPECT_FALSE(cbl->isEmpty());
    EXPECT_GT(cbl->kmerCount(), (long unsigned int)0);

    cbl->removeSeq(seq);
    EXPECT_TRUE(cbl->isEmpty());
    EXPECT_EQ(cbl->kmerCount(), (long unsigned int) 0);
}

TEST_F(CBLTest, InsertSequenceAndTestContainsKmer) {
    std::string seq = randomKmer(100);
    cbl->insertSeq(seq);
    EXPECT_FALSE(cbl->isEmpty());
    EXPECT_GT(cbl->kmerCount(), (long unsigned int) 0);
    for (int i = 0; i < 75; ++i) {
        EXPECT_TRUE(cbl-> containsKmer(seq.substr(i, K)));
    }

    cbl->removeSeq(seq);
    EXPECT_TRUE(cbl->isEmpty());
    EXPECT_EQ(cbl->kmerCount(), (long unsigned int) 0);
}

TEST_F(CBLTest, RemoveNonExistentKmer) {
    std::string falsekmer = randomKmer();
    EXPECT_FALSE(cbl->removeKmer(falsekmer));
}

TEST(CBLStandaloneTest, SaveAndLoadCBL) {
    CBL* cbl1 = new CBL();
    std::string kmer = randomKmer();
    cbl1->insertKmer(kmer);
    cbl1->saveToFile("test.cbl");
    EXPECT_TRUE(std::filesystem::exists("test.cbl"));
    delete cbl1;

    CBL* cbl2 = CBL::loadFromFile("test.cbl");
    EXPECT_TRUE(cbl2->containsKmer(kmer));
    std::filesystem::remove("test.cbl");
    delete cbl2;
}

TEST(CBLStandaloneTest, MergeEmptyCBLs) {
    CBL a, b;
    std::vector<CBL*> list = {&a, &b};
    CBL* merged = CBL::merge(list);
    EXPECT_TRUE(merged->isEmpty());
    delete merged;
}

TEST(CBLStandaloneTest, IntersectEmptyCBLs) {
    CBL a, b;
    std::vector<CBL*> list = {&a, &b};
    CBL* inter = CBL::intersect(list);
    EXPECT_TRUE(inter->isEmpty());
    delete inter;
}

TEST(CBLStandaloneTest, MergeIdenticalCBLs) {
    CBL a;
    std::string kmer = randomKmer();
    a.insertKmer(kmer);
    std::vector<CBL*> list = {&a, &a};
    CBL* merged = CBL::merge(list);
    EXPECT_TRUE(merged->containsKmer(kmer));
    delete merged;
}

TEST(CBLStandaloneTest, IntersectIdenticalCBLs) {
    CBL a;
    std::string kmer = randomKmer();
    a.insertKmer(kmer);
    std::vector<CBL*> list = {&a, &a};
    CBL* inter = CBL::intersect(list);
    EXPECT_TRUE(inter->containsKmer(kmer));
    delete inter;
}

TEST(CBLStandaloneTest, MergeDisjointCBLs) {
    CBL a, b;
    std::string kmer1 = randomKmer();
    std::string kmer2 = randomKmer();
    a.insertKmer(kmer1);
    b.insertKmer(kmer2);
    std::vector<CBL*> list = {&a, &b};
    CBL* merged = CBL::merge(list);
    EXPECT_TRUE(merged->containsKmer(kmer1));
    EXPECT_TRUE(merged->containsKmer(kmer2));
    delete merged;
}

TEST(CBLStandaloneTest, IntersectDisjointCBLs) {
    CBL a, b;
    std::string kmer1 = randomKmer();
    std::string kmer2 = randomKmer();
    std::string kmer3 = randomKmer();
    a.insertKmer(kmer1);
    b.insertKmer(kmer2);
    a.insertKmer(kmer3);
    b.insertKmer(kmer3);
    std::vector<CBL*> list = {&a, &b};
    CBL* inter = CBL::intersect(list);
    EXPECT_FALSE(inter->containsKmer(kmer1));
    EXPECT_FALSE(inter->containsKmer(kmer2));
    EXPECT_TRUE(inter->containsKmer(kmer3));
    delete inter;
}

TEST(CBLStandaloneTest, MergeMultipleCBLs) {
    CBL a, b, c;
    std::string kmer1 = randomKmer();
    std::string kmer2 = randomKmer();
    std::string kmer3 = randomKmer();
    a.insertKmer(kmer1);
    b.insertKmer(kmer2);
    c.insertKmer(kmer3);
    std::vector<CBL*> list = {&a, &b, &c};
    CBL* merged = CBL::merge(list);
    EXPECT_TRUE(merged->containsKmer(kmer1));
    EXPECT_TRUE(merged->containsKmer(kmer2));
    EXPECT_TRUE(merged->containsKmer(kmer3));
    delete merged;
}

TEST(CBLStandaloneTest, IntersectMultipleCBLs) {
    CBL a, b, c;
    std::string kmer1 = randomKmer();
    std::string kmer2 = randomKmer();
    std::string kmer3 = randomKmer();
    std::string kmer4 = randomKmer();
    std::string kmer5 = randomKmer();
    a.insertKmer(kmer1);
    b.insertKmer(kmer2);
    c.insertKmer(kmer3);
    a.insertKmer(kmer4);
    b.insertKmer(kmer4);
    a.insertKmer(kmer5);
    b.insertKmer(kmer5);
    c.insertKmer(kmer5);
    std::vector<CBL*> list = {&a, &b, &c};
    CBL* inter = CBL::intersect(list);
    EXPECT_FALSE(inter->containsKmer(kmer1));
    EXPECT_FALSE(inter->containsKmer(kmer2));
    EXPECT_FALSE(inter->containsKmer(kmer3));
    EXPECT_FALSE(inter->containsKmer(kmer4));
    EXPECT_TRUE(inter->containsKmer(kmer5));
    delete inter;
}

