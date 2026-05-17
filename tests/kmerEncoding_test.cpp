#include <gtest/gtest.h>
#include <string>
#include <vector>
#include "utils.hpp"
#include <filesystem>

std::string randomDNA(size_t len) {
    static const char bases[] = {'A', 'C', 'G', 'T'};
    std::string result;
    result.reserve(len);
    for (size_t i = 0; i < len; ++i) {
        result += bases[rand() % 4];
    }
    return result;
}

char uintToChar(uint64_t value) {
    switch (value) {
        case 0b00: return 'A';
        case 0b01: return 'C';
        case 0b11: return 'G';
        case 0b10: return 'T';
        default: throw std::invalid_argument("Invalid base value");
    }
}
std::string uintToString(std::vector<uint64_t> vec) {
    std::string result;
    for (size_t i = 0; i < K; ++i) {
        result = uintToChar((vec[0] &0b11)) + result;
        vec[0] >>= 2;
    }
    for (size_t i = 1; i < vec.size(); ++i) {
        result += uintToChar((vec[i] & 0b11));
    }
    return result;
}



TEST(SequenceEncoding, EncodeSmallSequence) {
    std::string sequence = randomDNA(K + 10);
    std::vector<uint64_t> encoded = encodeSequenceToUint64(sequence);
    ASSERT_EQ(encoded.size(), 11u) << "Encoded sequence should have 11 elements";
    std::string decoded = uintToString(encoded);
    ASSERT_EQ(decoded, sequence) << "Decoded sequence does not match original";
}

TEST(SequenceEncoding, LargeSequence) {
    std::string sequence = randomDNA(100000);
    std::vector<uint64_t> encoded = encodeSequenceToUint64(sequence);
    ASSERT_GT(encoded.size(), 2u) << "Encoded sequence should have more than 2 elements";
    std::string decoded = uintToString(encoded);
    ASSERT_EQ(decoded, sequence) << "Decoded sequence does not match original";
}



TEST(SequenceEncoding, singleKmer) {
    std::string sequence = randomDNA(K);
    std::vector<uint64_t> encoded = encodeSequenceToUint64(sequence);
    ASSERT_EQ(encoded.size(), 1u) << "Encoded sequence should have 1 element";
    std::string decoded = uintToString(encoded);
    ASSERT_EQ(decoded, sequence) << "Decoded sequence does not match original";
}

TEST(SequenceEncoding, EmptySequence) {
    std::string sequence = "";
    std::vector<uint64_t> encoded = encodeSequenceToUint64(sequence);
    ASSERT_TRUE(encoded.empty()) << "Encoded empty sequence should be empty";
}

TEST(SequenceEncoding, TooShortSequence) {
    std::string sequence = randomDNA(K-1);
    std::vector<uint64_t> encoded = encodeSequenceToUint64(sequence);
    ASSERT_TRUE(encoded.empty()) << "Encoded short sequence should be empty";
}

TEST(SequenceDecoding, EncodeDecode) {
    std::string sequence = randomDNA(K);
    std::vector<uint64_t> encoded = encodeSequenceToUint64(sequence);
    ASSERT_TRUE(encoded.size() == 1);
    ASSERT_TRUE(decodeUint64KmerToString(encoded[0]) == sequence);

}
