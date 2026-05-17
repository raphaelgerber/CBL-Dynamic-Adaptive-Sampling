#include "cbl.hpp"

// Rust -> C bindings
extern "C" {
    void* initCBL();
    void deleteCBL(void*);
    void save_to_file(const void* cbl, const char* path);
    void* load_from_file(const char* path);
    bool insert_kmer(void*, const uint8_t*, size_t);
    bool contains_kmer(const void*, const uint8_t*, size_t);
    bool contains_all(const void*, const uint8_t*, size_t);
    bool is_canonical(const void*);
    bool is_empty(const void*);
    bool remove_kmer(void*, const uint8_t*, size_t);
    void insert_seq(void*, const uint8_t*, size_t);
    void remove_seq(void*, const uint8_t*, size_t);
    size_t kmer_count(const void*);
    void* mergeCBL(void** cbls, size_t count);
    void* intersectCBL(void** cbls, size_t count);

    struct BoolVec {
        bool* ptr;
        size_t len;
    };
    BoolVec contains_seq(const void*, const uint8_t*, size_t);
    void    free_bool_vec(BoolVec);
}

CBL::CBL() {
    cblPtr = initCBL();
    if (!cblPtr)
        throw std::runtime_error("Failed to initialize CBL");
}

CBL::~CBL() {
    if (cblPtr) deleteCBL(cblPtr);
}

void CBL::saveToFile(const char* pathToFile) const {
    save_to_file(cblPtr, pathToFile);
}

CBL* CBL::loadFromFile(const char* pathToFile) {
    void* ptr = load_from_file(pathToFile);
    if (!ptr)
        throw std::runtime_error("Failed to load CBL from file");
    CBL* cbl = new CBL();
    cbl->cblPtr = ptr;
    return cbl;
}

bool CBL::insertKmer(const std::string kmer_str) {
    const uint8_t* kmer = reinterpret_cast<const uint8_t*>(kmer_str.data());
    const size_t len = kmer_str.size();
    return insert_kmer(cblPtr, kmer, len);
}

void CBL::insertSeq(const std::string sequence_str) {
    const uint8_t* sequence = reinterpret_cast<const uint8_t*>(sequence_str.data());
    const size_t len = sequence_str.size();
    insert_seq(cblPtr, sequence, len);
}

bool CBL::removeKmer(const std::string kmer_str) {
    const uint8_t* kmer = reinterpret_cast<const uint8_t*>(kmer_str.data());
    const size_t len = kmer_str.size();
    return remove_kmer(cblPtr, kmer, len);
}


void CBL::removeSeq(const std::string sequence_str) {
    const uint8_t* sequence = reinterpret_cast<const uint8_t*>(sequence_str.data());
    const size_t len = sequence_str.size();
    remove_seq(cblPtr, sequence, len);
}


bool CBL::containsKmer(const std::string kmer_str) const {
    const uint8_t* kmer = reinterpret_cast<const uint8_t*>(kmer_str.data());
    const size_t len = kmer_str.size();
    return contains_kmer(cblPtr, kmer, len);
}

bool CBL::containsAll(const std::string sequence_str) const {
    const uint8_t* sequence = reinterpret_cast<const uint8_t*>(sequence_str.data());
    const size_t len = sequence_str.size();
    return contains_all(cblPtr, sequence, len);
}

std::vector<bool> CBL::containsSeq(const std::string sequence_str) const {
    const uint8_t* sequence = reinterpret_cast<const uint8_t*>(sequence_str.data());
    const size_t len = sequence_str.size();
    BoolVec result = contains_seq(cblPtr, sequence, len);
    std::vector<bool> vec(result.ptr, result.ptr + result.len);
    free_bool_vec(result);
    return vec;
}

bool CBL::isCanonical() const {
    return is_canonical(cblPtr);
}

bool CBL::isEmpty() const {
    return is_empty(cblPtr);
}


size_t CBL::kmerCount() const {
    return kmer_count(cblPtr);
}



CBL* CBL::merge(const std::vector<CBL*>& cbls) {
    std::vector<void*> ptrs;
    for (CBL* cbl : cbls) {
        ptrs.push_back(cbl->cblPtr);
    }
    void* merged = mergeCBL(ptrs.data(), ptrs.size());
    if (!merged)
        throw std::runtime_error("Failed to merge CBLs");
    CBL* result = new CBL();
    result->cblPtr = merged;
    return result;
}

CBL* CBL::intersect(const std::vector<CBL*>& cbls) {
    std::vector<void*> ptrs;
    for (CBL* cbl : cbls) {
        ptrs.push_back(cbl->cblPtr);
    }
    void* isect = intersectCBL(ptrs.data(), ptrs.size());
    if (!isect)
        throw std::runtime_error("Failed to intersect CBLs");
    CBL* result = new CBL();
    result->cblPtr = isect;
    return result;
}
