#pragma once
#include <cstddef>
#include <cstdint>
#include <vector>
#include <iostream>
#include <cstring>
#include <stdexcept>

/**
 * @brief A class representing a Conway-Bromage-Lyndon (CBL) datastructures for storing k-mers.
 */
class CBL {

    void* cblPtr;

    public:
        
        
        CBL();
        ~CBL();

        /**
         * @brief Saves the CBL instance to a file.
         * 
         * @param pathToFile The path to the file where the CBL instance will be saved.
         */
        void saveToFile(const char* pathToFile) const;

        /**
         * @brief Loads a CBL instance from a file.
         * 
         * @param pathToFile The path to the file from which the CBL instance will be loaded.
         * @return A pointer to the loaded CBL instance.
         * @throws std::runtime_error if loading fails.
         */
        static CBL* loadFromFile(const char* pathToFile);

        /**
         * @brief Inserts a k-mer into the CBL.
         * 
         * @param kmer_str The k-mer string to be inserted.
         * @return true if the k-mer was successfully inserted, false if it already exists.
         */
        bool insertKmer(const std::string kmer_str);

        /**
         * @brief Inserts a sequence into the CBL.
         * 
         * @param sequence The sequence string to be inserted.
         */
        void insertSeq(const std::string sequence_str);

        /**
         * @brief Removes a k-mer from the CBL.
         * 
         * @param kmer The k-mer string to be removed.
         * @return true if the k-mer was successfully removed, false if it did not exist.
         */
        bool removeKmer(const std::string kmer_str);

        /**
         * @brief Removes a sequence from the CBL.
         * 
         * @param sequence The sequence string to be removed.
         */
        void removeSeq(const std::string sequence_str);

        /**
         * @brief Checks if a k-mer exists in the CBL.
         * 
         * @param kmer The k-mer string to check.
         * @return true if the k-mer exists, false otherwise.
         */
        bool containsKmer(const std::string kmer_str) const;

        /**
         * @brief Checks if a sequence is fully contained in the CBL.
         * 
         * @param sequence The sequence string to check.
         * @return true if the sequence is fully contained, false otherwise.
         */
        bool containsAll(const std::string sequence_str) const;

        /**
         * @brief Checks if a sequence is partially contained in the CBL.
         * 
         * @param sequence The sequence string to check.
         * @return A vector of booleans indicating which k-mers in the sequence are contained in the CBL.
         */
        std::vector<bool> containsSeq(const std::string sequence_str) const;

        /**
         * @brief Checks if the CBL is in a canonical form.
         * 
         * @return true if the CBL is canonical, false otherwise.
         */
        bool isCanonical() const;

        bool isEmpty() const;

        /**
         * @brief Returns the number of k-mers stored in the CBL.
         * @return The number of k-mers in the CBL.
         */
        size_t kmerCount() const;

        /**
         * @brief Merges multiple CBL instances into a single CBL.
         * 
         * @param cbls A vector of pointers to CBL instances to be merged.
         * @return A pointer to the new merged CBL instance.
         * @throws std::runtime_error if the merge fails.
         */
        static CBL* merge(const std::vector<CBL*>& cbls);

        /**
         * @brief Intersects multiple CBL instances to find common k-mers.
         *
         * @param cbls A vector of pointers to CBL instances to be intersected.
         * @return A pointer to a new CBL instance containing k-mers that are present in all input CBLs.
         * @throws std::runtime_error if the intersection fails.
         */
        static CBL* intersect(const std::vector<CBL*>& cbls);
    
};
