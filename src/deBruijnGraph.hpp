#pragma once
#include "cbl.hpp"
#include "utils.hpp"



/**
 * @brief A class representing a De Bruijn graph for k-mers.
 * 
 * This class provides methods to insert sequences, check for k-mer existence,
 * retrieve next k-mers, and align sequences against the graph.
 * It uses an internal CBL (Conway-Bromage-Lyndon) for efficient storage and retrieval of k-mers.
 * 
 * @param error_correction boolean to determine wether or not to perform error correction (default: true)
 * @param max_run_length the largest homopolymer size. longer ones will be trimmed. set to 0 to turn off trimming (default: 5)
 * @param prefix_length length of the prefix that a sequence is evaluated on (default: 800)
 * @param upper_threshold sequences whose prefix have a score over upper_threshold will be discarded (default: 0.5)
 * @param lower_threshold sequences whose prefix have a score beneath lower_threshold will be inserted (default: 0.45)
 */
class DeBruijnGraph {
public:
    DeBruijnGraph(bool error_correction = true, size_t max_run_length = 5, size_t prefix_length = 800, double upper_threshold = 0.5, double lower_threshold = 0.45);
    ~DeBruijnGraph();


    size_t k() const{
        return K_;
    }

    bool isEmpty() {
        return kmerCount() == 0;
    }

    bool is_canonical() const {
        return cbl_ -> isCanonical();
    }

    bool error_correction() const {
        return error_correction_;
    }

    size_t max_run_length() const {
        return max_run_length_;
    }
    
    size_t prefix_length() const{
        return prefix_length_;
    }

    double upper_threshold() const{
        return upper_threshold_;
    }

    double lower_threshold() const{
        return lower_threshold_;
    }

    size_t kmerCount() const {
    return cbl_->kmerCount();
    }

    /**
         * @brief Saves the graph to a file.
         * 
         * @param pathToFile The path to the file where the graph instance will be saved.
         */
        void saveToFile(const std::string& pathToFile) const;

        /**
         * @brief replaces the current CBL with a saved CBL.
         * 
         * @param pathToFile The path to the file from which the CBL instance will be loaded.
         */
        void loadFromFile(const std::string& pathToFile);

    /**
     * @brief Inserts a sequence into the De Bruijn graph.
     * 
     * @param sequence The sequence string to be inserted.
     */
    void insert(std::string& sequence);
    
    /**
     * @brief Removes a sequence from the De Bruijn graph
     * 
     * @param sequence The sequence string to be removed.
     */
    void remove(const std::string& sequence);

    /**
     * @brief Checks if a given k-mer is in the graph.
     * 
     * @param kmer The k-mer string to check.
     * @return true if the k-mer is contained in the graph, false otherwise.
     */
    bool containsKmer(const std::string& kmer) const;
    
    /**
     * @brief Checks if a given sequence is fully contained in the graph.
     * 
     * @param sequence The sequence string to check.
     * @return true if the sequence is fully contained, false otherwise.
     */
    bool containsSequence(std::string& sequence) const;

    /**
     * @brief Checks if a sequence is partially contained in the graph.
     * 
     * @param sequence The sequence string to check.
     * @return A vector of booleans indicating which k-mers in the sequence are contained in the graph.
     */
    std::vector<bool> containedKmerVector(std::string& sequence) const;

    /**
     * @brief Checks if a k-mer has any direct successors in the graph.
     * 
     * @param kmer The root k-mer string to check.
     * @return true if there are direct successors, false otherwise.
     */
    bool hasNext(const std::string& kmer) const;

    /**
     * @brief Checks if a k-mer has any direct predecessors in the graph.
     * 
     * @param kmer The root k-mer string to check.
     * @return true if there are direct predecessors, false otherwise.
     */
    bool hasPrev(const std::string& kmer) const;

    /**
     * @brief Retrieves all direct successors of a given k-mer in the graph.
     * 
     * @param kmer The root k-mer string to find direct successors for.
     * @return A vector of strings containing the direct successors.
     */
    std::vector<std::string> next(const std::string& kmer) const;

    /**
     * @brief Retrieves all direct predecessors of a given k-mer in the graph.
     * 
     * @param kmer The root k-mer string to find direct predecessors for.
     * @return A vector of strings containing the direct predecessors.
     */
    std::vector<std::string> prev(const std::string& kmer) const;

    /**
     * @brief Checks for a given sequence what fraction its k-mers are in the graph.
     * 
     * @param sequence The sequence string to check.
     * @return returns the fraction of k-mers in the sequence that are contained in the graph.
     * The value is between 0.0 and 1.0, where 1.0 means all k-mers are present.
     * If the sequence is shorter than K_, it returns 0.0.
     */
    double sequenceScore(const std::string& sequence) const;


    /**
     * @brief shortens all homopolymers longer than @ref max_run_length_
     * 
     * @param sequence The sequence to be pruned
     */
    void pruneHomopolymers(std::string& sequence) const;

    /**
     * @brief Checks if there is a possible error between k-mer start and k-mer end by seeing if the incorrect base can be bridged by a different k-mer in the graph.
     * 
     * @param start Starting k-mer string.
     * @param end Ending k-mer string.
     * @return true if the gap can be bridged, false otherwise.
     */
    bool compatibleViaNextOrPrev(const std::string& start, const std::string& end) const;

    /**
     * @brief Merges a list of de Bruijn Graphs into a new de Bruijn Graph
     * 
     * @param graphs A vector of pointers to the de Bruijn Graphs to be merged.
     * @return A new de Bruijn Graph that is the merger of the others.
     */
    static DeBruijnGraph merge(const std::vector<DeBruijnGraph*>& graphs);

    /**
     * @brief Intersects a list of de Bruijn Graphs into a new de Bruijn Graph
     * 
     * @param graphs A vector of pointers to the de Bruijn Graphs to be intersected.
     * @return A new de Bruijn Graph that is the intersection of the others.
     */
    static DeBruijnGraph intersect(const std::vector<DeBruijnGraph*>& graphs);

    

private:
    /// Pointer to the internal CBL instance used for k-mer storage.
    CBL* cbl_;
    
    /// The length of k-mers used in the graph.
    static const size_t K_ = K;

    /// If errors should be accounted for prefix scoring (default: true)
    const bool error_correction_;

    /// The maximum length of homopolymers (default: 5)
    const size_t max_run_length_;

    /// The length of the prefix used for sequence scoring.
    const size_t prefix_length_;

    /**
     * @brief The upper threshold for sequence scoring.
     * 
     * When the score of the prefix of a sequence is above this threshold, the sequence will
     * not be inserted into the graph.
     */
    const double upper_threshold_;

    /**
     * @brief The lower threshold for sequence scoring.
     * 
     * When the score of the prefix of a sequence is below this threshold, the sequence will
     * be inserted into the graph.
     */
    const double lower_threshold_;

};
