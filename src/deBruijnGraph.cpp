#include "deBruijnGraph.hpp"



DeBruijnGraph::DeBruijnGraph(bool error_correction, size_t max_run_length, size_t prefix_length, double upper_threshold, double lower_threshold)
: cbl_(new CBL()),
      error_correction_(error_correction),
      max_run_length_(max_run_length),
      prefix_length_(prefix_length),
      upper_threshold_(upper_threshold),
      lower_threshold_(lower_threshold)
{}

DeBruijnGraph::~DeBruijnGraph() {
    delete cbl_;
}


void DeBruijnGraph::saveToFile(const std::string& pathToFile) const {
    cbl_ -> saveToFile(pathToFile.c_str());
}

void DeBruijnGraph::loadFromFile(const std::string& pathToFile) {
    delete cbl_;
    cbl_ = CBL::loadFromFile(pathToFile.c_str());
}

void DeBruijnGraph::insert(std::string& sequence) {
    pruneHomopolymers(sequence);
    if (sequence.size() < K_) return;
    cbl_->insertSeq(sequence);

}

void DeBruijnGraph::remove(const std::string& sequence) {
    if (sequence.size() < K_) return;
    std::string s = sequence;
    pruneHomopolymers(s);
    cbl_->removeSeq(s);
}

bool DeBruijnGraph::containsKmer(const std::string& kmer) const {
    if (kmer.size() != K_) return false;
    return cbl_->containsKmer(kmer);
}

bool DeBruijnGraph::containsSequence(std::string& sequence) const {
    pruneHomopolymers(sequence);
    if(sequence.size() < K_) return false;
    return cbl_->containsAll(sequence);
}

std::vector<bool> DeBruijnGraph::containedKmerVector(std::string& sequence) const {
    if (sequence.size() < K_) return {};
    return cbl_->containsSeq(sequence);
}

bool DeBruijnGraph::hasNext(const std::string& kmer) const {
    if (kmer.size() != K_) return false;
    std::string suffix = kmer.substr(1);
    for (char base : {'A', 'C', 'G', 'T'}) {
        std::string neighbor = suffix + base;
        if (cbl_->containsKmer(neighbor)) return true;
    }
    return false;
}

bool DeBruijnGraph::hasPrev(const std::string& kmer) const {
    if (kmer.size() != K_) return false;
    std::string prefix = kmer.substr(0, K_ - 1);
    for (char base : {'A', 'C', 'G', 'T'}) {
        std::string neighbor = base + prefix;
        if (cbl_->containsKmer(neighbor)) return true;
    }
    return false;
}

std::vector<std::string> DeBruijnGraph::next(const std::string& kmer) const {
    std::vector<std::string> neighbors;
    if (kmer.size() != K_) return neighbors;
    std::string suffix = kmer.substr(1);
    for (char base : {'A', 'C', 'G', 'T'}) {
        std::string neighbor = suffix + base;
        if (cbl_->containsKmer(neighbor)) {
            neighbors.push_back(neighbor);
        }
    }
    return neighbors;
}

std::vector<std::string> DeBruijnGraph::prev(const std::string& kmer) const {
    std::vector<std::string> neighbors;
    if (kmer.size() != K_) return neighbors;
    std::string prefix = kmer.substr(0, K_ - 1);
    for (char base : {'A', 'C', 'G', 'T'}) {
        std::string neighbor = base + prefix;
        if (cbl_->containsKmer(neighbor)) {
            neighbors.push_back(neighbor);
        }
    }
    return neighbors;
}

double DeBruijnGraph::sequenceScore(const std::string& sequence) const {
    std::string pruned = sequence;
    pruneHomopolymers(pruned);
    if (pruned.size() < K_) return 0.0;
    
    std::vector<bool> kmerInSequenceVector = cbl_->containsSeq(pruned);
    size_t containedKmers = 0;
    if (error_correction_) {
        std::vector<std::pair<size_t, size_t>> to_correct;
        for (const auto& [gap_start, gap_end] : findGaps(kmerInSequenceVector)) {
            std::string kmer_start = sequence.substr(gap_start, K_);
            std::string kmer_end = sequence.substr(gap_end, K_);
            if (compatibleViaNextOrPrev(kmer_start, kmer_end)) {
                to_correct.emplace_back(gap_start + 1, gap_end);
            }
        }
        for (const auto& [start, end] : to_correct) {
            for (size_t i = start; i < end; ++i) {
                kmerInSequenceVector[i] = true;
            }
        }
    }
    for (bool kmerInSequence : kmerInSequenceVector) {
        containedKmers += kmerInSequence ? 1 : 0;

    }
    

    return static_cast<double>(containedKmers) / kmerInSequenceVector.size();
}

void DeBruijnGraph::pruneHomopolymers(std::string& sequence) const {
    if (max_run_length_ == 0 || sequence.empty()) return;

    size_t write_idx = 1;
    char current = sequence[0];
    size_t count = 1;

    for (size_t read_idx = 1; read_idx < sequence.size(); ++read_idx) {
        char c = sequence[read_idx];
        if (c == current) {
            if (++count <= max_run_length_) sequence[write_idx++] = c;
        } else {
            current = c;
            count = 1;
            sequence[write_idx++] = c;
        }
    }
    sequence.resize(write_idx);
}

bool DeBruijnGraph::compatibleViaNextOrPrev(const std::string& start, const std::string& end) const{
    if (start.size() != K_ || end.size() != K_) return false;
    char end_first = end.front();
    char start_last = start.back();

    for (const std::string& neighbor : next(start)) {
        
        if (!neighbor.empty() && neighbor.back() == end_first) {
            return true;
        }
        for (const std::string& prev_neighbor : prev(end)) {
            if (!prev_neighbor.empty() && neighbor.back() == prev_neighbor.front()) {
                return true;
            }
        }
    }

    for (const std::string& neighbor : prev(end)) {
        if (!neighbor.empty() && neighbor.front() == start_last) {
            return true;
        }
    }
    return false;
}

DeBruijnGraph DeBruijnGraph::merge(const std::vector<DeBruijnGraph*>& graphs) {
    if (graphs.empty()) throw std::invalid_argument("No graphs provided for merging.");

    std::vector<CBL*> cbls;
    for (DeBruijnGraph* g : graphs) {
        if (!g || !g->cbl_) throw std::runtime_error("Null graph or uninitialized CBL in merge.");
        cbls.push_back(g->cbl_);
    }

    CBL* merged = CBL::merge(cbls);
    DeBruijnGraph result(graphs[0] -> error_correction(), graphs[0] -> max_run_length(), graphs[0] -> prefix_length(), graphs[0] -> upper_threshold(), graphs[0] -> lower_threshold());
    result.cbl_ = merged;
    return result; 
}

DeBruijnGraph DeBruijnGraph::intersect(const std::vector<DeBruijnGraph*>& graphs) {
    if (graphs.empty()) throw std::invalid_argument("No graphs provided for intersection.");

    std::vector<CBL*> cbls;
    for (DeBruijnGraph* g : graphs) {
        if (!g || !g->cbl_) throw std::runtime_error("Null graph or uninitialized CBL in intersect.");
        cbls.push_back(g->cbl_);
    }

    CBL* isect = CBL::intersect(cbls);
    DeBruijnGraph result(graphs[0] -> error_correction(), graphs[0] -> max_run_length(), graphs[0] -> prefix_length(), graphs[0] -> upper_threshold(), graphs[0] -> lower_threshold());
    result.cbl_ = isect;
    return result;
}