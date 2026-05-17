#include <iostream>
#include <string>
#include <vector>
#include <chrono>
#include <stdexcept>
#include <iomanip>
#include <map>
#include <algorithm>
#include <sstream>
#include <fstream>
#include <filesystem>

#include "utils.hpp"
#include "deBruijnGraph.hpp"

using Interval = std::pair<size_t, size_t>;
using IntervalVector = std::vector<Interval>;
using CoverageTracker = std::map<std::string, IntervalVector>;

struct ReadMetadata {
    std::string original_header;
    std::string read_id_part;
    std::string reference_name;
    size_t start_pos_0based;
    size_t end_pos_0based_exclusive;
    bool parse_success = false;

    size_t length() const {
        return parse_success && end_pos_0based_exclusive > start_pos_0based ? end_pos_0based_exclusive - start_pos_0based : 0;
    }
};

ReadMetadata parseCustomHeader(const std::string& header_line_without_gt) {
    ReadMetadata meta;
    meta.original_header = header_line_without_gt;
    std::stringstream ss(header_line_without_gt);
    std::string segment;
    std::vector<std::string> segments;
    while (std::getline(ss, segment, '!')) segments.push_back(segment);
    if (segments.size() >= 4) {
        meta.read_id_part = segments[0];
        meta.reference_name = segments[1];
        try {
            size_t start_1based = std::stoul(segments[2]);
            size_t end_1based_inclusive = std::stoul(segments[3]);
            if (start_1based > 0 && end_1based_inclusive >= start_1based) {
                meta.start_pos_0based = start_1based - 1;
                meta.end_pos_0based_exclusive = end_1based_inclusive;
                meta.parse_success = true;
            }
        } catch (...) {}
    }
    return meta;
}

void mergeIntervals(IntervalVector& intervals) {
    if (intervals.empty()) return;
    std::sort(intervals.begin(), intervals.end());
    IntervalVector merged{intervals[0]};
    for (size_t i = 1; i < intervals.size(); ++i) {
        if (intervals[i].first <= merged.back().second)
            merged.back().second = std::max(merged.back().second, intervals[i].second);
        else
            merged.push_back(intervals[i]);
    }
    intervals = std::move(merged);
}

void addIntervalToTracker(CoverageTracker& tracker, const std::string& ref_name, size_t start, size_t end) {
    if (start >= end) return;
    tracker[ref_name].emplace_back(start, end);
    mergeIntervals(tracker[ref_name]);
}

size_t getTotalCoveredLength(const IntervalVector& intervals) {
    size_t total = 0;
    for (const auto& i : intervals) total += (i.second - i.first);
    return total;
}

size_t calculateUncoveredBasesInQuerySpan(const IntervalVector& coverage, size_t start, size_t end) {
    size_t covered = 0;
    for (const auto& i : coverage) {
        if (i.second <= start) continue;
        if (i.first >= end) break;
        size_t overlap_start = std::max(start, i.first);
        size_t overlap_end = std::min(end, i.second);
        if (overlap_start < overlap_end)
            covered += (overlap_end - overlap_start);
    }
    return end - start - covered;
}

const std::vector<std::string> fasta_files = {
    "data/ZymoData/c5/Reads.fasta", "data/ZymoData/c10/Reads.fasta", "data/ZymoData/c20/Reads.fasta", "data/ZymoData/c50/Reads.fasta", "data/ZymoData/c100/ideal.fasta"
};

const std::vector<double> upper_thresholds = {1.0, 0.9, 0.8, 0.7, 0.6, 0.5, 0.45, 0.4, 0.35, 0.3, 0.25, 0.2};
const std::vector<double> lower_thresholds = {0.0, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45};
const double FALSE_DISCARD_NEW_INFO_THRESHOLD = 0.50;

int main() {
    std::filesystem::create_directory("results/scoreThreshold/outputs");
    std::ofstream summary("results/scoreThreshold/outputs/scoreThreshold.csv");
    summary << "File,UpperThreshold,LowerThreshold,InsertedBases,DiscardedBases,FalselyDiscardedReads,AvgCoverage,MinCoverage\n";
    std::cout << "scoreThreshold benchmark started...\n";

    for (const auto& fasta_path : fasta_files) {
        for (double upper : upper_thresholds) {
            for (double lower : lower_thresholds) {
                if (lower >= upper) continue;
                std::cout << "Processing " << fasta_path << " with upper threshold " << upper << " and lower threshold " << lower << "\n";

                
                std::string line;
                std::string sequence;
                std::ifstream infile(fasta_path);


                DeBruijnGraph graph(true, 5, 750, upper, lower);
                CoverageTracker inserted_coverage, total_coverage;
                size_t prefix_length = graph.prefix_length(), k = graph.k();
                size_t inserted_bases = 0, discarded_bases = 0, false_discards = 0, reads_parsed = 0;
                ReadMetadata meta;
                while (std::getline(infile, line)) {
                    if (!line.empty() && line[0] == '>') {
                        if (!sequence.empty()) {

                            bool decision_made = false, insert_read = false;
                            size_t prefix_end = prefix_length;

                            while (!decision_made && prefix_end <= sequence.size()) {
                                std::string prefix = sequence.substr(0, prefix_end);
                                if (prefix.size() < k) break;
                                double score = graph.sequenceScore(prefix);
                                if (score <= lower) { insert_read = true; decision_made = true; }
                                else if (score >= upper) { insert_read = false; decision_made = true; }
                                else prefix_end += prefix_length;
                            }
                            if (!decision_made) insert_read = true;

                            size_t len = meta.length();
                            if (insert_read) {
                                graph.insert(sequence);
                                addIntervalToTracker(inserted_coverage, meta.reference_name, meta.start_pos_0based, meta.end_pos_0based_exclusive);
                                inserted_bases += len;
                            } else {
                                discarded_bases += len;
                                const auto& cov = inserted_coverage[meta.reference_name];
                                size_t uncovered = calculateUncoveredBasesInQuerySpan(cov, meta.start_pos_0based, meta.end_pos_0based_exclusive);
                                if (double(uncovered) / len > FALSE_DISCARD_NEW_INFO_THRESHOLD) false_discards++;
                            }
                            sequence.clear();
                        }
                        meta = parseCustomHeader(line);
                        if (!meta.parse_success) continue;
                        reads_parsed++;
                        addIntervalToTracker(total_coverage, meta.reference_name, meta.start_pos_0based, meta.end_pos_0based_exclusive);
                        
                    }

                    if (!line.empty() && line.back() == '\r') {
                        line.pop_back();
                    }
                    sequence += line;
                }

                double total_pct = 0.0, min_cov = 100.0;
                size_t ref_with_span = 0;
                for (const auto& pair : total_coverage) {
                    const std::string& ref = pair.first;
                    size_t observed = getTotalCoveredLength(pair.second);
                    size_t inserted = getTotalCoveredLength(inserted_coverage[ref]);
                    double cov = observed ? (100.0 * inserted / observed) : 0.0;
                    if (observed) {
                        total_pct += cov;
                        min_cov = std::min(min_cov, cov);
                        ref_with_span++;
                    }
                }

                double avg_cov = ref_with_span ? total_pct / ref_with_span : 0.0;
                summary << fasta_path << "," << upper << "," << lower << "," << inserted_bases << "," << discarded_bases << "," << false_discards << "," << avg_cov << "," << min_cov << "\n";
            }
        }
    }
    summary.close();
    std::cout << "\n All experiments complete. CSV results written to results/scoreThreshold/output\n";
    return 0;
}

