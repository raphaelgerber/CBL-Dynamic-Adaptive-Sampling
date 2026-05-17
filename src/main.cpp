
#include "deBruijnGraph.hpp"
#include "utils.hpp"
#include "aligner.hpp"

void printHelp() {
    std::cout << "Usage: ./cbl_dbg <command> [arguments]\n\n";
    std::cout << "Commands:\n";
    std::cout << "  help                           Show this help message\n";
    std::cout << "  count <graphname>              Show the number of k-mers in a graph\n";
    std::cout << "  create <fasta> <graph> [-v]    Create a graph from FASTA file\n";
    std::cout << "  insert <fasta> <graph> [-v]    Insert reads from FASTA into an existing graph\n";
    std::cout << "  remove <fasta> <graph> [-v]    Remove reads in FASTA from an existing graph\n";
    std::cout << "  merge <graph1>... <out>        Merge graphs into a new graph\n";
    std::cout << "  intersect <graph1>... <out>    Intersect graphs into a new graph\n";
    std::cout << "  align <fasta> <graph>          Aligns the reads from FASTA to a graph\n";
}

void create(const std::string fasta_file, const std::string graphname, const bool verbose) {
    // Print header
    std::string header = "Creating new de Bruijn Graph '" + graphname + "' and inserting the reads from '" + fasta_file + "'";
    std::string top = std::string(header.length() + 4, '=');
    std::string mid = std::string(header.length() + 4, '-');
    std::cout << top << std::endl;
    std::cout << "| " << std::left << std::setw(header.length()) << header << " |" << std::endl;
    std::cout << mid << std::endl;

    // Create graph and insert reads
    DeBruijnGraph dbg;
    size_t sequences_added = 0;
    size_t sequences_discarded = 0;
    parseAndInsertFastaTracked(fasta_file, dbg, sequences_added, sequences_discarded, verbose);
    dbg.saveToFile(graphname);

    // Print summary
    std::string success = "Successfully created '" + graphname + "'";
    std::cout << "| " << std::left << std::setw(header.length()) << success << " |" << std::endl;
    std::cout << mid << std::endl;

    std::cout << "| " << std::left <<std::setw(header.length() - std::to_string(dbg.kmerCount()).length()) << "K-mers in graph: " << std::right << dbg.kmerCount() << " |" << std::endl;
    std::cout << "| " << std::left <<std::setw(header.length() - std::to_string(sequences_added).length()) << "Sequences added: " << std::right << sequences_added << " |" << std::endl;
    std::cout << "| " << std::left <<std::setw(header.length() - std::to_string(sequences_discarded).length()) << "Sequences discarded: " << std::right << sequences_discarded << " |" << std::endl;
    std::cout << top << std::endl;
}

void insert(const std::string fasta_file, const std::string graphname, const bool verbose) {
    // Print header
    std::string header = "Inserting reads from '" + fasta_file + "' into the de Bruijn Graph '" + graphname + "'";
    std::string top = std::string(header.length() + 4, '=');
    std::string mid = std::string(header.length() + 4, '-');
    std::cout << top << std::endl;
    std::cout << "| " << std::left << std::setw(header.length()) << header << " |" << std::endl;
    std::cout << mid << std::endl;

    // Load graph and insert reads
    DeBruijnGraph dbg;
    dbg.loadFromFile(graphname);
    size_t initial_kmers = dbg.kmerCount();
    size_t sequences_added = 0;
    size_t sequences_discarded = 0;
    parseAndInsertFastaTracked(fasta_file, dbg, sequences_added, sequences_discarded, verbose);
    dbg.saveToFile(graphname);
    size_t final_kmers = dbg.kmerCount();

    // Print summary
    std::string success = "Successfully added '" + fasta_file + "' to '" + graphname + "'";
    std::cout << "| " << std::left << std::setw(header.length()) << success << " |" << std::endl;
    std::cout << mid << std::endl;

    std::cout << "| " << std::left <<std::setw(header.length() - std::to_string(initial_kmers).length()) << "Initial k-mers in graph: " << std::right << initial_kmers << " |" << std::endl;
    std::cout << "| " << std::left <<std::setw(header.length() - std::to_string(final_kmers).length()) << "K-mers in graph after insertion: " << std::right << final_kmers << " |" << std::endl;
    std::cout << "| " << std::left <<std::setw(header.length() - std::to_string(sequences_added).length()) << "Sequences added: " << std::right << sequences_added << " |" << std::endl;
    std::cout << "| " << std::left <<std::setw(header.length() - std::to_string(sequences_discarded).length()) << "Sequences discarded: " << std::right << sequences_discarded << " |" << std::endl;
    std::cout << top << std::endl;

}

void align(const std::string fasta_file, const std::string graphname) {
    std::string header = "Aligning reads from '" + fasta_file + "' to the de Bruijn Graph '" + graphname + "'";
    std::string top = std::string(header.length() + 4, '=');
    std::string mid = std::string(header.length() + 4, '-');
    std::cout << top << std::endl;
    std::cout << "| " << std::left << std::setw(header.length()) << header << " |" << std::endl;
    std::cout << mid << std::endl;

    // Load graph
    DeBruijnGraph dbg;
    dbg.loadFromFile(graphname);
    std::ifstream infile(fasta_file);
    if (!infile) {
        throw std::runtime_error("Could not open FASTA file.");
    }

    // Helper lambda to process a single sequence and avoid code duplication
    auto process_sequence = [&](std::string& seq, const std::string& name) {
        if (seq.empty()) return;

        // Print the name of the sequence being aligned
        std::string seq_header = "Aligning sequence: " + name + "...";
        std::cout << "| " << std::left << std::setw(header.length()) << seq_header << " |" << std::endl;

        AlignmentInfo alignment = alignReadWithGraph(seq, dbg, 100);
        if (!alignment.success) {
            std::string failure = "Alignment failed for this sequence.";
            std::cout << "| " << std::left << std::setw(header.length()) << failure << " |" << std::endl;
        } else {
            std::cout << "| " << std::left << std::setw(header.length() - std::to_string(alignment.match_score).length()) << "Alignment score: " << std::right << alignment.match_score << " |" << std::endl;
            std::cout << "| " << std::left << std::setw(header.length() - decodeUint64KmerToString(alignment.start_kmer).length()) << "First k-mer in the alignment path: " << std::right << decodeUint64KmerToString(alignment.start_kmer) << " |" << std::endl;
            std::cout << "| " << std::left << std::setw(header.length() - decodeUint64KmerToString(alignment.end_kmer).length()) << "Last k-mer in the alignment path: " << std::right << decodeUint64KmerToString(alignment.end_kmer) << " |" << std::endl;
            std::cout << "| " << std::left << std::setw(header.length() - std::to_string(alignment.query_start).length()) << "Start index of alignment on read: " << std::right << alignment.query_start << " |" << std::endl;
            std::cout << "| " << std::left << std::setw(header.length() - std::to_string(alignment.query_end).length()) << "End index of alignment on read: " << std::right << alignment.query_end << " |" << std::endl;
        }
        std::cout << mid << std::endl;
    };

    std::string line;
    std::string sequence;
    std::string sequence_name = "Unnamed sequence"; // Default name

    while (std::getline(infile, line)) {
        if (!line.empty() && line[0] == '>') {
            // Process the previously accumulated sequence
            process_sequence(sequence, sequence_name);
            sequence.clear();
            // Store the new sequence name (header), removing the leading '>'
            sequence_name = line.substr(1);
            continue;
        }

        if (!line.empty() && line.back() == '\r') {
            line.pop_back();
        }
        sequence += line;
    }

    // Process the last sequence in the file
    process_sequence(sequence, sequence_name);

    // Print summary
    std::cout << top << std::endl;
    std::string success = "Alignment completed.";
    std::cout << "| " << std::left << std::setw(header.length()) << success << " |" << std::endl;
    std::cout << top << std::endl;
}


void remove(const std::string fasta_file, const std::string graphname, const bool verbose) {
    // Print header
    std::string header = "Removing the reads in '" + fasta_file + "' from the de Bruijn Graph '" + graphname + "'";
    std::string top = std::string(header.length() + 4, '=');
    std::string mid = std::string(header.length() + 4, '-');
    std::cout << top << std::endl;
    std::cout << "| " << std::left << std::setw(header.length()) << header << " |" << std::endl;
    std::cout << mid << std::endl;

    // Load graph and remove reads
    DeBruijnGraph dbg;
    dbg.loadFromFile(graphname);
    size_t initial_kmers = dbg.kmerCount();

    std::ifstream infile(fasta_file);
    if (!infile) {
        throw std::runtime_error("Could not open FASTA file.");
    }
    std::string line;
    std::string sequence;
    size_t i = 0;
    while (std::getline(infile, line)) {
        if (!line.empty() && line[0] == '>') {
            if (!sequence.empty()) {
                dbg.remove(sequence);
                if (verbose && ++i % 1000 == 0) {
                    std::cout << "Processed " << i << "reads for removal. The graph currently contains " << dbg.kmerCount() << "k-mers." << std::endl;
                }
                sequence.clear();
            }
            continue;
        }

        if (!line.empty() && line.back() == '\r') {
            line.pop_back();
        }
        sequence += line;
    }

    if (!sequence.empty()) {
        dbg.remove(sequence);
    }

    dbg.saveToFile(graphname);
    size_t final_kmers = dbg.kmerCount();

    // Print summary
    std::string success = "Successfully removed '" + fasta_file + "' from '" + graphname + "'";
    std::cout << "| " << std::left << std::setw(header.length()) << success << " |" << std::endl;
    std::cout << mid << std::endl;

    std::cout << "| " << std::left <<std::setw(header.length() - std::to_string(initial_kmers).length()) << "Initial k-mers in graph: " << std::right << initial_kmers << " |" << std::endl;
    std::cout << "| " << std::left <<std::setw(header.length() - std::to_string(final_kmers).length()) << "K-mers in graph after removal: " << std::right << final_kmers << " |" << std::endl;
    std::cout << top << std::endl;

}

void merge(std::vector<std::string> graphnames, std::string newgraph) {
    // Print header
    std::string header = "Merging de Bruijn Graphs '";
    for (size_t i = 0; i < graphnames.size() - 1; ++i) {
        header = header + graphnames[i] + ", ";
    } 
    header = header + graphnames[graphnames.size() - 1] + "' into '" + newgraph + "'";
    std::string top = std::string(header.length() + 4, '=');
    std::string mid = std::string(header.length() + 4, '-');
    std::cout << top << std::endl;
    std::cout << "| " << std::left << std::setw(header.length()) << header << " |" << std::endl;
    std::cout << mid << std::endl;

    // Load Graphs and merge
    std::vector<DeBruijnGraph*> graphs;
    for (std::string graphname : graphnames) {
        DeBruijnGraph *dbg = new DeBruijnGraph();
        dbg ->loadFromFile(graphname);
        graphs.push_back(dbg);
    }
    DeBruijnGraph merged = DeBruijnGraph::merge(graphs);
    merged.saveToFile(newgraph);

    for (auto g : graphs) delete g;

    // Print summary
    std::string success = "Successfully merged graphs into '" + newgraph + "'";
    std::cout << "| " << std::left << std::setw(header.length()) << success << " |" << std::endl;
    std::cout << mid << std::endl;

    std::cout << "| " << std::left <<std::setw(header.length() - std::to_string(merged.kmerCount()).length()) << "K-mers in graph: " << std::right << merged.kmerCount() << " |" << std::endl;
    std::cout << top << std::endl;
}

void intersect(std::vector<std::string> graphnames, std::string newgraph) {
    // Print header
    std::string header = "Intersecting de Bruijn Graphs '";
    for (size_t i = 0; i < graphnames.size() - 1; ++i) {
        header = header + graphnames[i] + ", ";
    } 
    header = graphnames[graphnames.size() - 1] + "' into '" + newgraph + "'";
    std::string top = std::string(header.length() + 4, '=');
    std::string mid = std::string(header.length() + 4, '-');
    std::cout << top << std::endl;
    std::cout << "| " << std::left << std::setw(header.length()) << header << " |" << std::endl;
    std::cout << mid << std::endl;

    // Load Graphs and intesect
    std::vector<DeBruijnGraph*> graphs;
    for (std::string graphname : graphnames) {
        DeBruijnGraph *dbg = new DeBruijnGraph();
        dbg ->loadFromFile(graphname);
        graphs.push_back(dbg);
    }
    DeBruijnGraph isect = DeBruijnGraph::intersect(graphs);
    isect.saveToFile(newgraph);

    for (auto g : graphs) delete g;

    // Print summary
    std::string success = "Successfully intersected graphs into '" + newgraph + "'";
    std::cout << "| " << std::left << std::setw(header.length()) << success << " |" << std::endl;
    std::cout << mid << std::endl;

    std::cout << "| " << std::left <<std::setw(header.length() - std::to_string(isect.kmerCount()).length()) << "K-mers in graph: " << std::right << isect.kmerCount() << " |" << std::endl;
    std::cout << top << std::endl;

}

int main(int argc, char* argv[]) {
    if (argc < 2) {
        std::cerr << "No command provided. Use './cbl_dbg help' to see available commands.\n";
        return 1;
    }

    std::string mode = argv[1];

    if (mode == "help") {
        printHelp();
        return 0;
    }

    if (mode == "count") {
        if (argc != 3) {
            std::cerr << "Usage: ./cbl_dbg count <graphname>\n";
            return 1;
        }
        DeBruijnGraph dbg;
        dbg.loadFromFile(argv[2]);
        std::cout << "'" << argv[2] << "' contains " << dbg.kmerCount() << " k-mers." << std::endl;
        return 0;
    }

    if (mode == "create" || mode == "insert" || mode == "remove" || mode == "align") {
        if (argc != 4 && argc != 5) {
            std::cerr << "Usage: ./cbl_dbg " << mode << " <fasta_file> <graphname> [-v] \n";
            return 1;
        }
        std::string fasta_file = argv[2];
        std::string graphname = argv[3];
        bool verbose = (argc == 5 && std::string(argv[4]) == "-v");
        if (mode == "create") {
            create(fasta_file, graphname, verbose);
        } else if (mode == "insert") {
            insert(fasta_file, graphname, verbose);
        } else if (mode == "remove") {
            remove(fasta_file, graphname, verbose);
        } else if (mode == "align") {
            align(fasta_file, graphname);
        }
        return 0;
    }

    if (mode == "merge" || mode == "intersect") {
        if (argc < 4) {
            std::cerr << "Usage: ./cbl_dbg " << mode << " <graph1> <graph2> ... <out_graph>\n";
            return 1;
        }
        std::vector<std::string> inputs;
        for (int i = 2; i < argc - 1; ++i) {
            inputs.push_back(argv[i]);
        }
        std::string out_graph = argv[argc-1];
        if (mode == "merge") {
            merge(inputs, out_graph);
        } else {
            intersect(inputs, out_graph);
        }
        return 0;
    }

    std::cerr << "Unknown command '" << mode <<"'. Use './cbl_dbg help' to see available commands. \n";
    return 1;
}