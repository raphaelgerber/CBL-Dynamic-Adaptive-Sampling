#include <chrono>
#include <thread>
#include <gtest/gtest.h>
#include <fstream>
#include <chrono>
#include <random>
#include "deBruijnGraph.hpp"
#include "utils.hpp" // for randomDNA, introduceErrors
#include <malloc.h>





int main(int argc, char* argvP[]) {

    if (argc <  4) {
        std::cerr << "Usage: " << argvP[0] << " <prefix_length> <prune> <data_file>" << std::endl;
        return 1;
    }  

    std::cout << "errorCorrectionMemory benchmark started...\n";
    
    size_t prefix_length = std::stoul(argvP[1]);
    bool prune = std::stoi(argvP[2]) != 0;
    std::string data_file = argvP[3];

    DeBruijnGraph dbg(true, prune ? 5 : 0, prefix_length);
    parseAndInsertFasta(data_file, dbg, false);
    std::cout << "kmers inserted: " << dbg.kmerCount() << std::endl;
    return 0;
}


