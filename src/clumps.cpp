#include <iostream>
#include <fstream>
#include <string>
#include <set>
#include "utils.h"

std::string loadFile(const std::string& filePath) {
    std::ifstream file(filePath);
    if (!file.is_open()) {
        throw std::runtime_error("Could not open file: " + filePath);
    }

    std::string content((std::istreambuf_iterator<char>(file)),
                        (std::istreambuf_iterator<char>()));
    return content;
}

int main(int argc, char* argv[]) {
    if (argc != 2) {
        std::cerr << "Usage: " << argv[0] << " <path_to_fasta_file>" << std::endl;
        return 1;
    }

    std::string filePath = argv[1];
    try {
        std::string fastaContent = loadFile(filePath);
        std::cout << "File content loaded successfully!" << std::endl;
        std::vector<std::string> clumps = FindClumps(fastaContent, 9, 500, 3);

        std::cout << "Clumps found:" << std::endl;
        for (const auto& clump : clumps) {
            std::cout << clump << std::endl;
        }
        std::set<std::string> uniqueSet(clumps.begin(), clumps.end());
        std::cout << uniqueSet.size();
    }
 catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << std::endl;
        return 1;
    }

    return 0;
}
