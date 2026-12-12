#pragma once

#include <string>
#include <fstream>
#include <iostream>
#include <filesystem>

namespace collatz {
namespace research {

class DataExporter {
public:
    static void init_directories() {
        std::filesystem::create_directories("data");
        std::filesystem::create_directories("data/csv");
        std::filesystem::create_directories("data/json");
        std::filesystem::create_directories("data/predictions");
    }

    static void export_csv(const std::string& filename, const std::string& content) {
        init_directories();
        std::string path = "data/csv/" + filename;
        std::ofstream file(path);
        if (file.is_open()) {
            file << content;
            file.close();
            std::cout << "Data successfully exported to: " << path << "\n";
        } else {
            std::cerr << "Failed to open " << path << " for writing.\n";
        }
    }

    static void export_json(const std::string& filename, const std::string& content) {
        init_directories();
        std::string path = "data/json/" + filename;
        std::ofstream file(path);
        if (file.is_open()) {
            file << content;
            file.close();
            std::cout << "Metadata successfully exported to: " << path << "\n";
        } else {
            std::cerr << "Failed to open " << path << " for writing.\n";
        }
    }
};

} // namespace research
} // namespace collatz
