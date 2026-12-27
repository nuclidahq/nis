#ifndef TESTS_TEMP_PATH_HPP
#define TESTS_TEMP_PATH_HPP

#include <filesystem>
#include <random>
#include <string>

// A path in the temporary folder that no other test run uses, so more than one run at the same time is possible.
// The end of the name (e.g. .json) stays.
inline std::filesystem::path unique_temp_path(const std::string& name){
    std::random_device rd;
    return std::filesystem::temp_directory_path() / (std::to_string(rd()) + std::to_string(rd()) + "_" + name);
}

#endif
