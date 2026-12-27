#ifndef IO_INPUT_HPP
#define IO_INPUT_HPP

#include <iostream>
#include <fstream>
#include <sstream>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include "nis/spectrum.hpp"
#include "nis/model.hpp"
#include "nis/util.hpp"

namespace nis{
    namespace io {
        namespace input {

            template<typename T=double>
            static void Serialize(std::ostream& os, const core::BasicModel<T>& data) {
                if(data.steps.empty()){
                    os << "dt " << data.dt << "\n";
                }
                for(const auto& step: data.steps){
                    os << "dt " << step.dt;
                    if(step.flux.has_value()){
                        os << " " << step.flux.value();
                    }
                    os << "\n";
                }
                os << "\nnuclides\n";
                for (const auto& nuclide : data.nuclides) {
                    os << "    " << nuclide.first << " " << nuclide.second << "\n";
                }
                if(data.spectrum != nullptr){
                    os << "\nspectrum\n";
                    os << "    ";
                    for(auto v: data.spectrum->x()){
                        os << v << " ";
                    }
                    os << "\n" << "    ";
                    for(auto v: data.spectrum->y()){
                        os << v << " ";
                    }
                    os << "\n";
                }
            }

            // the line without its comment (#), the spaces around it and the end of a Windows line (\r)
            inline std::string clean_line(const std::string& line) {
                const std::string text = util::string_rtrim(line.substr(0, line.find('#')));
                const std::size_t first = text.find_first_not_of(" \t\r\n");
                return (first == std::string::npos) ? "" : text.substr(first);
            }

            // Reads the next line without its comment and spaces, false at the end of a block:
            // an empty line, a line with only spaces or a comment, or the end of the input
            inline bool next_block_line(std::istream& is, std::string& line) {
                if (!std::getline(is, line)) {
                    return false;
                }
                line = clean_line(line);
                return !line.empty();
            }

            // A line that is not valid is an error: a line that is left out gives a wrong result with no message.
            [[noreturn]] inline void invalid_line(const std::string& line, const std::string& expected) {
                // a spectrum line can have more than 1000 numbers
                const std::string start = (line.size() > 80) ? line.substr(0, 80) + "..." : line;
                throw std::invalid_argument("The input line \"" + start + "\" is not valid, " + expected + ".\n");
            }

            inline std::vector<std::string> split_words(const std::string& line) {
                std::istringstream iss(line);
                std::vector<std::string> words;
                std::string word;
                while (iss >> word) {
                    words.push_back(word);
                }
                return words;
            }

            // the whole word must be a number, so "1D20" is not 1
            inline double parse_number(const std::string& word, const std::string& line) {
                std::size_t used = 0;
                double value = 0.0;
                try {
                    value = std::stod(word, &used);
                }
                catch (const std::logic_error&) {
                    // not a number, or a number that does not fit in a double
                    used = 0;
                }
                if (used != word.size()) {
                    invalid_line(line, "\"" + word + "\" is not a number that NIS can use");
                }
                return value;
            }

            // adds the nuclide of a "<nuclide> <atoms>" line, of an input or of a result
            template<typename T=double>
            inline void add_nuclide(const std::string& line, std::map<std::string, T>& nuclides) {
                const auto words = split_words(line);
                // a dt line here is a step after a block with no empty line at its end
                if (words.size() != 2 || words[0] == "dt") {
                    invalid_line(line, "a line of the nuclides must be \"<nuclide> <atoms>\", and an empty line ends the block");
                }
                if (!nuclides.emplace(words[0], static_cast<T>(parse_number(words[1], line))).second) {
                    invalid_line(line, "\"" + words[0] + "\" is given two times");
                }
            }

            // the step of a "dt <seconds> [flux]" line
            template<typename T=double>
            inline core::TimeStep<T> parse_step(const std::string& line) {
                const std::string expected = "it must be \"dt <seconds> [flux]\"";
                std::istringstream iss(line);
                std::string key;
                core::TimeStep<T> step{};
                if (!(iss >> key >> step.dt) || key != "dt") {
                    invalid_line(line, expected);
                }
                if (!(iss >> std::ws).eof()) {
                    T flux{};
                    if (!(iss >> flux) || !(iss >> std::ws).eof()) {
                        invalid_line(line, expected);
                    }
                    step.flux = flux;
                }
                return step;
            }

            template<typename T=double>
            static core::BasicModel<T> Deserialize(std::istream& is) {
                core::BasicModel<T> data;

                std::string line;
                while (std::getline(is, line)) {
                    line = clean_line(line);
                    if (line.empty()) {
                        continue;
                    }
                    if (line.compare(0, 2, "dt") == 0) {
                        // one line for each step
                        const core::TimeStep<T> step = parse_step<T>(line);
                        if(data.steps.empty()){
                            data.dt = step.dt;
                        }
                        data.steps.push_back(step);
                    } else if (line == "nuclides") {
                        while (next_block_line(is, line)) {
                            add_nuclide<T>(line, data.nuclides);
                        }
                    } else if (line == "spectrum") {
                        if (data.spectrum != nullptr) {
                            invalid_line(line, "the spectrum is given two times");
                        }
                        // the group bounds, then the values
                        std::vector<double> energies;
                        std::vector<double> values;
                        for (auto* numbers: {&energies, &values}) {
                            if (!next_block_line(is, line)) {
                                break;
                            }
                            for (const auto& word: split_words(line)) {
                                numbers->push_back(parse_number(word, line));
                            }
                        }
                        data.spectrum = std::make_shared<core::Spectrum<double>>(energies, values);
                    } else {
                        invalid_line(line, "it must be a \"dt\" line, \"nuclides\" or \"spectrum\" (an empty line or a comment ends a block)");
                    }
                }

                return data;
            }

            template<typename T=double>
            inline std::ostream& operator<<(std::ostream& os, const core::BasicModel<T>& data) {
                Serialize<T>(os, data);
                return os;
            }

            template<typename T=double>
            inline std::istream& operator>>(std::istream& is, core::BasicModel<T>& data) {
                data = Deserialize<T>(is);
                return is;
            }
        }
    }
}

#endif