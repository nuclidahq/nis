#ifndef IO_OUTPUT_HPP
#define IO_OUTPUT_HPP

#include <iostream>
#include <fstream>
#include <sstream>
#include <map>
#include <stdexcept>
#include <string>

#include "nis/model.hpp"
#include "nis/io/input.hpp"
#include "nis/util.hpp"

namespace nis{
    namespace io {
        namespace output {

            template<typename T=double>
            static void Serialize(std::ostream& os, const core::ModelResult<T>& data) {
                os << "\nnuclides\n";
                for (const auto& nuclide : data.nuclides) {
                    os << "    " << nuclide.first << " " << nuclide.second << "\n";
                }
            }

            // Reads the nuclides of one result. The other blocks (e.g. activity and decay_heat) are not read.
            template<typename T=double>
            static core::ModelResult<T> Deserialize(std::istream& is) {
                core::ModelResult<T> data;

                std::string line;
                bool found = false;
                while (std::getline(is, line)) {
                    if (input::clean_line(line) != "nuclides") {
                        continue;
                    }
                    if (found) {
                        // the nuclides of two steps must not be mixed
                        throw std::invalid_argument("The result has the nuclides of more than one step, give only one step.\n");
                    }
                    found = true;
                    // an empty line, or a line with only whitespace, ends the block
                    while (std::getline(is, line) && !util::string_rtrim(line).empty()) {
                        line = input::clean_line(line);
                        // a comment does not end it: the lines of the other blocks are not checked,
                        // so a nuclide after the comment would be left out with no message
                        if (!line.empty()) {
                            input::add_nuclide<T>(line, data.nuclides);
                        }
                    }
                }

                return data;
            }

            template<typename T=double>
            inline std::ostream& operator<<(std::ostream& os, const core::ModelResult<T>& data) {
                Serialize<T>(os, data);
                return os;
            }

            template<typename T=double>
            inline std::istream& operator>>(std::istream& is, core::ModelResult<T>& data) {
                data = Deserialize<T>(is);
                return is;
            }
        }
    }
}

#endif