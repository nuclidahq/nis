#ifndef IO_OUTPUT_HPP
#define IO_OUTPUT_HPP

#include <iostream>
#include <fstream>
#include <sstream>
#include <map>
#include <stdexcept>
#include <string>

#include "nis/model.hpp"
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

            template<typename T=double>
            static core::ModelResult<T> Deserialize(std::istream& is) {
                core::ModelResult<T> data;

                std::string line;
                std::string key, value;
                std::istringstream iss;
                
                while (std::getline(is, line)) {
                    if (line.empty() || line[0] == '#') {
                        continue;
                    }else if (line == "nuclides") {
                        while (std::getline(is, line)) {
                            // a line with only whitespace ends the block too
                            if (util::string_rtrim(line).empty() || line[0] == '#') {
                                break;
                            }
                            iss.str(line);
                            if(!(iss >> key >> value)){
                                throw std::invalid_argument("The line '" + line + "' needs a nuclide and its atoms.\n");
                            }
                            data.nuclides[key] = std::stod(value);
                            iss.clear();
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