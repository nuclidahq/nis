#include <iostream>
#include <sstream>

#include "nis/nuclides.hpp"
#include "nis/util.hpp"

#include "nis/zai.hpp"

namespace nis {
    namespace zai {

        int get_from_name(const std::string& name){
            std::string trimmed = util::string_rtrim(name);
            const std::size_t first = trimmed.find_first_not_of(" \t\r\n");
            if(first == std::string::npos){
                return -1;
            }
            trimmed = trimmed.substr(first);
            const std::string lower = util::string_lower(trimmed);

            std::size_t pos = 0;
            while(pos < lower.size() && std::isalpha(static_cast<unsigned char>(lower[pos]))){
                ++pos;
            }
            if(pos == 0 || pos == lower.size()){
                return -1;
            }
            const std::string element = lower.substr(0, pos);

            int z = 0;
            for(const auto& pair : data::Z_ELEMENT_MAP){
                if(util::string_lower(pair.second) == element){
                    z = pair.first;
                    break;
                }
            }
            if(z == 0){
                return -1;
            }

            const std::size_t digits_start = pos;
            while(pos < lower.size() && std::isdigit(static_cast<unsigned char>(lower[pos]))){
                ++pos;
            }
            if(pos == digits_start){
                return -1;
            }

            int a = 0;
            try {
                a = std::stoi(lower.substr(digits_start, pos - digits_start));
            } catch(...) {
                return -1;
            }
            if(a <= 0 || a >= 1000){
                return -1;
            }

            int i = 0;
            if(pos < lower.size()){
                if(pos + 1 != lower.size()){
                    return -1;
                }
                const unsigned char i_char = static_cast<unsigned char>(lower[pos]);
                // "g" is the ground state, e.g. Co58g
                bool found_isomer = (i_char == 'g');
                for(const auto& pair : META_STABLE_MAP){
                    if(pair.first != 0 && std::tolower(pair.second) == i_char){
                        i = pair.first;
                        found_isomer = true;
                        break;
                    }
                }
                if(!found_isomer){
                    return -1;
                }
            }

            return make(z, a, i);
        }

        std::string get_name_from(int zai){
            triple z_a_i = decompose(zai);
            const int z = std::get<0>(z_a_i);
            const int a = std::get<1>(z_a_i);
            const int i = std::get<2>(z_a_i);

            // no matching Z then return null string
            if((data::Z_ELEMENT_MAP.count(z) == 0) || (META_STABLE_MAP.count(i) == 0)){
                return "";
            }

            std::string element_name = data::Z_ELEMENT_MAP.at(z);
            std::stringstream ss;
            ss << element_name << std::to_string(a) << META_STABLE_MAP.at(i);
            std::string name = util::string_rtrim(ss.str());

            return name.empty() ? "SINK" : name;
        }

    }
}
