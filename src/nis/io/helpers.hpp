#ifndef IO_HELPERS_HPP
#define IO_HELPERS_HPP

#include <cassert>
#include <iostream>
#include <fstream>
#include <sstream>
#include <limits>
#include <map>

#include <Eigen/Core>
#include "nis/io/input.hpp"
#include "nis/io/json.hpp"
#include "nis/io/output.hpp"
#include "nis/nuclides.hpp"
#include "nis/util.hpp"
#include "nis/zai.hpp"

using namespace nis::io::input;
using namespace nis::io::output;

namespace nis{
    namespace io {
        namespace helpers{
            
            template<typename T>
            Eigen::VectorX<T> vector_from_inventory(const std::map<std::string, T>& inventory){
                Eigen::VectorX<T> vec = Eigen::VectorX<T>::Zero(data::ZAI_SIZE);

                for (auto it = inventory.begin(); it != inventory.end(); ++it) {
                    const auto found = data::ZAI_MAP.find(zai::get_from_name(it->first));
                    if(found != data::ZAI_MAP.end()){
                        vec(found->second) = it->second;
                    }
                }

                return vec;
            }

            // vector must be of size data::ZAI_SIZE
            template<typename T>
            std::map<std::string, T> inventory_from_vector(const Eigen::VectorX<T>& vec, const T& threshold=T()){
                assert(data::ZAI_SIZE == vec.size());
                std::map<std::string, T> inv;

                const int vec_size = vec.size();
                for(int i=0; i<vec_size;++i){
                    const auto val = vec(i);
                    if(!(val > threshold)){
                        continue;
                    }
                    // the index of a nuclide is its position in ALL_ZAIS, the sink (and any other index) has no ZAI
                    const int zai = (i < data::MAX_SIZE) ? data::ALL_ZAIS[i] : -1;
                    inv.insert(std::make_pair(zai::get_name_from(zai), val));
                }

                return inv;
            }

            // The inventory of the next step, from the result of a step. It gives the same vector as
            // vector_from_inventory(inventory_from_vector(vec)), without the maps and the names:
            // only the values above zero are kept, and the sink is set to zero (it has no name).
            // This needs the name of each nuclide to give its ZAI again (a test checks this).
            template<typename T>
            Eigen::VectorX<T> clean_between_steps(const Eigen::VectorX<T>& vec){
                assert(data::ZAI_SIZE == vec.size());
                Eigen::VectorX<T> next = Eigen::VectorX<T>::Zero(vec.size());
                for(int i=0; i<data::MAX_SIZE; ++i){
                    if(vec(i) > T()){
                        next(i) = vec(i);
                    }
                }
                return next;
            }

            template<typename T, template <typename> class Container>
            Container<T> from_file(std::string filename){
                Container<T> data;

                std::ifstream file(filename);
                if (!file) {
                    std::cerr << "Error opening file: " << filename << std::endl;
                    return data;
                }

                file >> data;

                return data;
            }

            // Reads an input file, in the text format or in JSON (the first character that is not
            // a space is '{'). A text input has no threshold.
            template<typename T=double>
            json::Input<T> read_input_file(const std::string& filename){
                std::ifstream file(filename);
                if (!file) {
                    throw std::invalid_argument("Cannot open the input file: " + filename + "\n");
                }
                if(json::looks_like_json(file)){
                    return json::input_from_stream<T>(file);
                }
                json::Input<T> input;
                file >> input.model;
                return input;
            }

            // Writes an input file: JSON if the name ends in .json, else the text format.
            // The text format has no threshold.
            template<typename T=double>
            void write_input_file(const json::Input<T>& input, const std::string& filename){
                std::ofstream file(filename);
                if (!file) {
                    throw std::invalid_argument("Cannot write the input file: " + filename + "\n");
                }
                const bool is_json = filename.size() >= 5 && filename.compare(filename.size() - 5, 5, ".json") == 0;
                if(is_json){
                    json::write_input<T>(file, input.model, input.threshold);
                }
                else{
                    // full precision, so the input can be read again with the same values
                    file.precision(std::numeric_limits<T>::max_digits10);
                    file << input.model;
                }
            }

            template<typename T, template <typename> class Container>
            void to_file(const Container<T>& data, std::string filename){
                std::ofstream file(filename);

                if (!file) {
                    std::cerr << "Error opening file: " << filename << std::endl;
                    return;
                }

                file << data;
            }
        }
    }
}

#endif