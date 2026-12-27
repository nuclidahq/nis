#ifndef IO_HELPERS_HPP
#define IO_HELPERS_HPP

#include <cassert>
#include <filesystem>
#include <iostream>
#include <fstream>
#include <sstream>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>
#include <system_error>

#include <Eigen/Core>
#include "nis/io/input.hpp"
#include "nis/io/json.hpp"
#include "nis/io/output.hpp"
#include "nis/nuclides.hpp"
#include "nis/util.hpp"
#include "nis/zai.hpp"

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
                    // the index of a nuclide is its position in ALL_ZAIS, the sink has no ZAI
                    inv.insert(std::make_pair((i < data::MAX_SIZE) ? zai::get_name_from(data::ALL_ZAIS[i]) : zai::SINK_NAME, val));
                }

                return inv;
            }

            // The inventory of the next step, from the result of a step. It gives the same vector as
            // vector_from_inventory(inventory_from_vector(vec)), without the maps and the names:
            // only the values above zero are kept, and the sink is set to zero (its name is not a nuclide).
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

            // The end of a write: the last part can still be in the buffer, so a full disk shows only after the flush
            inline void check_written(std::ofstream& file, const std::string& filename){
                file.flush();
                if (!file) {
                    throw std::runtime_error("Could not write all of the file: " + filename + "\n");
                }
            }

            // All the text of a file. It is read one time from the start to the end, so a pipe (e.g. /dev/stdin) works too.
            // Error is the type of the exception if this is not possible.
            template<typename Error>
            std::string read_text(const std::string& filename, const std::string& message){
                // some systems open a folder and read it as an empty file
                std::error_code ec;
                if (std::filesystem::is_directory(filename, ec)) {
                    throw Error(message + filename + " (it is a folder)\n");
                }
                std::ifstream file(filename);
                if (!file) {
                    throw Error(message + filename + "\n");
                }
                std::string text;
                char part[65536];
                // the last part is shorter, and ends the loop
                while (file.read(part, sizeof(part)) || file.gcount() > 0) {
                    text.append(part, static_cast<std::size_t>(file.gcount()));
                }
                if (file.bad()) {
                    throw Error(message + filename + " (a read error)\n");
                }
                return text;
            }

            template<typename T, template <typename> class Container>
            Container<T> from_file(const std::string& filename){
                Container<T> data;

                std::istringstream text(read_text<std::runtime_error>(filename, "Error opening file: "));

                // a model or a result
                using input::operator>>;
                using output::operator>>;
                text >> data;

                return data;
            }

            // Reads an input file, in the text format or in JSON (the first character that is not
            // a space is '{'). A text input has no threshold.
            template<typename T=double>
            json::Input<T> read_input_file(const std::string& filename){
                std::istringstream text(read_text<std::invalid_argument>(filename, "Cannot open the input file: "));
                if(json::looks_like_json(text)){
                    return json::input_from_stream<T>(text);
                }
                json::Input<T> input;
                input::operator>>(text, input.model);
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
                    input::operator<<(file, input.model);
                }
                check_written(file, filename);
            }

            template<typename T, template <typename> class Container>
            void to_file(const Container<T>& data, const std::string& filename){
                std::ofstream file(filename);

                if (!file) {
                    throw std::runtime_error("Error opening file: " + filename);
                }

                // full precision, so the file can be read again with the same values
                file.precision(std::numeric_limits<T>::max_digits10);
                // a model or a result
                using input::operator<<;
                using output::operator<<;
                file << data;
                check_written(file, filename);
            }
        }
    }
}

#endif