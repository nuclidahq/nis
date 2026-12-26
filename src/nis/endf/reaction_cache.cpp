#include <cstdint>
#include <cstring>
#include <fstream>
#include <map>
#include <stdexcept>

#include "nis/endf/reaction_cache.hpp"

namespace nis {
    namespace endf {

        // the header: 8 characters, the version, then a number to check the byte order
        constexpr char CACHE_MAGIC[8] = {'N', 'I', 'S', 'R', 'E', 'A', 'C', '\0'};
        constexpr std::uint32_t CACHE_VERSION = 2;
        constexpr std::uint32_t CACHE_BYTE_ORDER = 0x01020304;

        namespace detail {

            template<typename T>
            void write_value(std::ofstream& out, const T& value){
                out.write(reinterpret_cast<const char*>(&value), sizeof(T));
            }

            void write_array(std::ofstream& out, const double* values, std::uint64_t size){
                out.write(reinterpret_cast<const char*>(values), static_cast<std::streamsize>(size*sizeof(double)));
            }

            template<typename T>
            T read_value(std::ifstream& in){
                T value;
                in.read(reinterpret_cast<char*>(&value), sizeof(T));
                if(!in){
                    throw std::runtime_error("The reaction cache ends too soon");
                }
                return value;
            }

            void read_array(std::ifstream& in, double* values, std::uint64_t size){
                in.read(reinterpret_cast<char*>(values), static_cast<std::streamsize>(size*sizeof(double)));
                if(!in){
                    throw std::runtime_error("The reaction cache ends too soon");
                }
            }

        }

        void write_reaction_cache(const ReactionData& reaction_data, const std::string& filename){
            std::ofstream out(filename, std::ios::binary);
            if(!out){
                throw std::runtime_error("Could not open file '" + filename + "' to write");
            }

            // each energy grid once, in the order we first see it
            std::map<std::vector<double>, std::uint32_t> grid_index;
            std::vector<const std::vector<double>*> grids;
            for(const auto& xs: reaction_data){
                if(grid_index.emplace(xs.energies, static_cast<std::uint32_t>(grids.size())).second){
                    grids.push_back(&xs.energies);
                }
            }

            out.write(CACHE_MAGIC, sizeof(CACHE_MAGIC));
            detail::write_value(out, CACHE_VERSION);
            detail::write_value(out, CACHE_BYTE_ORDER);

            detail::write_value(out, static_cast<std::uint64_t>(grids.size()));
            for(const auto* grid: grids){
                detail::write_value(out, static_cast<std::uint64_t>(grid->size()));
                detail::write_array(out, grid->data(), grid->size());
            }

            detail::write_value(out, static_cast<std::uint64_t>(reaction_data.size()));
            for(const auto& xs: reaction_data){
                if(xs.values.size() != xs.energies.size()){
                    throw std::invalid_argument("A cross section must have the same number of energies and values");
                }
                // only the values from the first to the last non-zero, the rest are 0
                std::uint64_t first = 0;
                std::uint64_t last = xs.values.size();
                while((first < last) && (xs.values[first] == 0.0)){
                    ++first;
                }
                while((last > first) && (xs.values[last-1] == 0.0)){
                    --last;
                }

                detail::write_value(out, static_cast<std::int32_t>(xs.parent_zai));
                detail::write_value(out, static_cast<std::int32_t>(xs.mt_number));
                detail::write_value(out, static_cast<std::int32_t>(xs.final_state));
                detail::write_value(out, static_cast<std::int32_t>(xs.product_za));
                detail::write_value(out, grid_index.at(xs.energies));
                detail::write_value(out, first);
                detail::write_value(out, last - first);
                detail::write_array(out, xs.values.data() + first, last - first);
            }

            if(!out){
                throw std::runtime_error("Could not write the reaction cache '" + filename + "'");
            }
        }

        bool is_reaction_cache(const std::string& filename){
            std::ifstream in(filename, std::ios::binary);
            char magic[sizeof(CACHE_MAGIC)] = {};
            in.read(magic, sizeof(magic));
            return in && (std::memcmp(magic, CACHE_MAGIC, sizeof(CACHE_MAGIC)) == 0);
        }

        ReactionData read_reaction_cache(const std::string& filename){
            std::ifstream in(filename, std::ios::binary);
            if(!in){
                throw std::runtime_error("Could not open file '" + filename + "'");
            }

            char magic[sizeof(CACHE_MAGIC)] = {};
            in.read(magic, sizeof(magic));
            if(!in || (std::memcmp(magic, CACHE_MAGIC, sizeof(CACHE_MAGIC)) != 0)){
                throw std::runtime_error("'" + filename + "' is not a reaction cache");
            }
            if(detail::read_value<std::uint32_t>(in) != CACHE_VERSION){
                throw std::runtime_error("'" + filename + "' is a reaction cache of another version, make it again");
            }
            if(detail::read_value<std::uint32_t>(in) != CACHE_BYTE_ORDER){
                throw std::runtime_error("'" + filename + "' was made on a machine with another byte order, make it again");
            }

            std::vector<std::vector<double>> grids(detail::read_value<std::uint64_t>(in));
            for(auto& grid: grids){
                grid.resize(detail::read_value<std::uint64_t>(in));
                detail::read_array(in, grid.data(), grid.size());
            }

            ReactionData reaction_data(detail::read_value<std::uint64_t>(in));
            for(auto& xs: reaction_data){
                xs.parent_zai = detail::read_value<std::int32_t>(in);
                xs.mt_number = detail::read_value<std::int32_t>(in);
                xs.final_state = detail::read_value<std::int32_t>(in);
                xs.product_za = detail::read_value<std::int32_t>(in);
                const auto grid = detail::read_value<std::uint32_t>(in);
                const auto first = detail::read_value<std::uint64_t>(in);
                const auto count = detail::read_value<std::uint64_t>(in);
                if((grid >= grids.size()) || (first > grids[grid].size()) || (count > grids[grid].size() - first)){
                    throw std::runtime_error("The reaction cache '" + filename + "' is not valid");
                }
                xs.energies = grids[grid];
                xs.values.assign(xs.energies.size(), 0.0);
                detail::read_array(in, xs.values.data() + first, count);
            }
            return reaction_data;
        }

        ReactionData read_reaction_data(const std::string& filename){
            if(is_reaction_cache(filename)){
                return read_reaction_cache(filename);
            }
            return read_reaction_data_from_file(filename);
        }
    }
}
