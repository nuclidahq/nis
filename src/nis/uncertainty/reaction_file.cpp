#include <cmath>
#include <fstream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <utility>

#include "nis/nuclides.hpp"
#include "nis/util.hpp"
#include "nis/zai.hpp"
#include "nis/data/reaction.hpp"

#include "nis/uncertainty/uncertainty.hpp"

// The reaction uncertainties: a CSV file (nispy, bench.py) or the "reaction" lines of the input deck (the nis program).

namespace nis {
    namespace uncertainty {

        namespace {

            std::string _trim(const std::string& text){
                const auto first = text.find_first_not_of(" \t\r");
                if(first == std::string::npos){
                    return "";
                }
                return text.substr(first, text.find_last_not_of(" \t\r") - first + 1);
            }

            // the ZAI of a nuclide name, only if the name is exactly a nuclide (i.e. "Co59", "Co60m"), else -1
            int _nuclide(const std::string& name){
                const int zai = zai::get_from_name(name);
                if(zai <= 0){
                    return -1;
                }
                const std::string back = zai::get_name_from(zai);
                return (!back.empty() && (util::string_lower(back) == util::string_lower(name))) ? zai : -1;
            }

            int _integer(const std::string& text){
                if(text.empty() || (text.find_first_not_of("0123456789") != std::string::npos) || (text.size() > 6)){
                    throw std::invalid_argument("");
                }
                return std::stoi(text);
            }

            double _number(const std::string& text){
                std::size_t used = 0;
                const double value = std::stod(text, &used);
                if((used != text.size()) || !std::isfinite(value)){
                    throw std::invalid_argument("");
                }
                return value;
            }

            ReactionKey _key(const std::vector<std::string>& fields, const std::string& where){
                const int target = _nuclide(fields[0]);
                if((target < 0) || (data::ZAI_MAP.count(target) == 0)){
                    throw std::invalid_argument(where + "unknown target nuclide " + fields[0]);
                }
                int mt = 0;
                try{
                    mt = _integer(fields[1]);
                }
                catch(const std::exception&){
                    throw std::invalid_argument(where + "the MT must be a whole number, not " + fields[1]);
                }
                const bool needs_product = (mt == data::INELASTIC_MT) || (mt == data::ANYTHING_MT);
                if(!needs_product && !data::is_reaction_mt(mt)){
                    throw std::invalid_argument(where + "MT=" + fields[1] + " is not a reaction that NIS uses");
                }
                if(needs_product != (fields.size() == 4)){
                    throw std::invalid_argument(where + (needs_product ? "MT=4 and MT=5 need the product"
                                                                       : "only MT=4 and MT=5 have a product"));
                }
                int product = 0;
                if(needs_product){
                    product = _nuclide(fields[3]);
                    if(product < 0){
                        throw std::invalid_argument(where + "unknown product nuclide " + fields[3]);
                    }
                    if((mt == data::INELASTIC_MT) && ((product/10 != target/10) || (product % 10 == 0))){
                        throw std::invalid_argument(where + "the product of MT=4 must be an isomer of the target");
                    }
                }
                return ReactionKey{target, mt, product};
            }
        }

        namespace {

            // reads the lines one by one, so a reaction that is given two times is an error
            class Reader {
            public:
                explicit Reader(std::string format): _format(std::move(format)) {}

                void add(const std::vector<std::string>& fields, const std::string& where, int line){
                    if((fields.size() < 3) || (fields.size() > 4)){
                        throw std::invalid_argument(where + "give " + _format);
                    }
                    const ReactionKey key = _key(fields, where);
                    double sigma = 0.0;
                    try{
                        sigma = _number(fields[2]);
                    }
                    catch(const std::exception&){
                        throw std::invalid_argument(where + "the relative uncertainty must be a number, not " + fields[2]);
                    }
                    if(sigma < 0.0){
                        throw std::invalid_argument(where + "the relative uncertainty must not be negative");
                    }
                    const auto [found, added] = _line_of.emplace(key, line);
                    if(!added){
                        throw std::invalid_argument(where + reaction_name(key) + " is also on line " + std::to_string(found->second));
                    }
                    _data.push_back(relative_uncertainty(key, sigma));
                }

                ReactionCovarianceData data() const {
                    return _data;
                }

            private:
                std::string _format;
                ReactionCovarianceData _data;
                std::map<ReactionKey, int> _line_of;
            };
        }

        ReactionCovarianceData read_reaction_uncertainties(std::istream& input, const std::string& source){
            Reader reader("target,mt,relative_uncertainty[,product]");
            std::string line;
            int number = 0;
            while(std::getline(input, line)){
                ++number;
                line = _trim(line);
                if(line.empty() || (line[0] == '#') || ((number == 1) && (line.rfind("target", 0) == 0))){
                    continue;
                }
                std::vector<std::string> fields;
                std::stringstream ss(line);
                std::string field;
                while(std::getline(ss, field, ',')){
                    fields.push_back(_trim(field));
                }
                reader.add(fields, source + " line " + std::to_string(number) + ": ", number);
            }
            // a read error (i.e. the file is a directory) is not the end of the file
            if(input.bad()){
                throw std::invalid_argument("Can not read the reaction uncertainties of " + source);
            }
            return reader.data();
        }

        ReactionCovarianceData reaction_uncertainties(const std::vector<core::ReactionUncertaintyLine>& lines){
            Reader reader("reaction <target> <mt> <relative_uncertainty> [product]");
            for(const auto& line: lines){
                reader.add(line.fields, line.where.empty() ? "input line " + std::to_string(line.line) + ": " : line.where,
                           line.line);
            }
            return reader.data();
        }

        ReactionCovarianceData read_reaction_uncertainties_from_file(const std::string& filename){
            std::ifstream file(filename);
            if(!file){
                throw std::invalid_argument("Can not open the reaction uncertainty file " + filename);
            }
            return read_reaction_uncertainties(file, filename);
        }

    }
}
