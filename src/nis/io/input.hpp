#ifndef IO_INPUT_HPP
#define IO_INPUT_HPP

#include <algorithm>
#include <cstdlib>
#include <cmath>
#include <iostream>
#include <fstream>
#include <limits>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>
#include <sstream>
#include <map>
#include <memory>

#include "nis/spectrum.hpp"
#include "nis/model.hpp"
#include "nis/util.hpp"

namespace nis{
    namespace io {
        namespace input {

            namespace detail {

                inline double number(const std::string& text, const std::string& where, const std::string& key){
                    std::size_t used = 0;
                    double value = 0.0;
                    try{
                        value = std::stod(text, &used);
                    }
                    catch(const std::exception&){
                        used = 0;
                    }
                    if(text.empty() || (used != text.size()) || !std::isfinite(value) || (value < 0.0)){
                        throw std::invalid_argument(where + key + " must be a number that is not negative, not " + text);
                    }
                    return value;
                }

                inline unsigned long long whole_number(const std::string& text, const std::string& where,
                                                       const std::string& key, unsigned long long low,
                                                       unsigned long long high){
                    // up to 20 digits (the largest 64 bit number); std::stoull throws for a larger number
                    bool digits = !text.empty() && (text.size() <= 20) &&
                                  (text.find_first_not_of("0123456789") == std::string::npos);
                    unsigned long long value = 0;
                    if(digits){
                        try{
                            value = std::stoull(text);
                        }
                        catch(const std::out_of_range&){
                            digits = false;
                        }
                    }
                    if(!digits || (value < low) || (value > high)){
                        throw std::invalid_argument(where + key + " must be a whole number from " + std::to_string(low) +
                                                    " to " + std::to_string(high) + ", not " + text);
                    }
                    return value;
                }

                inline std::string choice(const std::string& text, const std::string& where, const std::string& key,
                                          const std::vector<std::string>& choices){
                    std::string names;
                    for(const auto& c: choices){
                        if(c == text){
                            return text;
                        }
                        names += (names.empty() ? "" : ", ") + c;
                    }
                    throw std::invalid_argument(where + key + " must be one of " + names + ", not " + text);
                }

                // the shortest text (15, 16 or 17 digits) that the reader reads as the same value. std::strtod, as
                // std::stod throws for a subnormal value (i.e. 1e-310).
                inline std::string exact_number(double value){
                    std::string text;
                    for(int digits = std::numeric_limits<double>::digits10;
                        digits <= std::numeric_limits<double>::max_digits10; ++digits){
                        std::ostringstream os;
                        os.precision(digits);
                        os << value;
                        text = os.str();
                        if(std::strtod(text.c_str(), nullptr) == value){
                            break;
                        }
                    }
                    return text;
                }

                // one setting of the uncertainty section as words, {"<setting>", "<value>"} or
                // {"reaction", "<target>", "<mt>", "<value>", ["<product>"]}. where starts each error text, and
                // number is the line (or the place) of the setting in the input. The text and the JSON input use it.
                template<typename T>
                void read_uncertainty_words(core::UncertaintyInput<T>& input, std::set<std::string>& given,
                                            const std::vector<std::string>& words, const std::string& where, int number){
                    if(words.empty()){
                        return;
                    }
                    const std::string& key = words[0];
                    if(key == "reaction"){
                        input.reactions.push_back(core::ReactionUncertaintyLine{number, {words.begin() + 1, words.end()}, where});
                        return;
                    }
                    const std::vector<std::string> settings = {"method", "flux", "default_reaction", "budget",
                                                               "derivatives", "samples", "seed", "sampling", "threads"};
                    if(std::find(settings.begin(), settings.end(), key) == settings.end()){
                        throw std::invalid_argument(where + "unknown uncertainty setting " + key + ", give method, flux, "
                                                    "default_reaction, reaction, budget, derivatives, samples, seed, sampling or threads");
                    }
                    if(words.size() != 2){
                        throw std::invalid_argument(where + key + " needs one value");
                    }
                    if(!given.insert(key).second){
                        throw std::invalid_argument(where + key + " is given two times");
                    }
                    const std::string& value = words[1];
                    if(key == "method"){
                        input.method = choice(value, where, key, {"linear", "monte-carlo", "none"});
                    } else if(key == "flux"){
                        input.flux = static_cast<T>(detail::number(value, where, key));
                    } else if(key == "default_reaction"){
                        input.default_reaction = static_cast<T>(detail::number(value, where, key));
                    } else if(key == "budget"){
                        input.budget = static_cast<int>(whole_number(value, where, key, 0, 100000));
                    } else if(key == "derivatives"){
                        input.derivatives = choice(value, where, key, {"forward", "adjoint"});
                    } else if(key == "samples"){
                        input.samples = static_cast<int>(whole_number(value, where, key, 2, 1000000));
                    } else if(key == "seed"){
                        input.seed = whole_number(value, where, key, 0, std::numeric_limits<unsigned long long>::max());
                    } else if(key == "sampling"){
                        input.sampling = choice(value, where, key, {"lhs", "random"});
                    } else {
                        input.threads = static_cast<int>(whole_number(value, where, key, 0, 100000));
                    }
                }

                // one line of the uncertainty section, "<setting> <value>" or "reaction <target> <mt> <value> [product]"
                template<typename T>
                void read_uncertainty_line(core::UncertaintyInput<T>& input, std::set<std::string>& given,
                                           const std::string& line, int number){
                    std::istringstream iss(line);
                    std::vector<std::string> words;
                    std::string word;
                    while(iss >> word){
                        words.push_back(word);
                    }
                    read_uncertainty_words(input, given, words, "input line " + std::to_string(number) + ": ", number);
                }

                // true if the input has an uncertainty section, or a setting that is not the default
                template<typename T>
                bool has_uncertainty(const core::UncertaintyInput<T>& input){
                    const core::UncertaintyInput<T> defaults;
                    return input.given || (input.method != defaults.method) || (input.flux != defaults.flux) ||
                           (input.default_reaction != defaults.default_reaction) ||
                           !input.reactions.empty() || input.budget || input.derivatives || input.samples || input.seed ||
                           input.sampling || input.threads;
                }

                template<typename T>
                void write_uncertainty(std::ostream& os, const core::UncertaintyInput<T>& input){
                    if(!has_uncertainty(input)){
                        return;
                    }
                    os << "\nuncertainty\n    method " << input.method << "\n";
                    // the values are the same when they are read again
                    if(input.flux != T(0)){
                        os << "    flux " << exact_number(static_cast<double>(input.flux)) << "\n";
                    }
                    if(input.default_reaction != T(0)){
                        os << "    default_reaction " << exact_number(static_cast<double>(input.default_reaction)) << "\n";
                    }
                    for(const auto& reaction: input.reactions){
                        os << "    reaction";
                        for(const auto& field: reaction.fields){
                            os << " " << field;
                        }
                        os << "\n";
                    }
                    if(input.budget){ os << "    budget " << input.budget.value() << "\n"; }
                    if(input.derivatives){ os << "    derivatives " << input.derivatives.value() << "\n"; }
                    if(input.samples){ os << "    samples " << input.samples.value() << "\n"; }
                    if(input.seed){ os << "    seed " << input.seed.value() << "\n"; }
                    if(input.sampling){ os << "    sampling " << input.sampling.value() << "\n"; }
                    if(input.threads){ os << "    threads " << input.threads.value() << "\n"; }
                }
            }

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
                detail::write_uncertainty(os, data.uncertainty);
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
                int number = 0;
                const auto next = [&is, &line, &number](){
                    if(!std::getline(is, line)){
                        return false;
                    }
                    ++number;
                    return true;
                };
                // the next line of a block, as next_block_line
                const auto next_block = [&next, &line](){
                    if(!next()){
                        return false;
                    }
                    line = clean_line(line);
                    return !line.empty();
                };
                bool has_uncertainty = false;

                while (next()) {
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
                        while (next_block()) {
                            const auto words = split_words(line);
                            // a dt line here is a step after a block with no empty line at its end
                            if (words.size() != 2 || words[0] == "dt") {
                                invalid_line(line, "a line of the nuclides must be \"<nuclide> <atoms>\", and an empty line ends the block");
                            }
                            data.nuclides[words[0]] = parse_number(words[1], line);
                        }
                    } else if (line == "spectrum") {
                        // the group bounds, then the values
                        std::vector<double> energies;
                        std::vector<double> values;
                        for (auto* numbers: {&energies, &values}) {
                            if (!next_block()) {
                                break;
                            }
                            for (const auto& word: split_words(line)) {
                                numbers->push_back(parse_number(word, line));
                            }
                        }
                        data.spectrum = std::make_shared<core::Spectrum<double>>(energies, values);
                    } else if (line == "uncertainty") {
                        if(has_uncertainty){
                            throw std::invalid_argument("input line " + std::to_string(number) +
                                                        ": the uncertainty section is given two times");
                        }
                        has_uncertainty = true;
                        data.uncertainty.given = true;
                        // until an empty line, a line with only spaces is also empty; a comment line does not end
                        // it, and a comment after a setting is not part of the setting
                        std::set<std::string> given;
                        while (next() && (line.find_first_not_of(" \t\r") != std::string::npos)) {
                            const std::string setting = clean_line(line);
                            if (!setting.empty()) {
                                detail::read_uncertainty_line(data.uncertainty, given, setting, number);
                            }
                        }
                    } else {
                        invalid_line(line, "it must be a \"dt\" line, \"nuclides\", \"spectrum\" or \"uncertainty\" (an empty line or a comment ends a block)");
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