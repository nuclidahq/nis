#ifndef IO_JSON_HPP
#define IO_JSON_HPP

// A small JSON reader and writer for the NIS input, the same format as the input of the server:
//
// {
//   "nuclides": {"Co59": 1e22, ...},              atoms of each nuclide at the start
//   "steps": [{"dt": 3600, "flux": 1e14}, ...],   dt in s, flux in n/m^2/s (0 is cooling, no flux
//                                                 uses the spectrum as it is given)
//   "spectrum": {"energies": [...], "values": [...]},   optional, group bounds in eV (ascending) and
//                                                       one value per group in n/cm^2/s
//   "threshold": 1e10                             optional, the threshold of the output
// }
//
// The reader takes only what the input needs: objects, arrays, numbers, strings, true, false and null.

#include <cctype>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <istream>
#include <iterator>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <ostream>
#include <sstream>
#include <stdexcept>
#include <set>
#include <string>
#include <vector>

#include "nis/model.hpp"
#include "nis/spectrum.hpp"

namespace nis{
    namespace io {
        namespace json {

            struct Value {
                enum class Type { Null, Bool, Number, String, Array, Object };
                Type type = Type::Null;
                bool boolean = false;
                double number = 0.0;
                std::string string;
                std::vector<Value> array;
                // the keys in the order of the text, so the nuclides keep their order
                std::vector<std::pair<std::string, Value>> object;

                const Value* find(const std::string& key) const {
                    for(const auto& item: object){
                        if(item.first == key){
                            return &item.second;
                        }
                    }
                    return nullptr;
                }
            };

            class Parser {
                public:
                    explicit Parser(const std::string& text) : _text(text) {}

                    Value parse(){
                        Value value = parse_value();
                        skip_space();
                        if(_pos != _text.size()){
                            fail("unexpected text after the end of the JSON");
                        }
                        return value;
                    }

                private:
                    const std::string& _text;
                    std::size_t _pos = 0;

                    [[noreturn]] void fail(const std::string& what) const {
                        // give the line and column, so the user can find the error
                        std::size_t line = 1, column = 1;
                        for(std::size_t i = 0; i < _pos && i < _text.size(); ++i){
                            if(_text[i] == '\n'){
                                ++line;
                                column = 1;
                            }
                            else{
                                ++column;
                            }
                        }
                        throw std::invalid_argument("JSON input, line " + std::to_string(line) + ", column " +
                                                    std::to_string(column) + ": " + what + "\n");
                    }

                    void skip_space(){
                        while(_pos < _text.size() && std::isspace(static_cast<unsigned char>(_text[_pos]))){
                            ++_pos;
                        }
                    }

                    char peek(){
                        skip_space();
                        if(_pos >= _text.size()){
                            fail("unexpected end of the JSON");
                        }
                        return _text[_pos];
                    }

                    void expect(char c){
                        if(peek() != c){
                            fail(std::string("expected '") + c + "'");
                        }
                        ++_pos;
                    }

                    bool match_word(const char* word){
                        const std::string w(word);
                        if(_text.compare(_pos, w.size(), w) == 0){
                            _pos += w.size();
                            return true;
                        }
                        return false;
                    }

                    Value parse_value(){
                        const char c = peek();
                        Value value;
                        if(c == '{'){
                            value.type = Value::Type::Object;
                            ++_pos;
                            if(peek() == '}'){
                                ++_pos;
                                return value;
                            }
                            std::set<std::string> keys;
                            while(true){
                                if(peek() != '"'){
                                    fail("expected a key in quotes");
                                }
                                std::string key = parse_string();
                                expect(':');
                                if(!keys.insert(key).second){
                                    fail("the key \"" + key + "\" is given two times");
                                }
                                value.object.emplace_back(std::move(key), parse_value());
                                const char next = peek();
                                ++_pos;
                                if(next == '}'){
                                    break;
                                }
                                if(next != ','){
                                    --_pos;
                                    fail("expected ',' or '}'");
                                }
                            }
                        }
                        else if(c == '['){
                            value.type = Value::Type::Array;
                            ++_pos;
                            if(peek() == ']'){
                                ++_pos;
                                return value;
                            }
                            while(true){
                                value.array.push_back(parse_value());
                                const char next = peek();
                                ++_pos;
                                if(next == ']'){
                                    break;
                                }
                                if(next != ','){
                                    --_pos;
                                    fail("expected ',' or ']'");
                                }
                            }
                        }
                        else if(c == '"'){
                            value.type = Value::Type::String;
                            value.string = parse_string();
                        }
                        else if(match_word("true")){
                            value.type = Value::Type::Bool;
                            value.boolean = true;
                        }
                        else if(match_word("false")){
                            value.type = Value::Type::Bool;
                        }
                        else if(match_word("null")){
                            value.type = Value::Type::Null;
                        }
                        else{
                            value.type = Value::Type::Number;
                            value.number = parse_number();
                        }
                        return value;
                    }

                    std::string parse_string(){
                        expect('"');
                        std::string out;
                        while(_pos < _text.size()){
                            const char c = _text[_pos++];
                            if(c == '"'){
                                return out;
                            }
                            if(c == '\\'){
                                if(_pos >= _text.size()){
                                    break;
                                }
                                const char e = _text[_pos++];
                                switch(e){
                                    case '"': out += '"'; break;
                                    case '\\': out += '\\'; break;
                                    case '/': out += '/'; break;
                                    case 'b': out += '\b'; break;
                                    case 'f': out += '\f'; break;
                                    case 'n': out += '\n'; break;
                                    case 'r': out += '\r'; break;
                                    case 't': out += '\t'; break;
                                    case 'u': {
                                        // names of nuclides are ASCII, keep a code point below 128 and
                                        // put '?' for the others
                                        if(_pos + 4 > _text.size()){
                                            fail("bad \\u escape");
                                        }
                                        const long code = std::strtol(_text.substr(_pos, 4).c_str(), nullptr, 16);
                                        _pos += 4;
                                        out += (code < 128) ? static_cast<char>(code) : '?';
                                        break;
                                    }
                                    default: fail("bad escape in a string");
                                }
                                continue;
                            }
                            out += c;
                        }
                        fail("a string has no end quote");
                    }

                    double parse_number(){
                        const char* start = _text.c_str() + _pos;
                        char* end = nullptr;
                        const double v = std::strtod(start, &end);
                        if(end == start){
                            fail("expected a value");
                        }
                        _pos += static_cast<std::size_t>(end - start);
                        return v;
                    }
            };

            inline Value parse(const std::string& text){
                return Parser(text).parse();
            }

            // the input of a JSON file: the model, and the threshold if the file gives one
            template<typename T=double>
            struct Input {
                core::BasicModel<T> model;
                std::optional<T> threshold;
            };

            inline double number_of(const Value& v, const std::string& where){
                if(v.type != Value::Type::Number){
                    throw std::invalid_argument("JSON input: " + where + " must be a number.\n");
                }
                return v.number;
            }

            inline std::vector<double> numbers_of(const Value* v, const std::string& where){
                if(v == nullptr || v->type != Value::Type::Array){
                    throw std::invalid_argument("JSON input: " + where + " must be a list of numbers.\n");
                }
                std::vector<double> out;
                out.reserve(v->array.size());
                for(std::size_t i = 0; i < v->array.size(); ++i){
                    out.push_back(number_of(v->array[i], where + "[" + std::to_string(i) + "]"));
                }
                return out;
            }

            template<typename T=double>
            Input<T> input_from_value(const Value& root){
                if(root.type != Value::Type::Object){
                    throw std::invalid_argument("JSON input: the input must be an object with \"nuclides\" and \"steps\".\n");
                }
                for(const auto& item: root.object){
                    if(item.first != "nuclides" && item.first != "steps" && item.first != "spectrum" && item.first != "threshold"){
                        throw std::invalid_argument("JSON input: unknown key \"" + item.first +
                                                    "\" (the keys are nuclides, steps, spectrum and threshold).\n");
                    }
                }

                Input<T> input;
                const Value* nuclides = root.find("nuclides");
                if(nuclides == nullptr || nuclides->type != Value::Type::Object){
                    throw std::invalid_argument("JSON input: \"nuclides\" must be an object of nuclide names and atoms, e.g. {\"Co59\": 1e22}.\n");
                }
                for(const auto& item: nuclides->object){
                    input.model.nuclides[item.first] = static_cast<T>(number_of(item.second, "the atoms of " + item.first));
                }

                const Value* steps = root.find("steps");
                if(steps == nullptr || steps->type != Value::Type::Array || steps->array.empty()){
                    throw std::invalid_argument("JSON input: \"steps\" must be a list of at least one step, e.g. [{\"dt\": 3600, \"flux\": 1e14}].\n");
                }
                for(std::size_t i = 0; i < steps->array.size(); ++i){
                    const Value& s = steps->array[i];
                    const std::string where = "step " + std::to_string(i + 1);
                    if(s.type != Value::Type::Object){
                        throw std::invalid_argument("JSON input: " + where + " must be an object with \"dt\" and \"flux\".\n");
                    }
                    for(const auto& item: s.object){
                        if(item.first != "dt" && item.first != "flux"){
                            throw std::invalid_argument("JSON input: " + where + " has an unknown key \"" + item.first + "\" (the keys are dt and flux).\n");
                        }
                    }
                    const Value* dt = s.find("dt");
                    if(dt == nullptr){
                        throw std::invalid_argument("JSON input: " + where + " has no \"dt\".\n");
                    }
                    core::TimeStep<T> step;
                    step.dt = static_cast<T>(number_of(*dt, where + " dt"));
                    const Value* flux = s.find("flux");
                    if(flux != nullptr && flux->type != Value::Type::Null){
                        step.flux = static_cast<T>(number_of(*flux, where + " flux"));
                    }
                    input.model.steps.push_back(step);
                }
                input.model.dt = input.model.steps.front().dt;

                const Value* spectrum = root.find("spectrum");
                if(spectrum != nullptr && spectrum->type != Value::Type::Null){
                    if(spectrum->type != Value::Type::Object){
                        throw std::invalid_argument("JSON input: \"spectrum\" must be an object with \"energies\" and \"values\".\n");
                    }
                    const std::vector<double> energies = numbers_of(spectrum->find("energies"), "spectrum energies");
                    const std::vector<double> values = numbers_of(spectrum->find("values"), "spectrum values");
                    // check here, as the spectrum asserts this
                    if(energies.size() != values.size() + 1){
                        throw std::invalid_argument("JSON input: the spectrum must have one more energy (group bound) than values, it has " +
                                                    std::to_string(energies.size()) + " energies and " +
                                                    std::to_string(values.size()) + " values.\n");
                    }
                    input.model.spectrum = std::make_shared<core::Spectrum<T>>(energies, values);
                }

                const Value* threshold = root.find("threshold");
                if(threshold != nullptr && threshold->type != Value::Type::Null){
                    input.threshold = static_cast<T>(number_of(*threshold, "threshold"));
                }
                return input;
            }

            template<typename T=double>
            Input<T> input_from_string(const std::string& text){
                return input_from_value<T>(parse(text));
            }

            template<typename T=double>
            Input<T> input_from_stream(std::istream& is){
                const std::string text((std::istreambuf_iterator<char>(is)), std::istreambuf_iterator<char>());
                return input_from_string<T>(text);
            }

            // a number as JSON: full precision, and no nan or inf (JSON has none, they are null)
            inline void write_number(std::ostream& os, double v){
                if(!std::isfinite(v)){
                    os << "null";
                    return;
                }
                std::ostringstream ss;
                ss << std::setprecision(std::numeric_limits<double>::max_digits10) << v;
                os << ss.str();
            }

            inline void write_string(std::ostream& os, const std::string& s){
                os << '"';
                for(const char c: s){
                    if(c == '"' || c == '\\'){
                        os << '\\' << c;
                    }
                    else if(static_cast<unsigned char>(c) < 0x20){
                        os << ' ';
                    }
                    else{
                        os << c;
                    }
                }
                os << '"';
            }

            // writes the model as JSON, so it can be read again with input_from_string
            template<typename T=double>
            void write_input(std::ostream& os, const core::BasicModel<T>& model, std::optional<T> threshold = std::nullopt){
                os << "{\n  \"nuclides\": {";
                bool first = true;
                for(const auto& n: model.nuclides){
                    os << (first ? "\n    " : ",\n    ");
                    write_string(os, n.first);
                    os << ": ";
                    write_number(os, static_cast<double>(n.second));
                    first = false;
                }
                os << "\n  },\n  \"steps\": [";
                std::vector<core::TimeStep<T>> steps = model.steps;
                if(steps.empty()){
                    steps.push_back(core::TimeStep<T>{model.dt, std::nullopt});
                }
                first = true;
                for(const auto& s: steps){
                    os << (first ? "\n    " : ",\n    ") << "{\"dt\": ";
                    write_number(os, static_cast<double>(s.dt));
                    if(s.flux.has_value()){
                        os << ", \"flux\": ";
                        write_number(os, static_cast<double>(s.flux.value()));
                    }
                    os << "}";
                    first = false;
                }
                os << "\n  ]";
                if(model.spectrum != nullptr){
                    os << ",\n  \"spectrum\": {\n    \"energies\": [";
                    first = true;
                    for(const auto v: model.spectrum->x()){
                        os << (first ? "" : ", ");
                        write_number(os, static_cast<double>(v));
                        first = false;
                    }
                    os << "],\n    \"values\": [";
                    first = true;
                    for(const auto v: model.spectrum->y()){
                        os << (first ? "" : ", ");
                        write_number(os, static_cast<double>(v));
                        first = false;
                    }
                    os << "]\n  }";
                }
                if(threshold.has_value()){
                    os << ",\n  \"threshold\": ";
                    write_number(os, static_cast<double>(threshold.value()));
                }
                os << "\n}\n";
            }

            // true if the text is JSON: the first character that is not a space is '{'
            inline bool looks_like_json(std::istream& is){
                const auto start = is.tellg();
                char c = 0;
                bool json = false;
                while(is.get(c)){
                    if(!std::isspace(static_cast<unsigned char>(c))){
                        json = (c == '{');
                        break;
                    }
                }
                is.clear();
                is.seekg(start);
                return json;
            }
        }
    }
}

#endif
