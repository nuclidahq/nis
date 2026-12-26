#include <cmath>
#include <fstream>
#include <iterator>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>

#include "nis/physics.hpp"
#include "nis/nuclides.hpp"
#include "nis/util.hpp"
#include "nis/endf/decay.hpp"

#include "nis/endf/core.hpp"

namespace nis {
    namespace endf {

        int get_parent_zai(const njoy::ENDFtk::tree::Material& material){
            const int mf_number = 1;
            const int mt_number = 451;
            if(material.hasMF(mf_number)){
                njoy::ENDFtk::tree::File file = material.file(mf_number);
                if(file.hasMT(mt_number)){
                    njoy::ENDFtk::tree::Section section = file.MT(mt_number);
                    auto parsed_section = section.parse<mf_number, mt_number>();
                    const int za = parsed_section.ZA();
                    // ENDFtk gives us the isomeric state as an unsigned int
                    const int i = static_cast<int>(parsed_section.LISO());
                    const int zai = za*10 + i;
                    return zai;
                }
            }
            throw std::runtime_error("Material has no MF=1 MT=451 section, cannot get the parent ZAI");
        }

        namespace {

            // the columns of MAT, MF and MT in an ENDF line
            constexpr std::size_t mat_column = 66;
            constexpr std::size_t mf_column = 70;

            // the position just after the end line of the tape (TEND, MAT=-1), npos if there is no end line
            std::size_t _position_after_tend(const std::string& content){
                const std::string tend = "  -1 0  0";
                std::size_t position = content.find(tend);
                while(position != std::string::npos){
                    const std::size_t newline = (position == 0) ? std::string::npos : content.rfind('\n', position - 1);
                    const std::size_t line_start = (newline == std::string::npos) ? 0 : newline + 1;
                    if(position - line_start == mat_column){
                        const std::size_t line_end = content.find('\n', position);
                        return (line_end == std::string::npos) ? content.size() : line_end + 1;
                    }
                    position = content.find(tend, position + 1);
                }
                return std::string::npos;
            }
        }

        void check_end_of_tape(std::istream& in, const std::string& filename){
            std::string line;
            while(std::getline(in, line)){
                // MF=1 MT=451 is the start of a nuclide
                if((line.size() >= mf_column + 5) && (line.compare(mf_column, 5, " 1451") == 0)){
                    throw std::runtime_error("The file '" + filename + "' has more nuclides after its end line (TEND, "
                        "MAT=-1), and they would not be read. ENDF files cannot be joined with \"cat\": make one tape "
                        "of them, for example with nispy.data.process");
                }
            }
        }

        njoy::ENDFtk::tree::Tape read_tape_from_file(const std::string& filename){
            std::ifstream in(filename, std::ios::in | std::ios::binary);
            if(!in){
                throw std::runtime_error("Could not open file '" + filename + "'");
            }
            const std::string content{std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>()};
            const std::size_t end = _position_after_tend(content);
            if((end != std::string::npos) && (end < content.size())){
                std::istringstream rest(content.substr(end));
                check_end_of_tape(rest, filename);
            }
            return njoy::ENDFtk::tree::Tape(content);
        }

    }
}
