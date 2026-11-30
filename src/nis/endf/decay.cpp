#include <cmath>
#include <list>
#include <map>

#include "nis/util.hpp"

#include "nis/endf/decay.hpp"


namespace nis {
    namespace endf {

        namespace {

            // the decay type of each RTYP number
            const std::map<int, data::DecayType> RTYP_DECAY_TYPES = {
                {0, data::DecayType::GAMMA},
                {1, data::DecayType::BETA_MINUS},
                {2, data::DecayType::BETA_PLUS},
                {3, data::DecayType::ISOMERIC_TRANSITION},
                {4, data::DecayType::ALPHA},
                {5, data::DecayType::NEUTRON},
                {6, data::DecayType::SPONTANEOUS_FISSION},
                {7, data::DecayType::PROTON},
                {8, data::DecayType::BETA_MINUS},
                {9, data::DecayType::GAMMA},
                {10, data::DecayType::UNKNOWN}
            };
        }

        std::vector<int> expand_rtypes(double rtyp){
            // The RTYP is a number with a decay type in each digit after the point,
            // i.e. 1.5 is beta minus followed by neutron emission.
            // We assume that at most we can have 7 subsequent decays, hence the 1e6 factor.
            // Since this is stored in the ENDF file, with limited precision, it should hold
            constexpr int _rtyp_factor = 1'000'000;
            const int initial_rtype = static_cast<int>(std::floor(rtyp));

            // if we are zero first then we are gamma
            if(initial_rtype == 0){
                return std::vector<int>{0};
            }

            // if the initial rtype is not valid
            // then return an empty vector
            // regardless of what else comes next
            if(RTYP_DECAY_TYPES.count(initial_rtype) == 0){
                return std::vector<int>();
            }

            // all other cases we process the subsequent values
            const int rtyp_as_int = static_cast<int>(rtyp*_rtyp_factor);
            const int expanded_rtype = rtyp_as_int - (initial_rtype*_rtyp_factor);
            const std::list<int> rtypes = util::get_digits(expanded_rtype);
            // we also need to remove trailing zeros,
            // as this does not mean gamma emission
            // it is the end
            std::vector<int> reaction_types{initial_rtype};
            for(int v: rtypes){
                if((v == 0) || (RTYP_DECAY_TYPES.count(v) == 0)){
                    break;
                }
                reaction_types.emplace_back(v);
            }
            return reaction_types;
        }

        std::vector<data::DecayType> decay_types(double rtyp){
            const std::vector<int> rtypes = expand_rtypes(rtyp);
            if(rtypes.empty()){
                return {data::DecayType::UNKNOWN};
            }
            std::vector<data::DecayType> types;
            for(const int r: rtypes){
                types.emplace_back(RTYP_DECAY_TYPES.at(r));
            }
            return types;
        }

        namespace {

            constexpr int file_number = 8;
            constexpr int mt_number = 457;

            using DecaySection = njoy::ENDFtk::section::Type<file_number, mt_number>;

            int _get_zai_from_section(const DecaySection& section){
                const int za = section.ZA();
                // ENDFtk gives us the isomeric state as an unsigned int
                const int i = static_cast<int>(section.LISO());
                return za*10 + i;
            }

            data::DecayNuclide _read_nuclide(const DecaySection& section){
                data::DecayNuclide nuclide;
                const double half_life = section.halfLife()[0];
                // a stable nuclide (or one with no half-life) keeps the infinite half-life, with no modes
                if(section.isStable() || (half_life <= 0.)){
                    return nuclide;
                }
                nuclide.half_life = half_life;
                for(const auto& decay_mode: section.decayModes().decayModes()){
                    data::DecayMode mode;
                    mode.types = decay_types(decay_mode.RTYP());
                    mode.branching_ratio = decay_mode.branchingRatio()[0];
                    mode.final_state = static_cast<int>(std::floor(decay_mode.finalIsomericState()));
                    nuclide.modes.push_back(mode);
                }
                const auto& energies = section.averageDecayEnergies();
                nuclide.light_particle = energies.ELP()[0];
                nuclide.electromagnetic = energies.EEM()[0];
                nuclide.heavy_particle = energies.EHP()[0];
                return nuclide;
            }

            void _read_material(const njoy::ENDFtk::tree::Material& material, data::DecayData& decay_data){
                if(!material.hasMF(file_number)){
                    return;
                }
                njoy::ENDFtk::tree::File file = material.file(file_number);
                if(!file.hasMT(mt_number)){
                    return;
                }
                const auto section = file.MT(mt_number).parse<file_number, mt_number>();
                // if the same nuclide comes again, the last one is used
                decay_data[_get_zai_from_section(section)] = _read_nuclide(section);
            }
        }

        data::DecayData read_decay_data_from_tape(const njoy::ENDFtk::tree::Tape& tape){
            data::DecayData decay_data;
            // loop over all materials in the file. One MAT number can come more than once,
            // i.e. at different temperatures, so loop over each instance too.
            for(auto mat_number: tape.materialNumbers()){
                for(auto material: tape.material(mat_number)){
                    _read_material(material, decay_data);
                }
            }
            return decay_data;
        }

        data::DecayData read_decay_data_from_file(const std::string& filename){
            return read_decay_data_from_tape(njoy::ENDFtk::tree::fromFile(filename));
        }

    }
}
