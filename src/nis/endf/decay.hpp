#ifndef ENDF_DECAY_HPP
#define ENDF_DECAY_HPP

#include <string>
#include <vector>

#include <ENDFtk.hpp>

#include "nis/data/decay.hpp"

// Reads the decay data from ENDF (MF=8 MT=457) into data::DecayData.
// The matrix and the decay energies are made from data::DecayData, see nis/data/decay.hpp.

namespace nis {
    namespace endf {

        // The ENDF decay type (RTYP) numbers: 0 gamma, 1 beta-, 2 beta+ (and EC), 3 IT, 4 alpha, 5 neutron,
        // 6 spontaneous fission, 7 proton, 8 beta- (other), 9 gamma (other), 10 unknown.
        // An RTYP can be more than one decay, one after the other: 1.5 is beta- then neutron emission.
        // Gives the numbers, i.e. {1, 5} for 1.5, or none if the first number is not a decay type.
        std::vector<int> expand_rtypes(double rtyp);

        // the decay types of an RTYP, i.e. {BETA_MINUS, NEUTRON} for 1.5. Not a decay type is UNKNOWN.
        std::vector<data::DecayType> decay_types(double rtyp);

        // all the nuclides of the tape, also the stable ones and the ones not in ZAI_MAP
        data::DecayData read_decay_data_from_tape(const njoy::ENDFtk::tree::Tape& tape);
        data::DecayData read_decay_data_from_file(const std::string& filename);

    }
}

#endif //ENDF_DECAY_HPP
