#ifndef ENDF_REACTION_HPP
#define ENDF_REACTION_HPP

#include <map>
#include <set>
#include <string>
#include <utility>

#include <ENDFtk.hpp>

#include "nis/data/reaction.hpp"

// Reads the cross sections from ENDF (MF=3 and MF=10) into data::ReactionData.
// The reaction matrix is made from data::ReactionData, see nis/data/reaction.hpp.

namespace nis {
    namespace endf {

        // the inelastic levels (MF=3 MT=51-91)
        constexpr int FIRST_LEVEL_MT = 51;
        constexpr int LAST_LEVEL_MT = 91;

        // An inelastic level can break up, e.g. Li7 + n -> n + Li7* -> n + t + alpha. In ENDF-6 the LR flag of the
        // level (MF=3) gives the MT of the reaction with the same products, e.g. LR=33 (n,nt).
        // Returns LR if it is a reaction of data::REACTION_MAP, else 0 (LR=0: the level does not break up).
        int breakup_reaction_mt(int lr);

        // The level number (LFS) in MF=10 is the excited level of the product, not the isomer number.
        // So for each product ZA we sort the levels in MF=10 of the material (but not MT=5,
        // where JEFF-4 and TENDL give the isomer number as the LFS):
        // LFS=0 is the ground state, the next level is the 1st isomer, and so on.
        // key is (product ZA, LFS), value is the isomeric state.
        std::map<std::pair<int, int>, int> isomer_states_from_levels(const std::map<int, std::set<int>>& levels);

        data::ReactionData read_reaction_data_from_tape(const njoy::ENDFtk::tree::Tape& tape);
        // reads the file one material at a time, so the whole tape is never in memory
        data::ReactionData read_reaction_data_from_file(const std::string& filename);
    }
}

#endif // ENDF_REACTION_HPP
