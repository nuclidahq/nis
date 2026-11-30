#ifndef IO_REACTION_CACHE_HPP
#define IO_REACTION_CACHE_HPP

#include <string>

#include "nis/data/reaction.hpp"

namespace nis {
    namespace io {

        // A binary copy of the reaction data, so we do not parse the ENDF tape (~1 GB) each run.
        // Each energy grid is written once, and each cross section only from its first to its
        // last non-zero value. The numbers are in the byte order of the machine that wrote it.
        void write_reaction_cache(const data::ReactionData& reaction_data, const std::string& filename);
        data::ReactionData read_reaction_cache(const std::string& filename);

        // true if the file starts with the cache header
        bool is_reaction_cache(const std::string& filename);

        // reads a cache or an ENDF tape (see nis/endf/reaction.hpp), from what the file is
        data::ReactionData read_reaction_data(const std::string& filename);
    }
}

#endif // IO_REACTION_CACHE_HPP
