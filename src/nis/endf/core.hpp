#ifndef ENDF_CORE_HPP
#define ENDF_CORE_HPP

#include <ENDFtk.hpp>

#include <Eigen/Core>

#include <istream>
#include <string>

namespace nis {
    namespace endf {

        int get_parent_zai(const njoy::ENDFtk::tree::Material& material);

        // Reads an ENDF file with ENDFtk. ENDFtk stops at the end line of the tape (TEND, MAT=-1), so it does not see
        // the nuclides after it, for example in ENDF files joined with "cat". Here, such a file is an error.
        njoy::ENDFtk::tree::Tape read_tape_from_file(const std::string& filename);

        // The same check, for a stream that is just after the end line of the tape: throws if more nuclides follow.
        void check_end_of_tape(std::istream& in, const std::string& filename);

    }
}

#endif //ENDF_CORE_HPP