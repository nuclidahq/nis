#ifndef NIS_TOOLS_NIS_FALLBACK_HPP
#define NIS_TOOLS_NIS_FALLBACK_HPP

#include <ostream>
#include <stdexcept>
#include <string>

#include "nis/model.hpp"

// The fallback of the nis program for a deck with no uncertainty section. In a header, so that a test can check it.

namespace nis {
    namespace tools {

        // Runs run() and gives true. With no uncertainty section (given is false) the method is linear, and a deck that
        // worked before the uncertainty was added must still work: so an error in the data (std::invalid_argument)
        // writes a warning and gives false, and the program then gives the values only. All the other errors (i.e. a
        // bug, or no memory), and all the errors with a section, are thrown again. The propagation checks each nuclide
        // before a lookup (i.e. ZAI_MAP.at), so a std::out_of_range is a bug, not an error in the data.
        template<typename F>
        bool run_with_fallback(bool given, const F& run, std::ostream& warnings){
            try{
                run();
                return true;
            }
            catch(const std::invalid_argument& ex){
                if(given){
                    throw;
                }
                std::string message = ex.what();
                while(!message.empty() && (message.back() == '\n')){
                    message.pop_back();
                }
                warnings << "warning: no uncertainty, because of an error in the data: " << message
                         << "\nwarning: the results are the values only (add an uncertainty section with method none "
                            "to not see this warning)\n";
                return false;
            }
        }

        // The uncertainty run of the nis program: false (and run is not called) for method none, else as
        // run_with_fallback with the given flag of the input, so the values only follow when it gives false.
        template<typename T, typename F>
        bool uncertainty_with_fallback(const core::UncertaintyInput<T>& input, const F& run, std::ostream& warnings){
            if(input.method == "none"){
                return false;
            }
            return run_with_fallback(input.given, run, warnings);
        }

    }
}

#endif // NIS_TOOLS_NIS_FALLBACK_HPP
