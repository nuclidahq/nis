#ifndef NIS_TOOLS_NIS_FALLBACK_HPP
#define NIS_TOOLS_NIS_FALLBACK_HPP

#include <ostream>
#include <stdexcept>
#include <string>

// The fallback of the nis program for a deck with no uncertainty section. In a header, so that a test can check it.

namespace nis {
    namespace tools {

        // Runs run() and gives true. With no uncertainty section (given is false) the method is linear, and a deck that
        // worked before the uncertainty was added must still work: so an error in the data (std::invalid_argument)
        // writes a warning and gives false, and the program then gives the values only. All the other errors (i.e. a
        // bug, or no memory), and all the errors with a section, are thrown again.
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

    }
}

#endif // NIS_TOOLS_NIS_FALLBACK_HPP
