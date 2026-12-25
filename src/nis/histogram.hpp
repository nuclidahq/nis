#ifndef HISTOGRAM_HPP
#define HISTOGRAM_HPP

#include <algorithm>
#include <cmath>
#include <functional>
#include <stdexcept>
#include <string>


namespace nis {
    namespace core {

        // TODO: associate a unit with the energies and values
        // we could use a library for units, but not willing to adopt another dependency
        // boost::units - too heavy
        // mp-units - is nice and modern but c++20 only
        // nholthaus/units - could work maybe
        // aurora-opensource/au - looks good but not very popular and still early days
        template <template <typename> class Container, typename xT=double, typename yT=double>
        struct Histogram{
            explicit Histogram(const Container<xT>& x, const Container<yT>& y) : _x(x), _y(y) {
                // an exception and not an assert: the data comes from the user, and an assert stops the python process
                if((_x.size() < 2) || (_x.size() != _y.size() + 1)){
                    throw std::invalid_argument("A spectrum needs at least 2 energies (group bounds), and one more energy than values. It has " +
                                                std::to_string(_x.size()) + " energies and " + std::to_string(_y.size()) + " values.\n");
                }
            }

            Container<xT> xcopy() const { return _x;};
            Container<yT> ycopy() const { return _y;};

            const Container<xT>& x() const { return _x;};
            const Container<yT>& y() const { return _y;};

            private:
                Container<xT> _x;
                Container<yT> _y;
        };

    }
}

#endif //HISTOGRAM_HPP