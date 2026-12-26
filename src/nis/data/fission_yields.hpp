#ifndef DATA_FISSION_YIELDS_HPP
#define DATA_FISSION_YIELDS_HPP

#include <cmath>
#include <map>
#include <vector>

// The fission yields, with no dependency on the file format.
// You can read them from ENDF (nis/endf/fission_yields.hpp), or make and change them by hand.

namespace nis {
    namespace data {

        // the yields of one fissile nuclide, a set of yields at each incident neutron energy
        struct FissionYields {
            int parent_zai = 0;
            // incident neutron energies in eV, in order. A spontaneous fission file has one set, at 0 eV.
            std::vector<double> energies;
            // one set for each energy: product ZAI -> independent yield (products per fission)
            std::vector<std::map<int, double>> yields;
            // the standard deviation of each yield (absolute), the same layout as yields.
            // Empty, or a product that is not there, is no uncertainty.
            std::vector<std::map<int, double>> uncertainties;
        };

        // by parent ZAI
        using FissionYieldData = std::map<int, FissionYields>;

        // The weight of each yield energy for a fission at this energy: linear interpolation in energy
        // between the 2 energies around it, and the nearest set outside the energies.
        std::vector<double> energy_weights(const std::vector<double>& energies, double energy);

        // the middle of the group from low to high (eV) in lethargy, or in energy for a group from 0
        inline double group_mid_energy(double low, double high){
            return (low > 0.0) ? std::sqrt(low*high) : 0.5*high;
        }

        // the yields for a fission at this energy
        std::map<int, double> yields_at_energy(const FissionYields& yields, double energy);

        // The weight of each yield energy for fissions spread over energy groups (see weighted_yields):
        // the weighted yields are the sum over the energies of weight times yields.
        std::vector<double> group_energy_weights(const FissionYields& yields,
                                                 const std::vector<double>& bounds,
                                                 const std::vector<double>& group_rates);

        // The yields for fissions spread over energy groups: group_rates[g] is the fission rate in the group
        // from bounds[g] to bounds[g+1] (eV). Each group uses the yields at its mid energy (in lethargy),
        // and the groups are weighted by their fission rate. With no fissions, the yields at the first energy.
        std::map<int, double> weighted_yields(const FissionYields& yields,
                                              const std::vector<double>& bounds,
                                              const std::vector<double>& group_rates);
    }
}

#endif // DATA_FISSION_YIELDS_HPP
