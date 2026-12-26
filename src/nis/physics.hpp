#ifndef PHYSICS_HPP
#define PHYSICS_HPP

#include <cmath>


namespace nis{
    namespace physics {

        // ln(2) to full IEEE-754 double precision
        constexpr double LN_2 = 0.693147180559945309417232121458176568;

        // exact, from the 2019 SI definition of the elementary charge
        constexpr double EV_TO_J = 1.602176634e-19;

        inline double compute_decay_const(double half_life){
            return LN_2/half_life;
        }

    }
}

#endif //PHYSICS_HPP