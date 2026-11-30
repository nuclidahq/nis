#ifndef DATA_DECAY_PRODUCTS_HPP
#define DATA_DECAY_PRODUCTS_HPP

#include <tuple>
#include <variant>
#include <vector>

#include "nis/zai.hpp"


namespace nis {
    namespace data {

        // a primary of SINK_ZAI means the parent goes to the sink
        constexpr int SINK_ZAI = -1;

        // (primary, {secondaries})
        using DecayProductT = std::tuple<int, std::vector<int>>;

        struct GammaRayReactionProducts{

            DecayProductT get_products(int parent_zai) const{
                return DecayProductT(parent_zai, {});
            };

        };

        struct BetaMinusDecayReactionProducts{

            DecayProductT get_products(int parent_zai) const{
                const zai::triple parent_triple = zai::decompose(parent_zai);
                // Z increases by one, as a neutron goes to a proton
                // thus A remains the same.
                // i.e. C14 (60140) -> N14 (70140) + e- + mu_e
                const int daughter_zai = zai::make(std::get<0>(parent_triple)+1,
                                                   std::get<1>(parent_triple),
                                                   std::get<2>(parent_triple));
                // we don't care about the electron or neutrino
                return DecayProductT(daughter_zai, {});
            };
        };

        struct BetaPlusDecayReactionProducts{

            DecayProductT get_products(int parent_zai) const{
                const zai::triple parent_triple = zai::decompose(parent_zai);
                // Z decreases by one, as a proton goes to a neutron
                // thus A remains the same.
                // i.e. A26 (130260) + e- -> Mg26 (120260) + mu_e
                const int daughter_zai = zai::make(std::get<0>(parent_triple)-1,
                                                   std::get<1>(parent_triple),
                                                   std::get<2>(parent_triple));
                // we don't care about the electron or neutrino
                return DecayProductT(daughter_zai, {});
            };
        };

        struct ITDecayReactionProducts{

            DecayProductT get_products(int parent_zai) const{
                const zai::triple parent_triple = zai::decompose(parent_zai);
                // TODO: need to deal with isometric state
                const int daughter_zai = zai::make(std::get<0>(parent_triple),
                                                   std::get<1>(parent_triple),
                                                   std::get<2>(parent_triple));
                return DecayProductT(daughter_zai, {});
            };
        };

        struct AlphaDecayReactionProducts{

            DecayProductT get_products(int parent_zai) const{
                const zai::triple parent_triple = zai::decompose(parent_zai);
                const int daughter_zai = zai::make(std::get<0>(parent_triple)-2,
                                                   std::get<1>(parent_triple)-4,
                                                   std::get<2>(parent_triple));
                return DecayProductT(daughter_zai, {zai::ALPHA});
            };
        };

        struct NeutronEmissionDecayReactionProducts{

            DecayProductT get_products(int parent_zai) const{
                const zai::triple parent_triple = zai::decompose(parent_zai);
                const int daughter_zai = zai::make(std::get<0>(parent_triple),
                                                   std::get<1>(parent_triple)-1,
                                                   std::get<2>(parent_triple));
                return DecayProductT(daughter_zai, {});
            };
        };

        // the fission products come from the fission yields (see construct_decay_matrix), so here it is the sink
        struct SFDecayReactionProducts{

            DecayProductT get_products(int parent_zai) const{
                // const zai::triple parent_triple = zai::decompose(parent_zai);
                // todo: ....
                return DecayProductT(SINK_ZAI, {});
            };
        };

        // the proton is a nucleon, so the daughter has one less in Z and in A, and the proton is an H1 atom
        struct ProtonEmissionDecayReactionProducts{

            DecayProductT get_products(int parent_zai) const{
                const zai::triple parent_triple = zai::decompose(parent_zai);
                const int daughter_zai = zai::make(std::get<0>(parent_triple)-1,
                                                   std::get<1>(parent_triple)-1,
                                                   std::get<2>(parent_triple));
                return DecayProductT(daughter_zai, {zai::PROTON});
            };
        };

        struct ToSinkDecayReactionProducts{

            DecayProductT get_products([[maybe_unused]] int parent_zai) const{
                // const zai::triple parent_triple = zai::decompose(parent_zai);
                return DecayProductT(SINK_ZAI, {});
            };
        };

        using DecayProductComputer = std::variant<GammaRayReactionProducts,
                                                  BetaMinusDecayReactionProducts,
                                                  BetaPlusDecayReactionProducts,
                                                  ITDecayReactionProducts,
                                                  AlphaDecayReactionProducts,
                                                  NeutronEmissionDecayReactionProducts,
                                                  SFDecayReactionProducts,
                                                  ProtonEmissionDecayReactionProducts,
                                                  ToSinkDecayReactionProducts>;

    }
}

#endif //DATA_DECAY_PRODUCTS_HPP