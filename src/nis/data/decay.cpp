#include "nis/nuclides.hpp"
#include "nis/zai.hpp"

#include "nis/data/decay.hpp"


namespace nis {
    namespace data {

        DecayProductT decay_products(int parent_zai, const std::vector<DecayType>& types, int final_state){
            // no types is an unknown decay
            if(types.empty()){
                return DecayProductT(SINK_ZAI, {});
            }
            int primary_zai = parent_zai;
            std::vector<int> secondaries;
            for(const auto type: types){
                const DecayProductT products = std::visit([primary_zai](const auto& computer){
                    return computer.get_products(primary_zai);
                }, DECAY_MAP.at(type));
                primary_zai = std::get<0>(products);
                for(const auto secondary: std::get<1>(products)){
                    secondaries.emplace_back(secondary);
                }
                // the sink, no more decays; the secondaries before it are kept
                if(primary_zai == SINK_ZAI){
                    return DecayProductT(SINK_ZAI, secondaries);
                }
            }
            // finally set the isomeric state of the primary
            const zai::triple primary_triple = zai::decompose(primary_zai);
            primary_zai = zai::make(std::get<0>(primary_triple), std::get<1>(primary_triple), final_state);
            return DecayProductT(primary_zai, secondaries);
        }

        namespace {

            bool _is_spontaneous_fission(const DecayMode& mode){
                return !mode.types.empty() && (mode.types.front() == DecayType::SPONTANEOUS_FISSION);
            }

            // the products of the mode, with the primary as the last element
            std::vector<int> _daughters(int zai, const DecayMode& mode){
                const auto products = decay_products(zai, mode.types, mode.final_state);
                std::vector<int> daughters = std::get<1>(products);
                daughters.emplace_back(std::get<0>(products));
                return daughters;
            }

            // the index of the ZAI in the matrix, or the sink if we don't track it
            int _index(int zai){
                return ZAI_MAP.count(zai) == 1 ? ZAI_MAP.at(zai) : SINK_INDEX;
            }

            void _add_nuclide(int zai, const DecayNuclide& nuclide, Eigen::SparseMatrix<double>& decay_mat,
                              const FissionYieldData* sf_yields){
                if((ZAI_MAP.count(zai) == 0) || nuclide.is_stable()){
                    return;
                }
                const int za_index = ZAI_MAP.at(zai);
                const double decay_const = nuclide.decay_constant();

                // the diagonal is the rate lost from the parent
                decay_mat.coeffRef(za_index, za_index) -= decay_const;

                // the outgoing rate of each decay mode
                for(const auto& mode: nuclide.modes){
                    const double br = mode.branching_ratio;
                    if((sf_yields != nullptr) && (sf_yields->count(zai) == 1) && _is_spontaneous_fission(mode)){
                        // the yields at the first (lowest) energy, a spontaneous fission file has only one
                        const FissionYields& yields = sf_yields->at(zai);
                        for(const auto& [product, y]: yields_at_energy(yields, yields.energies.front())){
                            // if we don't track this isomer, the atoms go to the ground state
                            const int tracked = ZAI_MAP.count(product) == 1 ? product : (product/10)*10;
                            decay_mat.coeffRef(za_index, _index(tracked)) += br*decay_const*y;
                        }
                        continue;
                    }
                    for(const auto daughter_zai: _daughters(zai, mode)){
                        // the sink is the last row
                        decay_mat.coeffRef(za_index, _index(daughter_zai)) += br*decay_const;
                    }
                }
            }
        }

        Eigen::SparseMatrix<double> construct_decay_matrix(const DecayData& decay_data,
                                                           const FissionYieldData* sf_yields){
            // ZAI_SIZE includes the sink
            Eigen::SparseMatrix<double> decay_mat(ZAI_SIZE, ZAI_SIZE);
            for(const auto& [zai, nuclide]: decay_data){
                _add_nuclide(zai, nuclide, decay_mat, sf_yields);
            }
            decay_mat.makeCompressed();
            return decay_mat;
        }

        core::DecayEnergyData<double> construct_decay_energy_data(const DecayData& decay_data){
            core::DecayEnergyData<double> energy_data;
            for(const auto& [zai, nuclide]: decay_data){
                // same rule as the decay matrix, so both use the same nuclides
                if((ZAI_MAP.count(zai) == 0) || nuclide.is_stable()){
                    continue;
                }
                const int za_index = ZAI_MAP.at(zai);
                energy_data.decay_constants(za_index) = nuclide.decay_constant();
                energy_data.light_particle(za_index) = nuclide.light_particle;
                energy_data.electromagnetic(za_index) = nuclide.electromagnetic;
                energy_data.heavy_particle(za_index) = nuclide.heavy_particle;
            }
            return energy_data;
        }

    }
}
