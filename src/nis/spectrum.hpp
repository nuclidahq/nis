#ifndef SPECTRUM_HPP
#define SPECTRUM_HPP

#include <algorithm>
#include <cmath>
#include <functional>
#include <stdexcept>
#include <vector>

#include "nis/histogram.hpp"


namespace nis {
    namespace core {

        template<typename T=double>
        struct Edge{
            explicit Edge(T lower, T upper) : _lower(lower), _upper(upper) {
                // written so that nan is an error too
                if(!(lower <= upper)){
                    throw std::invalid_argument("The energies of a spectrum or a cross section must go up.\n");
                }
            }

            bool operator==(const Edge& rhs) const {
                return (_lower == rhs.lower()) && (_upper == rhs.upper());
            };

            T width() const {
                return _upper - _lower;
            };

            T log_ratio() const {
                if(_lower <= 0){
                    return 1;
                }
                return std::log(_upper/_lower);
            }

            T lower() const { return _lower;};
            T upper() const { return _upper;};

            private:
                T _lower;
                T _upper;
        };

        // The overlap of two edges, and the overlap edge. Two edges that only touch
        // (or an edge of zero width) have no overlap. With no overlap, the edge is the gap
        // between the two edges (upper of the first, lower of the second).
        template <typename T>
        std::tuple<bool, Edge<T>> get_overlap(const Edge<T>& edge1, const Edge<T>& edge2){
            const T lo = std::max(edge1.lower(), edge2.lower());
            const T hi = std::min(edge1.upper(), edge2.upper());
            if(lo < hi){
                return std::make_tuple(true, Edge<T>(lo, hi));
            }
            return std::make_tuple(false, Edge<T>(hi, lo));
        }

        template<typename T=double>
        std::vector<Edge<T>> _get_edges_from_bounds(const std::vector<T>& bounds){
            std::vector<Edge<T>> edges;
            edges.reserve(bounds.size()-1);
            for(unsigned int i=0;i<bounds.size()-1;++i){
                edges.emplace_back(Edge(bounds[i], bounds[i+1]));
            }
            return edges;
        }

        template<typename T=double>
        using ConvertFuncT = std::function<T(const Edge<T>& input_edge, T input_value, const Edge<T>& overlapping_edge)>;

        template<typename T=double>
        std::tuple<T, unsigned int> _compute_overlap(const std::vector<Edge<T>>& input_edges,
                                                     const std::vector<T>& input_values,
                                                     const Edge<T>& oedge,
                                                     ConvertFuncT<T>& cfunc,
                                                     unsigned int last_overlap_index=0){
            T output_value = 0;
            bool prev_has_overlap = false;
            int new_last_index = last_overlap_index;
            for(unsigned int i=last_overlap_index; i<input_edges.size();++i){
                std::tuple<bool, Edge<T>> overlap = get_overlap(input_edges[i], oedge);
                bool has_overlap = std::get<0>(overlap);
                const auto overlap_edge = std::get<1>(overlap);
                if(has_overlap){
                    new_last_index = i;
                    output_value += cfunc(input_edges[i],
                                          input_values[i],
                                          overlap_edge);
                }

                if(!has_overlap && prev_has_overlap){
                    break;
                }

                prev_has_overlap = has_overlap;
            }

            return std::make_pair(output_value, new_last_index);
        }

        template<typename T=double>
        using Spectrum = Histogram<std::vector, T, T>;

        template<typename T=double>
        Spectrum<T> _convert_imp(const Spectrum<T>& in_spectrum,
                                 const std::vector<T>& output_bounds,
                                 ConvertFuncT<T>& cfunc){
            /*
            Returns the output_values depending on the cfunc.

            output_bounds is a list of energies, units are irrelevant,
            as long as it matches the units of the input_bounds.

            Throws std::invalid_argument if there are fewer than 2 output bounds,
            or if the input or output bounds are not in ascending energy.
            */
            if(output_bounds.size() < 2){
                throw std::invalid_argument("At least 2 energies (group bounds) are needed.\n");
            }

            const auto input_edges = _get_edges_from_bounds<T>(in_spectrum.x());
            const auto output_edges = _get_edges_from_bounds<T>(output_bounds);

            unsigned int last_index = 0;
            std::vector<T> output_values;
            output_values.reserve(output_edges.size());
            for(auto& edge: output_edges){
                std::tuple<T, unsigned int> x = _compute_overlap(input_edges, in_spectrum.y(), edge, cfunc, last_index);
                last_index = std::get<1>(x);
                output_values.emplace_back(std::get<0>(x));
            }

            return Spectrum<T>(output_bounds, std::move(output_values));
        }

        template<typename T=double>
        Spectrum<T> convert_by_energy(const Spectrum<T>& in_spectrum,
                                      const std::vector<T>& output_bounds){
            ConvertFuncT<T> cfunc = [](const Edge<T>& input_edge, T input_value, const Edge<T>& overlapping_edge){
                return overlapping_edge.width()*input_value/input_edge.width();
            };
            return _convert_imp(in_spectrum, output_bounds, cfunc);
        }

        template<typename T=double>
        Spectrum<T> convert_by_lethargy(const Spectrum<T>& in_spectrum,
                                        const std::vector<T>& output_bounds){
            ConvertFuncT<T> cfunc = [](const Edge<T>& input_edge, T input_value, const Edge<T>& overlapping_edge){
                // a bin starting at 0 (or below) has no lethargy width,
                // so we split it by energy instead, to keep the total flux
                if(input_edge.lower() <= 0){
                    return overlapping_edge.width()*input_value/input_edge.width();
                }
                return overlapping_edge.log_ratio()*input_value/input_edge.log_ratio();
            };
            return _convert_imp(in_spectrum, output_bounds, cfunc);
        }

    }
}

#endif // SPECTRUM_HPP