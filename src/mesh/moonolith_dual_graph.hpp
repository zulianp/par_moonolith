#ifndef MOONOLITH_DUAL_GRAPH_HPP
#define MOONOLITH_DUAL_GRAPH_HPP

#include "par_moonolith_config.hpp"
#include "moonolith_expanding_array.hpp"
#include "moonolith_polygon.hpp"
#include "moonolith_geo_algebra.hpp"

#include <vector>

namespace moonolith {
	
	template<typename T, Integer Dim>
	class DualGraph {
	public:
		using Vector = moonolith::Vector<T, Dim>;

		
		bool sides_are_colplanar(
			const Polygon<T, Dim> &poly1,
			const Integer side_num_1,
			const Polygon<T, Dim> &poly2,
			const Integer side_num_2,
			const T tol
		)
		{
			auto i1p1 = (side_num_1 + 1) == poly1.size() ? 0 : side_num_1 + 1;
			auto i2p1 = (side_num_2 + 1) == poly2.size() ? 0 : side_num_2 + 1;

			const auto &p1 = poly1[side_num_1];
			const auto &p2 = poly1[i1p1];
			const auto &q1 = poly2[side_num_2];
			const auto &q2 = poly2[i2p1];


			u = p2 - p1;
			v = q2 - q1;

			u /= length(u);
			v /= length(v);

			auto cos_angle = dot(u, v);

			if(!approxeq(std::abs(cos_angle), 1., tol)) {
				return false;
			}

			w = q1 - p1;
			auto len_w = length(w);

			if(len_w == 0.) {
				return true;
			}

			w /= len_w;

			cos_angle = dot(u, w);

			if(!approxeq(std::abs(cos_angle), 1., tol)) {
				return false;
			}

			return true;
		}

		// bool add_if_adj(
		// 	const Integer poly_idx_1,
		// 	const Polygon<T, Dim> &poly1,
		// 	const Integer poly_idx_2,
		// 	const Polygon<T, Dim> &poly2)
		// {
		// 	std::size_t n1 = poly1.size();
		// 	std::size_t n2 = poly2.size();

		// 	for(std::size_t i = 0; i < n1; ++i) {
		// 		auto ip1 = (i + 1) == n1 ? 0 : i + 1;

		// 		const auto &p1 = poly1[i];
		// 		const auto &p2 = poly1[ip1];

		// 		for(std::size_t j = 0; j < n2; ++j) {
		// 			auto jp1 = (j + 1) == n2 ? 0 : j + 1;

		// 			const auto &q1 = poly2[j];
		// 			const auto &q2 = poly2[jp1];

		// 			const T l11 = length(p1 - q1);
					
		// 			if(approxeq(l11, 0., 1e-16)) {
		// 				const T l22 = length(p2 - q2);

		// 				if(approxeq(l22, 0., 1e-16)) {
		// 					add_adj(poly_idx_1, poly_idx_2);
		// 					add_adj(poly_idx_2, poly_idx_1);
		// 					return true;
		// 				}

		// 			} else {
		// 				const T l12 = length(p1 - q2);

		// 				if(approxeq(l12, 0., 1e-16)) {
		// 					const T l21 = length(p2 - q1);

		// 					if(approxeq(l21, 0., 1e-16)) {
		// 						add_adj(poly_idx_1, poly_idx_2);
		// 						add_adj(poly_idx_2, poly_idx_1);
		// 						return true;
		// 					}

		// 				}
		// 			}
		// 		}
		// 	}

		// 	return false;
		// }

		void add_adj(const Integer id1, const Integer id2) 
		{
			if(id1 >= dual_graph_.size()) {
				dual_graph_.resize(id1 + 1);
			}

			dual_graph_[id1].push_back(id2);
		}

		void clear()
		{
			for(auto &d : dual_graph_) {
				d.clear();
			}

			dual_graph_.clear();
		}



	private:
		Storage<Storage<Integer>> dual_graph_;
		Vector u, v, n, w;

	};
}

#endif //MOONOLITH_DUAL_GRAPH_HPP
