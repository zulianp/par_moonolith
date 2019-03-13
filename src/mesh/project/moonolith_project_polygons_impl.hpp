#ifndef MOONOLITH_PROJECT_POLYGONS_IMPL_HPP
#define MOONOLITH_PROJECT_POLYGONS_IMPL_HPP

#include "moonolith_project_polygons.hpp"
#include "moonolith_profiler.hpp"
#include "moonolith_project_points.hpp"

namespace moonolith {

	template<typename T>
	bool Project3<T>::project_intersect_and_map_quadrature(
		const Polygon3 &poly1,
		const Polygon3 &poly2,
		const Plane3 &plane,
		//ref-quad-rule
		const Storage<Vector2> &q_points,
		const Storage<T> &q_weights,
		const T weight,
		Storage<Vector3>  &composite_q_points,
		Storage<T>        &composite_q_weights
	)
	{
		np1 = plane.n;
		np1.z += 1.;
		auto len = length(np1);
		np1 /= len;

		trafo.init(np1);

		project_points(trafo, plane.p, poly1.points, projected_1.points);
		project_points(trafo, plane.p, poly2.points, projected_2.points);

		const auto n_points_1 = poly1.points.size();
		const auto n_points_2 = poly2.points.size();

		result_2d.clear();

		if(!isect_polygons.apply(projected_1, projected_2, result_2d)) {
			return false;
		}

		const auto n_islands = result_2d.size();
		triangulations.resize(n_islands);

		for(std::size_t k = 0; k < n_islands; ++k) {
			triangulate_poly.apply(result_2d[k], triangulations[k]);
		}

		composite_q_points_2d.clear();
		
		map_quadrature_rule(
			q_points,
			q_weights,
			weight,
			result_2d,
			triangulations,
			composite_q_points_2d,
			composite_q_weights
		);

		auto n_qps = composite_q_points_2d.size();
		unproject_points(trafo, plane.p, composite_q_points_2d, composite_q_points);
		return true;
	}

	template<typename T>
	void Project3<T>::map_quadrature_rule(
		const Storage<Vector2> &q_points,
		const Storage<T> &q_weights,
		const T weight,
		const Storage<Polygon2> &domain_of_integration,
		const Storage<Storage<int>> &triangulations,
		Storage<Vector2>  &composite_q_points,
		Storage<T>  &composite_q_weights
	)
	{
		std::size_t n_qps_rule = q_points.size();
		std::size_t n_qps = 0;
		std::size_t n_islands = domain_of_integration.size();

		for(std::size_t k = 0; k < n_islands; ++k) {
			n_qps += triangulations[k].size()/3 * n_qps_rule;
		}

		composite_q_points.resize(n_qps);
		composite_q_weights.resize(n_qps);

		triangle.points.resize(3);
		triangle.points[0] = { 0., 0.};

		std::size_t qp = 0;
		for(std::size_t k = 0; k < n_islands; ++k) {
			const auto &tri = triangulations[k];
			const auto &points = domain_of_integration[k].points;

			const auto n_triangles = tri.size()/3;

			for(std::size_t i = 0; i < n_triangles; ++i) {
				const auto i3 = i * 3;
				const auto &o = points[tri[i3]];
				
				u = points[tri[i3 + 1]] - o;
				v = points[tri[i3 + 2]] - o;

				triangle.points[1] = u;
				triangle.points[2] = v;

				auto scale = triangle.area() * weight;
				assert(scale > 0.);

				for(std::size_t j = 0; j < n_qps_rule; ++j) {
					composite_q_points[qp] = o;
					composite_q_points[qp] += q_points[j].x * u;
					composite_q_points[qp] += q_points[j].y * v;

					composite_q_weights[qp] = q_weights[j] * scale;
					++qp;
				}
			}
		}
	}
	
}

#endif //MOONOLITH_PROJECT_POLYGONS_IMPL_HPP
