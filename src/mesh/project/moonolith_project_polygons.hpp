#ifndef MOONOLITH_PROJECT_POLYGONS_HPP
#define MOONOLITH_PROJECT_POLYGONS_HPP

#include "moonolith_plane.hpp"
#include "moonolith_polygon.hpp"
#include "moonolith_householder.hpp"
#include "moonolith_intersect_polygons.hpp"
#include "moonolith_triangulate.hpp"

namespace moonolith {

	template<typename T, int Dim, int SubDim>
	inline static void project_points(
		const HouseholderTransformation<T, Dim> &trafo,
		const Vector<T, Dim> &translation,
		const Storage<Vector<T, Dim>> &in,
		Storage<Vector<T, SubDim>> &out)
	{
		auto n_points = in.size();
		out.resize(n_points);

		Vector<T, Dim> temp;
		for(std::size_t i = 0; i < n_points; ++i) {
			temp = in[i] - translation;
			trafo.apply(temp, out[i]);
		}
	}

	template<typename T, int Dim, int SubDim>
	inline static void unproject_points(
		const HouseholderTransformation<T, Dim> &trafo,
		const Vector<T, Dim> &translation,
		const Storage<Vector<T, SubDim>> &in,
		Storage<Vector<T, Dim>> &out)
	{
		auto n_points = in.size();
		out.resize(n_points);

		for(std::size_t i = 0; i < n_points; ++i) {
			trafo.apply(in[i], out[i]);
			out[i] += translation;
		}
	}

	template<typename T>
	class Project3 {
	public:
		using Polygon2 = moonolith::Polygon<T, 2>;
		using Vector2  = typename Polygon2::Vector;

		using Polygon3 = moonolith::Polygon<T, 3>;
		using Vector3  = typename Polygon3::Vector;
		using Plane3   = moonolith::Plane<T, 3>;

		bool project_intersect_and_map_quadrature(
			const Polygon3 &poly1,
			const Polygon3 &poly2,
			const Plane3 &plane,
			//ref-quad-rule
			const Storage<Vector2> &q_points,
			const Storage<T> &q_weights,
			const T weight,
			Storage<Vector3>  &composite_q_points,
			Storage<T>        &composite_q_weights
		);

		void map_quadrature_rule(
			const Storage<Vector2> &q_points,
			const Storage<T> &q_weights,
			const T weight,
			const Storage<Polygon2> &domain_of_integration,
			const Storage<Storage<int>> &triangulations,
			Storage<Vector2>  &composite_q_points,
			Storage<T>  &composite_q_weights
		);

	private:
		HouseholderTransformation<T, 3> trafo;
		Vector3 np1;
		Vector2 u, v;
		Polygon2 triangle;
		Polygon2 projected_1, projected_2;
		Storage<Polygon2> result_2d;
		Storage<Vector2> composite_q_points_2d;
		Storage<Storage<int>> triangulations;

		IntersectPolygons<T, 2> isect_polygons;
		TriangulatePolygon<T> triangulate_poly;
	};

}

#endif //MOONOLITH_PROJECT_POLYGONS_HPP
