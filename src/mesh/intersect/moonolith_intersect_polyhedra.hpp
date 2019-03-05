#ifndef MOONOLITH_INTERSECT_POLYHEDRA_HPP
#define MOONOLITH_INTERSECT_POLYHEDRA_HPP

#include "moonolith_halfspace.hpp"
#include "moonolith_polyhedron.hpp"
#include "moonolith_h_polytope.hpp"
#include "moonolith_intersect_polygons.hpp"
#include "moonolith_intersect_plane.hpp"

namespace moonolith {

	template<typename T, int Dim>
	class IntersectLineWithHalfSpace {
	public:
		using HalfSpace = moonolith::HalfSpace<T, Dim>;
		using Line      = moonolith::Line<T, Dim>;
		using Plane     = moonolith::Plane<T, Dim>;
		using Vector    = typename HalfSpace::Vector;

		static const short INSIDE          = 3;
		static const short ON_BOUNDARY     = 4;
		static const short NO_INTERSECTION = 0;
		static const short SEGMENT_FROM_POINT_0 = 1;
		static const short SEGMENT_FROM_POINT_1 = 2;

	private:
		using IsectLinePlane = moonolith::IntersectLineWithPlane<T, Dim>;

	public:

		bool apply(const Line &line, const HalfSpace &half_space, Line &result, const T &tol = 1e-10);

	private:
		IsectLinePlane isect_line_plane;
	};

	const static short TO_BE_REMOVED = -1;
	const static short TO_BE_INTERSECTED = -2;
	const static short TO_BE_KEPT = 0;

	template<typename T>
	class IntersectPolyhedronWithHalfSpace {
	public:
		using HalfSpace  = moonolith::HalfSpace<T, 3>;
		using Polyhedron = moonolith::Polyhedron<T>;
		using Vector = typename Polyhedron::Vector;
		using Point  = typename Polyhedron::Point;

		const static short NOT_INTERSECTED        = 0;
		const static short INTERSECTED            = 1;
		const static short CONTAINED_USE_ORIGINAL = 2;
		const static short ERROR_IN_ALGORITHM     = -3;

		void clear();

		short apply(
			const HalfSpace &h,
			const Polyhedron &in,
			const Storage<Vector> &in_normals,
			Polyhedron &out,
			Storage<Vector> &out_normals,
			const T tol = 1e-10);

	private:
		Storage<T> pp_distance;
		Storage<short> node_query;
		Storage<short> element_query;
		Storage<Integer> map;
		Storage<Integer> cut_face;
		Storage<Integer> mutated_face;
		Storage<Integer> edge_map;
		SortPolygon<T, Integer> sort_polygon;
	};

	template<typename T>
	class IntersectPolygon3WithHPolyhedron {
	public:
		using Polygon3 = moonolith::Polygon<T, 3>;
		using HPolyhedron = moonolith::HPolytope<T, 3>;
		using Line3 = moonolith::Line<T, 3>;

	private:
		using ISectLineHS = moonolith::IntersectLineWithHalfSpace<T, 3>;

		bool apply(const Polygon3 &polygon, const HPolyhedron &h_poly, Polygon3 &result, const T &tol = 1e-10);
	
	private:
		Line3 line, isect_line;
		Polygon3 in;
		ISectLineHS intersect_line_with_half_space;
	};

	template<typename T>
	class IntersectConvexPolyhedronWithHPolyhedron {
	public:
		using Polyhedron = moonolith::Polyhedron<T>;
		using HPolyhedron = moonolith::HPolytope<T, 3>;
		using Vector = typename HPolyhedron::Vector;
		using IsectPolyWithHSpace = moonolith::IntersectPolyhedronWithHalfSpace<T>;

		bool apply(const HPolyhedron &h_poly, Polyhedron &in_polyhedron, const T &tol = 1e-10);

	private:
		IsectPolyWithHSpace intersect_poly_with_halfspace;

		//storage
		Polyhedron isect_polyhedron;
		Storage<Vector> isect_normals;
		Storage<Vector> poly_normals;
	};

	template<typename T>
	class IntersectConvexPolyhedra {
	public:
		using Polyhedron = moonolith::Polyhedron<T>;
		using HPolyhedron = moonolith::HPolytope<T, 3>;
		using Vector = typename HPolyhedron::Vector;

		using ISectCPWithHP = IntersectConvexPolyhedronWithHPolyhedron<T>;

		inline bool apply(const Polyhedron &p1, const Polyhedron &p2, Polyhedron &out, const T tol = 1e-10)
		{
			h_poly.make(p2, normal_buff);
			out = p1;
			return isect_cp_with_cp.apply(h_poly, out);
		}

	private:
		ISectCPWithHP isect_cp_with_cp;
		HPolyhedron h_poly;
		Storage<Vector> normal_buff;
	};

	template<typename T>
	inline short intersect_convex_polyhedra_with_halfspace(
		const Polyhedron<T> &in,
		const HalfSpace<T, 3> &h,
		Polyhedron<T> &out,
		const T tol = 1e-10)
	{

		Storage<Vector<T, 3>> in_normals, out_normals;
		in.normals(in_normals);
		return IntersectPolyhedronWithHalfSpace<T>().apply(h, in, in_normals, out, out_normals);
	}

	template<typename T>
	inline bool intersect_convex_polyhedra(const Polyhedron<T> &poly1, const Polyhedron<T> &poly2, Polyhedron<T> &result) {
		return IntersectConvexPolyhedra<T>().apply(poly1, poly2, result);
	}

}



#endif //MOONOLITH_INTERSECT_POLYHEDRA_HPP