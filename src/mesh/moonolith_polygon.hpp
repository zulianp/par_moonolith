#ifndef MOONOLITH_POLYGON_HPP
#define MOONOLITH_POLYGON_HPP

#include "par_moonolith_config.hpp"
#include "opencl_adapter.hpp"
#include "moonolith_expanding_array.hpp"

#include <vector>
#include <memory>

namespace moonolith {

	static const short INSIDE  = 1;
	static const short ON_EDGE = 2;
	static const short OUTSIDE = 0;

	template<typename T>
	T trapezoid_area(const Vector<T, 2> &p1, const Vector<T, 2> &p2, const Vector<T, 2> &p3);
	
	template<typename T>
	T trapezoid_area(const Vector<T, 3> &p1, const Vector<T, 3> &p2, const Vector<T, 3> &p3);

	template<typename T>
	static Vector<T, 2> intersect_lines(const Vector<T, 2> line_1a, const Vector<T, 2> line_1b, const Vector<T, 2> line_2a, const Vector<T, 2> line_2b)
	{
		const auto u = line_1b - line_1a;
		const auto v = line_2b - line_2a;
		const auto w = line_2b - line_1a;

		const auto lambda = -(-w[0]*v[1] + w[1]*v[0])/(u[0]*v[1] - u[1]*v[0]);
		return line_1a + (lambda * u);
	}

	template<typename T>
	static short inside_half_plane(const Vector<T, 2> e1, const Vector<T, 2> e2, const Vector<T, 2> point, const T tol)
	{
		const auto u = e1 - e2;
		const auto v = point - e2;

		const auto dist = (u.x * v.y) - (v.x * u.y);

		if(dist < -tol) {
			return INSIDE;
		}

		if(dist > tol) {
			return OUTSIDE;
		}

		return ON_EDGE;
	}

	template<typename T, int Dim>
	class Polygon final {
	public:
		using Vector = moonolith::Vector<T, Dim>;
		using Point  = moonolith::Vector<T, Dim>;

		Polygon(const bool convex = true)
		: convex(convex)
		{}

		inline std::size_t size() const
		{
			return points.size();
		}

		inline void resize(const std::size_t n)
		{
			points.resize(n);
		}

		inline Point &operator[](const std::size_t &i)
		{
			assert(i < size());
			return points[i];
		}

		inline const Point &operator[](const std::size_t &i) const
		{
			assert(i < size());
			return points[i];
		}

		inline bool empty() const
		{
			return points.empty();
		}

		T area() const;
		Point barycenter() const;
		
		void clear()
		{
			points.clear();
			convex = true;
		}

		Storage<Point> points;
		bool convex;
	};


	template<typename T, class IndexT>
	bool sorted(
		const Storage<Vector<T, 3>> &points,
		const Vector<T, 3> &normal,
		IndexT *index,
		const std::size_t n_points
	);

	template<typename T, class IndexT>
	class SortPolygon {
	public:
		using Vector3 = moonolith::Vector<T, 3>;
		using Vector2 = moonolith::Vector<T, 2>;

		bool apply(
			const Storage<Vector<T, 3>> &points,
			const Vector<T, 3> &normal,
			IndexT *index,
			const std::size_t n_points
		);

		Storage<Vector2> local_point;
		Storage<T> 	     local_value;
		Storage<T> H;
		Integer i_min[2], i_max[2];
		Vector2 avg;
		Vector3 v;
		Vector2 perp_proj_vec;
	};

	template<typename T, int Dim>
	class IntersectPolygons final {
	public:
		using Polygon = moonolith::Polygon<T, Dim>;
		using Point   = typename Polygon::Point;

		bool apply(const Polygon &poly1, const Polygon &poly2, Storage<Polygon> &result, const T &tol = 1e-10);

		IntersectPolygons();
		~IntersectPolygons();
	private:
		class Impl;
		std::unique_ptr<Impl> impl_;
	};

	template<typename T, int Dim>
	class IntersectConvexPolygons final {
	public:
		using Polygon = moonolith::Polygon<T, Dim>;
		using Point   = typename Polygon::Point;

		bool apply(const Polygon &poly1, const Polygon &poly2, Polygon &result, const T &tol = 1e-10);
		void remove_duplicate_points(Polygon &poly, const T tol = 1e-10);

	private:

		//buffers
		Storage<short> is_inside;
		Storage<bool> keep;
		Polygon input_buffer;
	};
}

#endif //MOONOLITH_POLYGON_HPP
