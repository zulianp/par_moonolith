#ifndef MOONOLITH_MAP_QUADRATURE_IMPL_HPP
#define MOONOLITH_MAP_QUADRATURE_IMPL_HPP

#include "moonolith_map_quadrature.hpp"
#include "moonolith_affine_transform.hpp"

namespace moonolith {


	template<typename T, int Dim>
	static Integer n_volume_elements(const PMesh<T, Dim> &polyhedron)
	{	
		Integer n_elements = polyhedron.n_elements();
		if(n_elements == 4) return 1;

		Integer result = 0;
		for(Integer e = 0; e < n_elements; ++e) {
			const Integer begin = polyhedron.el_ptr[e];
			const Integer end 	 = polyhedron.el_ptr[e + 1];
			result += (end - begin) - 2; 
		}

		return result;
	}

	template<typename T, int Dim>
	class TetrahedronTransform {};


	template<typename T>
	class TetrahedronTransform<T, 3> final {
	public:
		using Point = moonolith::Vector<T, 3>;

		TetrahedronTransform() {}

		TetrahedronTransform(const Point &p1, const Point &p2, const Point &p3, const Point &p4)
		: o(p1), u1(p2 - p1), u2(p3 - p1), u3(p4 - p1)
		{}

		inline void reinit(const Point &p2, const Point &p3, const Point &p4)
		{
			u1 = p2 - o;
			u2 = p3 - o;
			u3 = p4 - o;
		}

		inline void apply(const Point &in, Point &out) const {
			out.x = o.x + u1.x * in.x + u2.x * in.y + u3.x * in.z;
			out.y = o.y + u1.y * in.x + u2.y * in.y + u3.y * in.z;
			out.z = o.z + u1.z * in.x + u2.z * in.y + u3.z * in.z;
		}

		inline T volume() const {
			return dot(u3, cross(u1, u2)) / 6.0;
		}

		Point o;
		Point u1;
		Point u2;
		Point u3;
	};

	template<typename T>
	class TetrahedronTransform<T, 4> final {
	public:
		using Point  = moonolith::Vector<T, 4>;
		using Point3 = moonolith::Vector<T, 3>;

		TetrahedronTransform() {}

		TetrahedronTransform(const Point &p1, const Point &p2, const Point &p3, const Point &p4)
		: o(p1), u1(p2 - p1), u2(p3 - p1), u3(p4 - p1)
		{
			init_jacobian();
		}

		inline void reinit(const Point &p2, const Point &p3, const Point &p4)
		{
			u1 = p2 - o;
			u2 = p3 - o;
			u3 = p4 - o;

			init_jacobian();
		}

		inline void apply(const Point3 &in, Point &out) const {
			out.x = o.x + u1.x * in.x + u2.x * in.y + u3.x * in.z;
			out.y = o.y + u1.y * in.x + u2.y * in.y + u3.y * in.z;
			out.z = o.z + u1.z * in.x + u2.z * in.y + u3.z * in.z;
			out.w = o.w + u1.w * in.x + u2.w * in.y + u3.w * in.z;
		}

		inline T volume() const {
			return pseudo_det<T, 4, 3>(A)/24.;
		}

		Point o;
		Point u1;
		Point u2;
		Point u3;

		std::array<T, 4*3> A;

		void init_jacobian()
		{
			//row 1
			A[0] = u1.x;
			A[1] = u2.x;
			A[2] = u3.x;

			//row 2
			A[3] = u1.y;
			A[4] = u2.y;
			A[5] = u3.y;

			//row 3
			A[6] = u1.z;
			A[7] = u2.z;
			A[8] = u3.z;

			//row 4
			A[9]  = u1.w;
			A[10] = u2.w;
			A[11] = u3.w;
		}
	};

	template<typename T, int Dim>
	class TriangleTransform {};

	template<typename T>
	class TriangleTransform<T, 2> final {
	public:
		using Point = moonolith::Vector<T, 2>;

		TriangleTransform() {}

		TriangleTransform(const Point &p1, const Point &p2, const Point &p3)
		: o(p1), u1(p2 - p1), u2(p3 - p1)
		{}

		inline void reinit(const Point &p2, const Point &p3)
		{
			u1 = p2 - o;
			u2 = p3 - o;
		}

		inline void apply(const Point &in, Point &out) const {
			out = o + u1 * in.x + u2 * in.y;
		}

		inline T volume() const {
			return 0.5 * (u1.x * u2.y - u2.x * u1.y);
		}

		Point o;
		Point u1;
		Point u2;
	};

	template<typename T>
	class TriangleTransform<T, 3> final {
	public:
		using Point = moonolith::Vector<T, 3>;

		TriangleTransform() {}

		TriangleTransform(const Point &p1, const Point &p2, const Point &p3)
		: o(p1), u1(p2 - p1), u2(p3 - p1)
		{}

		inline void reinit(const Point &p2, const Point &p3)
		{
			u1 = p2 - o;
			u2 = p3 - o;
		}

		inline void apply(const moonolith::Vector<T, 2> &in, Point &out) const {
			out = o + u1 * in.x + u2 * in.y;
		}

		inline T volume() const {
			return 0.5 * length(cross(u1, u2));
		}

		Point o;
		Point u1;
		Point u2;
	};

	template<typename T, int Dim>
	void map(
		const Quadrature3<T> &ref,
		const T &scale,
		const PMesh<T, Dim> &poly,
		Quadrature<T, Dim> &out
	)
	{
		using Point = typename Quadrature3<T>::Point;

		const auto n_ref_points = ref.n_points();
		const auto n_elements = poly.n_elements();
		const auto n_sub_elements = n_volume_elements(poly);
		const auto total_n_quad_points = n_sub_elements * n_ref_points;

		out.resize(total_n_quad_points);

		TetrahedronTransform<T, Dim> trafo;
		trafo.o = poly.barycenter();

		Integer quad_index = 0;
		for(Integer e = 0; e < n_elements; ++e) {
			const Integer begin = poly.el_ptr[e];
			const Integer end   = poly.el_ptr[e + 1];
			const Integer v1    = poly.el_index[begin];

			//treat also non-triangular surface elements
			const Integer n_local_tetra = (end - begin) - 2; 

			for(Integer k = 1; k <= n_local_tetra; ++k) {
				const Integer node_offset = begin + k;
				const Integer v2 = poly.el_index[node_offset];
				const Integer v3 = poly.el_index[node_offset + 1];
				trafo.reinit(poly.points[v1], poly.points[v2], poly.points[v3]);

				const auto rescaling = scale * trafo.volume();

				for(Integer i = 0; i < n_ref_points; ++i) {
					out.weights[quad_index] = rescaling * ref.weights[i]; 
					trafo.apply(ref.points[i], out.points[quad_index++]);
				}
			}
		}
	}

	template<int Dim, typename T>
	void map(
		const Quadrature2<T> &ref,
		const T &scale,
		const Polygon<T, Dim> &poly,
		Quadrature<T, Dim> &out
	)
	{
		const auto n_ref_points  = ref.n_points();
		const auto n_nodes 	     = poly.size();
		const auto n_triangles   = n_nodes - 2;
		const auto n_quad_points = n_triangles * n_ref_points;

		TriangleTransform<T, Dim> trafo;
		trafo.o = poly[0];

		out.resize(n_quad_points);
		std::size_t quad_index = 0;
		for(std::size_t i = 2; i < n_nodes; ++i) {
			trafo.reinit(poly[i-1], poly[i]);

			const auto rescaling = trafo.volume() * scale;
			assert(rescaling > 0.);
			for(std::size_t k = 0; k < n_ref_points; ++k, ++quad_index) {
				trafo.apply(ref.points[k], out.points[quad_index]);
				out.weights[quad_index] = ref.weights[k] * rescaling;
			}
		}
	}

	template<int Dim, typename T>
	void map(
		const Quadrature<T, 1> &ref,
		const T &scale,
		const Line<T, Dim> &line,
		Quadrature<T, Dim> &out
	)
	{
		auto n_points = ref.n_points();
		out.resize(n_points);

		const auto &o = line.p0;
		auto v = line.p1;
		v -= line.p0;

		const auto rescaling = scale * length(v);

		for(std::size_t k = 0; k < n_points; ++k) {
			auto &pk = out.points[k];
			pk = v;
			pk *= ref.points[k];
			pk += o;

			out.weights[k] = ref.weights[k] * rescaling;
		}
	}

	template<int Dim, typename T>
	void map(
		const Quadrature2<T> &ref,
		const T &scale,
		const Storage<Vector<T, Dim>> &points,
		const Storage<int> &tri,
		Quadrature<T, Dim> &out
	)
	{
		assert(false);
		// std::size_t n_qps_rule = q_points.size();
		// std::size_t n_qps = 0;
		// std::size_t n_islands = domain_of_integration.size();

		// for(std::size_t k = 0; k < n_islands; ++k) {
		// 	n_qps += triangulations[k].size()/3 * n_qps_rule;
		// }

		// composite_q_points.resize(n_qps);
		// composite_q_weights.resize(n_qps);

		// Vector2 u, v;

		// Polygon2 triangle;
		// triangle.points.resize(3);
		// triangle.points[0] = { 0., 0.};

		// std::size_t qp = 0;
		// for(std::size_t k = 0; k < n_islands; ++k) {
		// 	const auto &tri = triangulations[k];
		// 	const auto &points = domain_of_integration[k].points;

		// 	const auto n_triangles = tri.size()/3;

		// 	for(std::size_t i = 0; i < n_triangles; ++i) {
		// 		const auto i3 = i * 3;
		// 		const auto &o = points[tri[i3]];
				
		// 		u = points[tri[i3 + 1]] - o;
		// 		v = points[tri[i3 + 2]] - o;


				
		// 		triangle.points[1] = u;
		// 		triangle.points[2] = v;

		// 		auto scale = triangle.area() * weight;
		// 		assert(scale > 0.);

		// 		for(std::size_t j = 0; j < n_qps_rule; ++j) {
		// 			composite_q_points[qp] = o;
		// 			composite_q_points[qp] += q_points[j].x * u;
		// 			composite_q_points[qp] += q_points[j].y * v;

		// 			composite_q_weights[qp] = q_weights[j] * scale;
		// 			++qp;
		// 		}
		// 	}
		// }
	}

}

#endif //MOONOLITH_MAP_QUADRATURE_IMPL_HPP
