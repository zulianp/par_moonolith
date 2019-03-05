#ifndef MOONOLITH_MAP_QUADRATURE_IMPL_HPP
#define MOONOLITH_MAP_QUADRATURE_IMPL_HPP

#include "moonolith_quadrature.hpp"

namespace moonolith {

	template<typename T>
	void map(
		const Quadrature3<T> &ref,
		const T &scale,
		const Polyhedron<T> &poly,
		Quadrature3<T> &out
	)
	{
		// using std::min;

		// libMesh::QGauss ir(3, libMesh::Order(order));
		// ir.init(libMesh::TET4);

		// const double normalization_factor = weight * 6.;

		// const int n_sub_elements      = Intersector::n_volume_elements(polyhedron);
		// const int total_n_quad_points = n_sub_elements * ir.n_points();

		// std::vector<double> ref_quad_points (ir.n_points() * 3);
		// std::vector<double> ref_quad_weights(ir.n_points());

		// for(int i = 0; i < ir.n_points(); ++i) {
		// 	const int offset = i * 3;

		// 	ref_quad_points[offset 	  ] = ir.qp(i)(0);
		// 	ref_quad_points[offset + 1] = ir.qp(i)(1);
		// 	ref_quad_points[offset + 2] = ir.qp(i)(2);

		// 	ref_quad_weights[i] 		= ir.w(i);
		// }

		// c_ir.resize(total_n_quad_points);

		// //global quadrature points
		// double quad_points     [MAX_QUAD_POINTS * 3];
		// double quad_weights    [MAX_QUAD_POINTS];

		// double barycenter_p[3];

		// Intersector::row_average( polyhedron.n_nodes, polyhedron.n_dims, polyhedron.points, barycenter_p);

		// const uint max_n_sub_els = Intersector::max_n_elements_from_facets(polyhedron);
		// const uint max_n_sub_inc = std::max(1u, MAX_QUAD_POINTS / (max_n_sub_els * ir.n_points()));

		// int utopia_fe_quad_index = 0;

		// if(n_sub_elements == 1) {

		// 	Intersector::tetrahedron_transform(polyhedron.points, total_n_quad_points, &ref_quad_points[0], quad_points);
		// 	const double w = fabs(Intersector::m_tetrahedron_volume(polyhedron.points) * normalization_factor);

		// 	for(int i = 0; i < total_n_quad_points; ++i, ++utopia_fe_quad_index) {
		// 		const int offset = i * 3;
		// 		c_ir.get_points()[utopia_fe_quad_index](0) = quad_points[offset 	];
		// 		c_ir.get_points()[utopia_fe_quad_index](1) = quad_points[offset + 1];
		// 		c_ir.get_points()[utopia_fe_quad_index](2) = quad_points[offset + 2];

		// 		c_ir.get_weights()[utopia_fe_quad_index] = ref_quad_weights[i] * w;
		// 	}

		// } else {

		// 	for(int begin_k = 0; begin_k < polyhedron.n_elements;) {
		// 		const int end_k = min(begin_k + max_n_sub_inc, static_cast<uint>(polyhedron.n_elements));
		// 		assert(end_k > begin_k && "end_k > begin_k");

		// 		const int n_quad_points =
		// 		Intersector::make_quadrature_points_from_polyhedron_in_range_around_point(
		// 																			 polyhedron,
		// 																			 begin_k,
		// 																			 end_k,
		// 																			 normalization_factor,
		// 																			 ir.n_points(),
		// 																			 &ref_quad_points [0],
		// 																			 &ref_quad_weights[0],
		// 																			 barycenter_p,
		// 																			 quad_points,
		// 																			 quad_weights
		// 																			 );

		// 		for(int i = 0; i < n_quad_points; ++i, ++utopia_fe_quad_index) {
		// 			const int offset = i * 3;
		// 			c_ir.get_points()[utopia_fe_quad_index](0) = quad_points[offset    ];
		// 			c_ir.get_points()[utopia_fe_quad_index](1) = quad_points[offset + 1];
		// 			c_ir.get_points()[utopia_fe_quad_index](2) = quad_points[offset + 2];

		// 			c_ir.get_weights()[utopia_fe_quad_index] = quad_weights[i];
		// 		}

		// 		begin_k = end_k;
		// 	}
		// }

	}

	template<int DimRef, int Dim, typename T>
	void map(
		const Quadrature<T, DimRef> &ref,
		const T &scale,
		const Polygon<T, Dim> &poly,
		Quadrature<T, Dim> &out
	)
	{

		// libMesh::QGauss ir(2, libMesh::Order(order));
		// ir.init(libMesh::TRI3);

		// const double normalization_factor = weight * 2.;

		// const int n_triangles     = polygon.m() - 2;
		// const int n_quad_points   = n_triangles * ir.n_points();

		// assert(fabs(sum_of_weights(ir) - 0.5) < 1e-8);

		// double triangle[3 * 2] = { polygon.get_values()[0], polygon.get_values()[1], 0., 0., 0., 0. };

		// libMesh::DenseVector<libMesh::Real> o, u, v, p;
		// get_row(0, polygon, o);

		// c_ir.resize(n_quad_points);

		// double sum_weights = 0.;

		// int quad_index = 0;
		// for(int i = 2; i < polygon.m(); ++i) {
		// 	get_row(i - 1, polygon, u);
		// 	get_row(i,     polygon, v);

		// 	triangle[2] = u(0);
		// 	triangle[3] = u(1);

		// 	triangle[4] = v(0);
		// 	triangle[5] = v(1);

		// 	u -= o;
		// 	v -= o;

		// 	const double tri_area = Intersector::polygon_area_2(3, triangle);
		// 	const double scale = std::abs(tri_area) * normalization_factor;

		// 	assert(tri_area > 0.);
		// 	assert(tri_area * normalization_factor <= 2.0001);

		// 	for(int k = 0; k < ir.n_points(); ++k, ++quad_index) {
		// 		auto &qp    = ir.get_points()[k];
		// 		auto &c_qp 	= c_ir.get_points()[quad_index];

		// 		p = o;
		// 		add(p, qp(0), u, p);
		// 		add(p, qp(1), v, p);

		// 		c_qp(0) = p(0);
		// 		c_qp(1) = p(1);
		// 		c_qp(2) = 0.0;

		// 		c_ir.get_weights()[quad_index] = ir.w(k) * scale;
		// 		sum_weights += c_ir.get_weights()[quad_index];
		// 	}
		// }

		// assert(sum_weights > 0.);
		// assert(sum_weights <= 1.0001);
		// assert(quad_index == n_quad_points);
	}
}

#endif //MOONOLITH_MAP_QUADRATURE_IMPL_HPP
