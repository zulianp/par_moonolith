#ifndef MOONOLITH_PROJECT_CONVEX_POLYGONS_IMPL_HPP
#define MOONOLITH_PROJECT_CONVEX_POLYGONS_IMPL_HPP

#include "moonolith_project_convex_polygons.hpp"

namespace moonolith {

	template<typename T>
	bool ProjectConvexPolygons<T>::project_intersect_and_map_quadrature(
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

		return false;

// 		using namespace libMesh;

// 		typedef Intersector::Scalar Scalar;

// 		const int dim = 3;

// 		Scalar A   [3 * 3], b   [3];
// 		Scalar Ainv[3 * 3], binv[3];

// //		Scalar normal_master[3];
// //		Scalar normal_slave [3];

// 		Scalar isect_1[MAX_N_ISECT_POINTS * 3];
// 		Scalar isect_2[MAX_N_ISECT_POINTS * 3];

// 		libMesh::DenseMatrix<libMesh::Real> ref_polygon_1(polygon_1.m(), polygon_1.n());
// 		libMesh::DenseMatrix<libMesh::Real> ref_polygon_2(polygon_2.m(), polygon_2.n());
// 		libMesh::DenseMatrix<libMesh::Real> clipper_2(polygon_1.m(), 2);

// 		ref_polygon_1.resize(polygon_1.m(), polygon_1.n());
// 		clipper_2.resize(polygon_1.m(), dim - 1);
// 		ref_polygon_2.resize(polygon_2.m(), polygon_2.n());

// 		Intersector::triangle_make_affine_transform_3(&polygon_2.get_values()[0], A, b);
// 		Intersector::make_inverse_affine_transform_3(A, b, Ainv, binv);

// 		Intersector::apply_affine_transform_3(Ainv, binv,

// 										 polygon_1.m(),
// 										 &polygon_1.get_values()[0],
// 										 &ref_polygon_1.get_values()[0]);

// 		//FIXME could store reference instead of computing it each time
// 		Intersector::apply_affine_transform_3(Ainv, binv, polygon_2.m(),
// 										 &polygon_2.get_values()[0],
// 										 &ref_polygon_2.get_values()[0]);


// 		for(uint i = 0; i < polygon_1.m(); ++i) {
// 			clipper_2(i, 0) = ref_polygon_2(i, 0);
// 			clipper_2(i, 1) = ref_polygon_2(i, 1);
// 		}

// 		const int n_projection_points = Intersector::project_surface_poly_onto_ref_poly(
// 																				   dim,
// 																				   ref_polygon_1.m(), &ref_polygon_1.get_values()[0],
// 																				   polygon_2.m(),     &clipper_2.get_values()[0],
// 																				   isect_1, isect_2);


// 		// plot_polygon(clipper_2.n(),     clipper_2.m(),      &clipper_2.get_values()[0], "clipper");
// 		// plot_polygon(ref_polygon_1.n(), ref_polygon_1.m(),  &ref_polygon_1.get_values()[0], "clipped");
// 		// plot_polygon(3, n_projection_points,  isect_1, "clipper_isect");
// 		// plot_polygon(3, n_projection_points,  isect_2, "clipped_isect");

// 		if(!n_projection_points) {
// 			return false;
// 		}

// 		projection_1.resize(n_projection_points, 3);
// 		projection_2.resize(n_projection_points, 3);

// 		Intersector::apply_affine_transform_3(A, b, n_projection_points, isect_1, &projection_1.get_values()[0]);
// 		Intersector::apply_affine_transform_3(A, b, n_projection_points, isect_2, &projection_2.get_values()[0]);
// 		return true;
	}

}

#endif //MOONOLITH_PROJECT_CONVEX_POLYGONS_IMPL_HPP
