#include "moonolith_mesh_test.hpp"

#include "moonolith_stream_utils.hpp"
#include "moonolith_affine_transform.hpp"
#include "moonolith_polygon.hpp"
#include "moonolith_triangulate.hpp"
#include "moonolith_elem_checker.hpp"
#include "moonolith_elem_triangle.hpp"
#include "moonolith_elem_quad.hpp"
#include "moonolith_elem_segment.hpp"
#include "moonolith_elem_shape.hpp"
#include "moonolith_elem_tetrahedron.hpp"
#include "moonolith_elem_hexahedron.hpp"
#include "moonolith_l2_assembler.hpp"
#include "moonolith_keast_quadrature_rule.hpp"
#include "moonolith_gauss_quadrature_rule.hpp"
#include "moonolith_dual_elem_checker.hpp"
#include "moonolith_contact.hpp"
#include "moonolith_par_contact.hpp"

#include "moonolith_lower_dim_l2_assembler.hpp"

#include <iostream>

namespace moonolith {

	void test_affine_trafo_2()
	{
		using AT2     = moonolith::AffineTransform<double, 2>;
		using Point2  = moonolith::Vector<double, 2>;
		using Vector2 = moonolith::Vector<double, 2>;

		AT2 t;
		make({0., 0.}, {1., 0.}, {0., 1.}, t);

		Point2 p_in(0.1, 0.1);
		Point2 p_out;
		Point2 p_actual;

		t.apply(p_in,  p_out);
		t.apply_inverse(p_out, p_actual);

		//test identity
		assert(approxeq(p_in, p_out, 1e-10));
		assert(approxeq(p_in, p_actual, 1e-10));

		Point2 p1 = {0.1, 0.};
		Point2 p2 = {1.1, 0.};
		Point2 p3 = {1.1, 1.};

		make(p1, p2, p3, t);

		t.apply(p_in,  p_out);
		t.apply_inverse(p_out, p_actual);

		Point2 p_trafo(0.3, 0.1);

		//test actual transformation
		assert(approxeq(p_trafo, p_out, 1e-10));
		assert(approxeq(p_in, p_actual, 1e-10));

		//test normal transformation
		Vector2 v = p3 - p2;
		Vector2 n(v.y, -v.x);
		n /= length(n);

		assert(approxeq(n, {1., 0.}, 1e-10));

		Vector2 n_ref;
		t.apply_inverse_to_direction(n, n_ref);
		n_ref /= length(n_ref);

		Vector2 expected(1., 1.);
		expected /= length(expected);

		assert(approxeq(n_ref, expected, 1e-10));
	}

	void test_affine_trafo_3()
	{
		using AT3     = moonolith::AffineTransform<double, 3>;
		using Point3  = moonolith::Vector<double, 3>;
		using Vector3 = moonolith::Vector<double, 3>;

		AT3 t;
		make({0., 0., 0.}, {1., 0., 0.}, {0., 1., 0.}, {0., 0., 1.}, t);

		Point3 p_in(0.1, 0.1, 0.1);
		Point3 p_out;
		Point3 p_actual;

		t.apply(p_in,  p_out);
		t.apply_inverse(p_out, p_actual);

		//test identity
		assert(approxeq(p_in, p_out, 1e-10));
		assert(approxeq(p_in, p_actual, 1e-10));

		Point3 p1{0.1, 0., 0.}, p2{1.1, 0., 0.}, p3{0.1, 1., 0.}, p4{0.1, 0., 2.};
		make(p1, p2, p3, p4, t);

		t.apply(p_in,  p_out);
		t.apply_inverse(p_out, p_actual);

		//test actual transformation
		assert(!approxeq(p_in, p_out, 1e-10));
		assert(approxeq(p_in, p_actual, 1e-10));

		//test normal transformation
		auto u = p3 - p2;
		auto v = p4 - p2;
		auto n = normalize(cross(u, v));

		Vector3 expected(1., 1., 1.);
		expected /= length(expected);

		Vector3 n_ref;
		t.apply_inverse_to_direction(n, n_ref);
		n_ref /= length(n_ref);

		assert(approxeq(n_ref, expected, 1e-10));
	}


	void test_affine_trafo_43()
	{
		using AT43     = moonolith::AffineTransform<double, 3, 4>;
		using Point3  = moonolith::Vector<double, 3>;
		using Vector3 = moonolith::Vector<double, 3>;

		using Point4  = moonolith::Vector<double, 4>;
		using Vector4 = moonolith::Vector<double, 4>;

		AT43 t;
		Point4 p1{0.1, 0., 0., 0.}, p2{1.1, 0., 0., 0.}, p3{0.1, 1., 0., 4.}, p4{0.1, 0., 2., 0.};
		make(p1, p2, p3, p4, t);


		Point3 p_in(0.1, 0.1, 0.1), p_actual;
		Point4 p_out;

		t.apply(p_in,  p_out);
		t.apply_inverse(p_out, p_actual);

		//test actual transformation
		assert(approxeq(p_in, p_actual, 1e-10));
	}

	void test_triangulate()
	{
		using Polygon2 = moonolith::Polygon<double, 2>;
		using Point2   = moonolith::Vector<double, 2>;
		using Vector2  = moonolith::Vector<double, 2>;

		Polygon2 p;
		//make non-convex quad
		make_quad({0., 0.}, {1., 0.}, {0.4, 0.4}, {0., 1.}, p, false);

		Storage<int> tri;
		triangulate_polygon(p, tri);

		assert(tri.size() == 6);

		assert(tri[0] == 0);
		assert(tri[1] == 1);
		assert(tri[2] == 2);

		assert(tri[3] == 0);
		assert(tri[4] == 2);
		assert(tri[5] == 3);
	}

	void test_fe()
	{
		bool ok = false;

		//First order
		ok = ElemChecker<Edge2<double>>::check(); 	assert(ok);
		ok = ElemChecker<Tri3<double>>::check(); 	assert(ok);
		ok = ElemChecker<Quad4<double>>::check();	assert(ok);
		ok = ElemChecker<Tet4<double>>::check(); 	assert(ok);
		ok = ElemChecker<Hex8<double>>::check(); 	assert(ok);
		ok = ElemChecker<Prism6<double>>::check(); 	assert(ok);

		//Second order
		ok = ElemChecker<Edge3<double>>::check(); 	assert(ok);
		ok = ElemChecker<Tri6<double>>::check(); 	assert(ok);
		ok = ElemChecker<Quad8<double>>::check(); 	assert(ok);
		ok = ElemChecker<Quad9<double>>::check(); 	assert(ok);
		ok = ElemChecker<Tet10<double>>::check(); 	assert(ok);
		ok = ElemChecker<Hex27<double>>::check(); 	assert(ok);
	}

	void test_dual_fe()
	{
		logger() << "test_dual_fe" << std::endl;
		bool ok = false;

		//First order
		ok = DualElemChecker<Edge2<double>>::check(); 	assert(ok);
		ok = DualElemChecker<Tri3<double>>::check(); 	assert(ok);
		ok = DualElemChecker<Quad4<double>>::check(); 	assert(ok);
		ok = DualElemChecker<Tet4<double>>::check(); 	assert(ok);
		ok = DualElemChecker<Hex8<double>>::check(); 	assert(ok);
		ok = DualElemChecker<Prism6<double>>::check(); 	assert(ok);

		//Second order
		ok = DualElemChecker<Edge3<double>>::check(); 	assert(ok);
		ok = DualElemChecker<Tri6<double>>::check(); 	assert(ok);
		ok = DualElemChecker<Quad8<double>>::check(); 	assert(ok);
		ok = DualElemChecker<Quad9<double>>::check(); 	assert(ok);
		ok = DualElemChecker<Tet10<double>>::check(); 	assert(ok);
		ok = DualElemChecker<Hex27<double>>::check(); 	assert(ok);
	}


	void test_elem_shape_simple()
	{
		using Point = moonolith::Vector<double, 2>;
		using CoPoint = moonolith::Vector<double, 3>;
		using E = moonolith::Quad4<double, 3>;

		Ray<double, 3> ray;
		ray.o.x = 0.0;
		ray.o.y = 0.5;
		ray.dir.z = 1.;

		E e;

		std::array<Point, E::NNodes> ref_nodes;
		Reference<E>::points(ref_nodes);

		for(int i = 0; i < E::NNodes; ++i) {
			e.node(i).x = ref_nodes[i].x;
			e.node(i).y = ref_nodes[i].y;
		}

		e.node(0).z = 1.0;
		e.node(1).z = 3.0;
		e.node(2).z = 1.0;
		e.node(3).z = 3.0;

		// e.set_affine(true);
		ElemShape<E> shape(e, 1e-10, 100, 1e-6, false);

		double t = 1.8;
		Point x;
		bool ok = shape.intersect(ray, t, x); assert(ok);
		CoPoint global_x;

		ray.make(t, global_x);
		assert(approxeq(t, 2.0, 1e-7));

		Point expected(0.0, 0.5);
		assert(approxeq(expected, x, 1e-7));
	}

	void test_elem_shape()
	{
		using Point = moonolith::Vector<double, 2>;
		using CoPoint = moonolith::Vector<double, 3>;
		using E = moonolith::Tri6<double, 3>;

		Ray<double, 3> ray;
		ray.o.x = 0.5;
		ray.o.y = 0.5;
		ray.dir.z = 1.;

		E e;

		std::array<Point, E::NNodes> ref_nodes;
		Reference<E>::points(ref_nodes);

		for(int i = 0; i < E::NNodes; ++i) {
			e.node(i).x = ref_nodes[i].x;
			e.node(i).y = ref_nodes[i].y;
		}

		e.node(0).z = 1.0;
		e.node(1).z = 3.0;
		e.node(2).z = 1.0;
		e.node(3).z = 2.0;
		e.node(4).z = 2.0;
		e.node(5).z = 2.0;

		// e.set_affine(false);
		ElemShape<E> shape(e, 1e-10, 100, 1e-6, false);

		double t = 0.0;
		Point x;
		bool ok = shape.intersect(ray, t, x); assert(ok);
		CoPoint global_x;

		ray.make(t, global_x);
		assert(approxeq(t, 2.0, 1e-7));

		Point expected(0.5, 0.5);
		assert(approxeq(expected, x, 1e-7));
	}


	void test_elem_shape_difficult()
	{
		using Point = moonolith::Vector<double, 2>;
		using CoPoint = moonolith::Vector<double, 3>;
		using E = moonolith::Tri6<double, 3>;

		Ray<double, 3> ray;
		ray.o.x = 0.1;
		ray.o.y = 0.1;

		ray.dir.x = 0.4;
		ray.dir.y = 0.4;
		ray.dir.z = 1.;
		ray.dir /= length(ray.dir);

		E e;

		std::array<Point, E::NNodes> ref_nodes;
		Reference<E>::points(ref_nodes);

		for(int i = 0; i < E::NNodes; ++i) {
			e.node(i).x = ref_nodes[i].x * 2.0;
			e.node(i).y = ref_nodes[i].y * 2.0;
		}

		e.node(0).z = 1.0;
		e.node(1).z = 3.0;
		e.node(2).z = 1.0;
		e.node(3).z = 2.0;
		e.node(4).z = 2.0;
		e.node(5).z = 2.0;

		// e.set_affine(false);
		ElemShape<E> shape(e, 1e-10, 100, 1e-6, false);

		double t = 0.0;
		Point x;
		bool ok = shape.intersect(ray, t, x); assert(ok);
		CoPoint global_x;
		ray.make(t, global_x);
	}


	void test_l2_transfer_2()
	{
		logger() << "test_l2_transfer_2 " << std::endl;

		using MasterElem = moonolith::Quad8<double>;
		using SlaveElem  = moonolith::Tri6<double>;


		//dummy quad rule
		Quadrature2<double> q_rule;
		// q_rule.points  = { { 0., 0.}, {1.0, 0.0}, {0.0, 1.0} };
		// q_rule.weights = { 1./3., 1./3., 1./3.};
		Gauss::get(6, q_rule);

		MasterElem master;
		SlaveElem slave;

		master.make_reference();
		slave.make_reference();

		L2Transfer<MasterElem, SlaveElem> algo;

		//always initialize both rules
		algo.set_quadrature(q_rule);
		// algo.set_quadrature_warped(q_rule);

		if(!algo.assemble(master, slave)) {
		    assert(false);
		}

		algo.mass_matrix().describe(logger());

		assert(approxeq(0.5, algo.intersection_measure(), 1e-5));
	}

	void test_full_l2_transfer_2()
	{
		logger() << "test_full_l2_transfer_2 " << std::endl;

		using MasterElem = moonolith::Quad8<double>;
		using SlaveElem  = moonolith::Tri6<double>;


		//dummy quad rule
		Quadrature2<double> q_rule;
		// q_rule.points  = { { 0., 0.}, {1.0, 0.0}, {0.0, 1.0} };
		// q_rule.weights = { 1./3., 1./3., 1./3.};
		Gauss::get(6, q_rule);

		MasterElem master;
		SlaveElem slave;

		master.make_reference();
		slave.make_reference();

		L2Transfer<MasterElem, SlaveElem> algo;
		algo.dual_lagrange_multiplier(false);

		//always initialize both rules
		algo.set_quadrature(q_rule);
		// algo.set_quadrature_warped(q_rule);

		if(!algo.assemble(master, slave)) {
		    assert(false);
		}

		// algo.mass_matrix().describe(logger());

		assert(approxeq(0.5, algo.intersection_measure(), 1e-5));
	}

	void test_l2_transfer_2_id()
	{
		logger() << "test_l2_transfer_2_id " << std::endl;

		using MasterElem = moonolith::Tri6<double, 3>;
		using SlaveElem  = moonolith::Tri6<double, 3>;


		//dummy quad rule
		Quadrature2<double> q_rule;
		// q_rule.points  = { { 0., 0.}, {1.0, 0.0}, {0.0, 1.0} };
		// q_rule.weights = { 1./3., 1./3., 1./3.};
		Gauss::get(4, q_rule);

		MasterElem master;
		SlaveElem slave;

		master.make_reference();
		slave.make_reference();

		L2Transfer<MasterElem, SlaveElem> algo;

		//always initialize both rules
		algo.set_quadrature(q_rule);
		// algo.set_quadrature_warped(q_rule);

		if(!algo.assemble(master, slave)) {
		    assert(false);
		}

		// algo.mass_matrix().describe(logger());

		assert(approxeq(0.5, algo.intersection_measure(), 1e-5));
	}


	void test_l2_transfer_3()
	{
		logger() << "test_l2_transfer_3 " << std::endl;

		using MasterElem = moonolith::Tet10<double>;
		using SlaveElem  = moonolith::Tet10<double>;

		Quadrature3<double> q_rule;
		Gauss::get(6, q_rule);
		// q_rule.points  = { { 0., 0., 0.}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0} };
		// q_rule.weights = { 1./4., 1./4., 1./4., 1./4. };

		MasterElem master;
		SlaveElem slave;

		master.make_reference();
		slave.make_reference();

		L2Transfer<MasterElem, SlaveElem> algo;
		algo.set_quadrature(q_rule);

		if(!algo.assemble(master, slave)) {
		    assert(false);
		}

		// algo.describe(logger());
		// algo.mass_matrix().describe(logger());

		assert(approxeq(1./6., algo.intersection_measure(), 1e-5));
	}

	void test_l2_transfer_vol2surf2()
	{
		logger() << "test_l2_transfer_vol2surf2 " << std::endl;

		using MasterElem = moonolith::Tri6<double>;
		using SlaveElem  = moonolith::Edge3<double, 2>;

		Quadrature1<double> q_rule;
		Gauss::get(6, q_rule);
		// q_rule.points  = { { 0., 0., 0.}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0} };
		// q_rule.weights = { 1./4., 1./4., 1./4., 1./4. };

		MasterElem master;
		SlaveElem slave;

		master.make_reference();
		slave.make_reference();

		// master.set_affine(false);

		L2Transfer<MasterElem, SlaveElem> algo;
		algo.set_quadrature(q_rule);

		if(!algo.assemble(master, slave)) {
		    assert(false);
		}

		// algo.describe(logger());
		// algo.mass_matrix().describe(logger());

		assert(approxeq(1., algo.intersection_measure(), 1e-5));
	}


	void test_l2_transfer_vol2surf3()
	{
		logger() << "test_l2_transfer_vol2surf3 " << std::endl;

		using MasterElem = moonolith::Tet10<double>;
		using SlaveElem  = moonolith::Tri6<double, 3>;

		Quadrature2<double> q_rule;
		Gauss::get(6, q_rule);
		// q_rule.points  = { { 0., 0., 0.}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0} };
		// q_rule.weights = { 1./4., 1./4., 1./4., 1./4. };

		MasterElem master;
		SlaveElem slave;

		master.make_reference();
		slave.make_reference();

		// master.set_affine(false);

		L2Transfer<MasterElem, SlaveElem> algo;
		algo.set_quadrature(q_rule);

		if(!algo.assemble(master, slave)) {
		    assert(false);
		}

		// algo.describe(logger());
		// algo.mass_matrix().describe(logger());

		assert(approxeq(1./2., algo.intersection_measure(), 1e-5));
	}


	void test_l2_transfer_vol2surf2_polymorphic()
	{
		logger() << "test_l2_transfer_vol2surf2_polymorphic " << std::endl;

		using MasterElem = moonolith::Tri6<double>;
		using SlaveElem  = moonolith::Edge3<double, 2>;
		using PolymorphicElemMaster = moonolith::Elem<double, 2, 2>;
		using PolymorphicElemSlave  = moonolith::Elem<double, 1, 2>;

		Quadrature1<double> q_rule;
		Gauss::get(6, q_rule);
		// q_rule.points  = { { 0., 0., 0.}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0} };
		// q_rule.weights = { 1./4., 1./4., 1./4., 1./4. };

		MasterElem master;
		SlaveElem slave;

		master.make_reference();
		slave.make_reference();

		// master.set_affine(false);

		L2Transfer<PolymorphicElemMaster, PolymorphicElemSlave> algo;
		algo.set_quadrature(q_rule);

		if(!algo.assemble(master, slave)) {
		    assert(false);
		}

		// algo.describe(logger());
		// algo.mass_matrix().describe(logger());

		assert(approxeq(1., algo.intersection_measure(), 1e-5));
	}


	void test_l2_transfer_vol2surf3_polymorphic()
	{
		logger() << "test_l2_transfer_vol2surf3_polymorphic " << std::endl;

		using MasterElem = moonolith::Tet10<double>;
		using SlaveElem  = moonolith::Tri6<double, 3>;
		using PolymorphicElemMaster = moonolith::Elem<double, 3, 3>;
		using PolymorphicElemSlave  = moonolith::Elem<double, 2, 3>;

		Quadrature2<double> q_rule;
		Gauss::get(6, q_rule);
		// q_rule.points  = { { 0., 0., 0.}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0} };
		// q_rule.weights = { 1./4., 1./4., 1./4., 1./4. };

		MasterElem master;
		SlaveElem slave;

		master.make_reference();
		slave.make_reference();

		// master.set_affine(false);

		L2Transfer<PolymorphicElemMaster, PolymorphicElemSlave> algo;
		algo.set_quadrature(q_rule);

		if(!algo.assemble(master, slave)) {
		    assert(false);
		}

		// algo.describe(logger());
		// algo.mass_matrix().describe(logger());

		assert(approxeq(1./2., algo.intersection_measure(), 1e-5));
	}

	void test_l2_transfer_hex_to_tet()
	{
		logger() << "test_l2_transfer_hex_to_tet " << std::endl;

		using MasterElem = moonolith::Hex27<double>;
		using SlaveElem  = moonolith::Tet10<double>;

		Quadrature3<double> q_rule;
		Gauss::get(6, q_rule);
		// q_rule.points  = { { 0., 0., 0.}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0} };
		// q_rule.weights = { 1./4., 1./4., 1./4., 1./4. };

		MasterElem master;
		SlaveElem slave;

		master.make_reference();
		slave.make_reference();

		master.set_affine(false);

		L2Transfer<MasterElem, SlaveElem> algo;
		algo.set_quadrature(q_rule);

		if(!algo.assemble(master, slave)) {
		    assert(false);
		}

		// algo.describe(logger());
		// algo.mass_matrix().describe(logger());

		assert(approxeq(1./6., algo.intersection_measure(), 1e-5));
	}

	void test_l2_transfer_p0_2D()
	{
		logger() << "test_l2_transfer_p0_2D " << std::endl;

		using MasterElem = moonolith::Tri1<double>;
		using SlaveElem  = moonolith::Tri1<double>;

		Quadrature2<double> q_rule;
		Gauss::get(6, q_rule);
		// q_rule.points  = { { 0., 0., 0.}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0} };
		// q_rule.weights = { 1./4., 1./4., 1./4., 1./4. };

		MasterElem master;
		SlaveElem slave;

		master.make_reference();
		slave.make_reference();

		// master.set_affine(false);

		L2Transfer<MasterElem, SlaveElem> algo;
		algo.set_quadrature(q_rule);

		if(!algo.assemble(master, slave)) {
		    assert(false);
		}

		// algo.describe(logger());
		// algo.mass_matrix().describe(logger());

		assert(approxeq(1./2., algo.intersection_measure(), 1e-5));
	}

	void test_l2_transfer_p0()
	{
		logger() << "test_l2_transfer_p0 " << std::endl;

		using MasterElem = moonolith::Hex1<double>;
		using SlaveElem  = moonolith::Tet1<double>;

		Quadrature3<double> q_rule;
		Gauss::get(6, q_rule);

		MasterElem master;
		SlaveElem slave;

		master.make_reference();
		slave.make_reference();

		L2Transfer<MasterElem, SlaveElem> algo;
		algo.set_quadrature(q_rule);

		if(!algo.assemble(master, slave)) {
		    assert(false);
		}

		// algo.describe(logger());
		// algo.mass_matrix().describe(logger());

		assert(approxeq(1./6., algo.intersection_measure(), 1e-5));
	}

	void test_l2_transfer_polymorphic()
	{
		logger() << "test_l2_transfer_polymorphic " << std::endl;

		using MasterElem      = moonolith::Hex27<double>;
		using SlaveElem       = moonolith::Tet10<double>;
		using PolymorphicElem = moonolith::Elem<double, 3, 3>;

		Quadrature3<double> q_rule;
		Gauss::get(6, q_rule);
		// q_rule.points  = { { 0., 0., 0.}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0} };
		// q_rule.weights = { 1./4., 1./4., 1./4., 1./4. };

		MasterElem master;
		SlaveElem slave;

		master.make_reference();
		slave.make_reference();

		master.set_affine(false);

		L2Transfer<PolymorphicElem, PolymorphicElem> algo;
		algo.set_quadrature(q_rule);

		if(!algo.assemble(master, slave)) {
		    assert(false);
		}

		// algo.describe(logger());
		// algo.mass_matrix().describe(logger());

		assert(approxeq(1./6., algo.intersection_measure(), 1e-5));
	}

	void contact_test()
	{
	    using MasterElem = moonolith::Tri6<double, 3>;
	    using SlaveElem  = moonolith::Tri6<double, 3>;

	    Quadrature2<double> q_rule;
	    Gauss::get(4, q_rule);

	    MasterElem master;
	    SlaveElem slave;

	    master.make_reference();
	    slave.make_reference();

	    ContactMortar<MasterElem, SlaveElem> algo;

	    //always initialize both rules
	    algo.set_quadrature_affine(q_rule);
	    algo.set_quadrature_warped(q_rule);

	    if(algo.assemble(master, slave)) {
	        assert(false);
	    }

	    slave.set_affine(false);

	    if(algo.assemble(master, slave)) {
	        assert(false);
	    }

	    invert_orientation(slave);

	    slave.set_affine(true);

	    if(!algo.assemble(master, slave)) {
	        assert(false);
	    }

	    // logger() << "AFFINE" << std::endl;
	    // logger() << "------------------" << std::endl;
	    // algo.mass_matrix().describe(logger());
	    // logger() << "------------------" << std::endl;
	    // algo.coupling_matrix().describe(logger());
	    // logger() << "------------------" << std::endl;

	    assert(approxeq(0.5, algo.projection_measure(), 1e-5));
	    // assert(approxeq(algo.mass_matrix(), algo.coupling_matrix(), 1e-5));

	    slave.set_affine(false);

	    algo.clear();
	    if(!algo.assemble(master, slave)) {
	        assert(false);
	    }

	    // logger() << "WARPED" << std::endl;
	    // logger() << "------------------" << std::endl;
	    // algo.mass_matrix().describe(logger());
	    // logger() << "------------------" << std::endl;
	    // algo.coupling_matrix().describe(logger());
	    // logger() << "------------------" << std::endl;

	    assert(approxeq(0.5, algo.projection_measure(), 1e-5));
	    // assert(approxeq(algo.mass_matrix(), algo.coupling_matrix(), 1e-5));
	}

	void contact_polymorphic_test()
	{
	    using MasterElem = moonolith::Tri3<double, 3>;
	    using SlaveElem  = moonolith::Quad4<double, 3>;

	    using PolymorphicElem = moonolith::Elem<double, 2, 3>;

	    //dummy quad rule
	    Quadrature2<double> q_rule;
	    q_rule.points  = { { 0., 0.}, {1.0, 0.0}, {0.0, 1.0} };
	    q_rule.weights = { 1./3., 1./3., 1./3.};

	    MasterElem master;
	    SlaveElem slave;

	    master.make_reference();
	    slave.make_reference();

	    ContactMortar<PolymorphicElem, PolymorphicElem> algo;

	    //always initialize both rules
	    algo.set_quadrature_affine(q_rule);
	    algo.set_quadrature_warped(q_rule);

	    if(algo.assemble(master, slave)) {
	        assert(false);
	    }

	    slave.set_affine(false);

	    if(algo.assemble(master, slave)) {
	        assert(false);
	    }

	    invert_orientation(slave);

	    slave.set_affine(true);

	    if(!algo.assemble(master, slave)) {
	        assert(false);
	    }
	    assert(approxeq(0.5, algo.projection_measure(), 1e-5));

	    slave.set_affine(false);

	    algo.clear();
	    if(!algo.assemble(master, slave)) {
	        assert(false);
	    }

	    assert(approxeq(0.5, algo.projection_measure(), 1e-5));
	    // algo.describe(logger());
	}

	void par_contact_test()
	{
		logger() << "par_contact_test\n";

		Communicator comm;

		auto mesh = std::make_shared<Mesh<double, 2>>(comm);

		FunctionSpace<Mesh<double, 2>> space(mesh);

		if(comm.is_root()) {
		    ///////////////////////////////////////////////////

		    mesh->resize(2, 5);

		    //// MASTER ////

		    mesh->point(0) = {0.0, 0.0};
		    mesh->point(1) = {1.0, 0.0};

		    auto &e_m = mesh->elem(0);

		    e_m.type = EDGE2;
		    e_m.block = 1;
		    e_m.global_idx = 0;
		    e_m.nodes = {0, 1};
		    e_m.is_affine = true;

		    //// SLAVE ////
		    mesh->point(2)  = {1.0, 0.1};
		    mesh->point(3)  = {0.0, 0.1};
		    mesh->point(4)  = {0.5, 0.5};

		    auto &e_s = mesh->elem(1);

		    e_s.type = EDGE3;
		    e_s.block = 0;
		    e_s.global_idx = 1;
		    e_s.nodes = {2, 3, 4};
		    e_s.is_affine = false;

		    //// DOFMAP ////

		    space.dof_map().resize(2);

		    auto &dof_m = space.dof_map().dof_object(0);
		    dof_m.block = 1;
		    dof_m.global_idx = 1;
		    dof_m.element_dof = 1;
		    dof_m.dofs = { 0, 1 };
		    dof_m.type = EDGE2;

		    ///////////////////////////////////////////////////

		    auto &dof_s = space.dof_map().dof_object(1);
		    dof_s.block = 0;
		    dof_s.global_idx = 1;
		    dof_s.element_dof = 1;
		    dof_s.dofs = { 2, 3, 4 };
		    dof_s.type = EDGE3;

		    ///////////////////////////////////////////////////

		    space.dof_map().set_n_local_dofs(5);
		} else {
			space.dof_map().set_n_local_dofs(0);
		}

		space.dof_map().set_n_dofs(5);

        mesh->finalize();


		MatlabScripter script;
		script.close_all();
		mesh->draw(script);
		script.save("mesh_contact.m");

		ParContact<double, 2> par_contact(comm, false);
		par_contact.assemble(
			{{1, 0}},
			space,
			std::make_shared<moonolith::SearchRadius<double>>(0.2),
			nullptr
		);
	}


	void test_l2_transfer_lower_dim_2()
	{
		logger() << "test_l2_transfer_lower_dim_2 " << std::endl;

		using MasterElem = moonolith::Edge2<double, 2>;
		using SlaveElem  = moonolith::Edge2<double, 2>;

		MasterElem master;
		SlaveElem slave;

		master.make_reference();
		slave.make_reference();

		auto &p0 = slave.node(0);
		auto &p1 = slave.node(1);

		p0.x = 0.5;
		p0.y = -1.0;

		p1.x = 0.5;
		p1.y = 1.0;


		//Intersection is a point
		LowerDimL2Transfer<MasterElem, SlaveElem> algo;
		// algo.set_quadrature(q_rule);

		if(!algo.assemble(master, slave)) {
		    assert(false);
		}

		// algo.describe(logger());
		// algo.mass_matrix().describe(logger());

		assert(approxeq(1.0, algo.intersection_measure(), 1e-5));
	}


	void test_l2_transfer_lower_dim_3()
	{
		logger() << "test_l2_transfer_lower_dim_3 " << std::endl;

		using MasterElem = moonolith::Tri3<double, 3>;
		using SlaveElem  = moonolith::Tri3<double, 3>;

		MasterElem master;
		SlaveElem slave;

		master.make_reference();
		slave.make_reference();

		for(int i = 0; i < 3; ++i) {
			auto &p = slave.node(i);

			p.z = p.y;
			p.y = 0.5;
		}

		Quadrature1<double> q_rule;
		Gauss::get(2, q_rule);

		//Intersection is a line
		LowerDimL2Transfer<MasterElem, SlaveElem> algo;
		algo.set_quadrature(q_rule);

		if(!algo.assemble(master, slave)) {
		    assert(false);
		}

		assert(approxeq(0.5, algo.intersection_measure(), 1e-5));
	}


	void test_l2_transfer_lower_dim_3_quad()
	{
		logger() << "test_l2_transfer_lower_dim_3_quad " << std::endl;

		using MasterElem = moonolith::Quad4<double, 3>;
		using SlaveElem  = moonolith::Quad4<double, 3>;

		MasterElem master;
		SlaveElem slave;

		master.make_reference();
		slave.make_reference();

		for(int i = 0; i < 4; ++i) {
			auto &p = slave.node(i);

			p.z = p.y;
			p.y = 0.5;
		}

		Quadrature1<double> q_rule;
		Gauss::get(2, q_rule);

		//Intersection is a line
		LowerDimL2Transfer<MasterElem, SlaveElem> algo;
		algo.set_quadrature(q_rule);

		if(!algo.assemble(master, slave)) {
		    assert(false);
		}

		assert(approxeq(1.0, algo.intersection_measure(), 1e-5));

		master.node(0) = { 0.000000000000000013877787807814457, -0.3000000000000001, 0.0};
		master.node(1) = { -0.10000000000000002, -0.30000000000000004, 0};
		master.node(2) = { -0.10000000000000002, -0.40000000000000002, 0};
		master.node(3) = { 0.000000000000000013877787807814457, -0.39999999999999974, 0.0};

		slave.node(0)  = { 0.0000000000000000061232339957367717, -0.3000000000000001, -0.10000000000000009 };
		slave.node(1)  = { 0.0, -0.3000000000000001, 0.0 };
		slave.node(2)  = { 0.0, -0.39999999999999974, 0.0 };
		slave.node(3)  = { 0.0000000000000000061232339957367733, -0.39999999999999986, -0.10000000000000009 };

		// {
		// 	MatlabScripter script;
		// 	script.close_all();
		// 	script.plot_polygon(master.nodes(), "b-");
		// 	script.hold_on();
		// 	script.plot_polygon(slave.nodes(), "r-");

		// 	script.save("polys1.m");
		// }

		algo.clear();
		if(!algo.assemble(master, slave)) {
		    assert(false);
		}

		// algo.describe(logger());
		// algo.mass_matrix().describe(logger());

		assert(approxeq(0.1, algo.intersection_measure(), 1e-5));
	}

	void run_mesh_test()
	{
		std::cout << "running mesh_test" << std::endl;

		test_affine_trafo_2();
		test_affine_trafo_3();
		test_affine_trafo_43();
		test_triangulate();
		test_fe();
		test_elem_shape_simple();
		test_elem_shape();
		test_elem_shape_difficult();
		test_l2_transfer_2();
		test_l2_transfer_3();
		test_l2_transfer_vol2surf2();
		test_l2_transfer_vol2surf3();
		test_l2_transfer_hex_to_tet();
		test_l2_transfer_polymorphic();
		test_l2_transfer_vol2surf2_polymorphic();
		test_l2_transfer_vol2surf3_polymorphic();
		test_l2_transfer_p0();
		test_l2_transfer_p0_2D();
		test_dual_fe();
		contact_test();
		contact_polymorphic_test();
		par_contact_test();
		test_l2_transfer_2_id();

		test_l2_transfer_lower_dim_2();
		test_l2_transfer_lower_dim_3();
		test_l2_transfer_lower_dim_3_quad();

		//global l2 projection
		test_full_l2_transfer_2();
	}

}

