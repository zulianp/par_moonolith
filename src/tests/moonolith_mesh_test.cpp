#include "moonolith_mesh_test.hpp"
#include "moonolith_affine_transform.hpp"
#include <iostream>

namespace moonolith {

	void test_affine_trafo2()
	{
		using AT2 = moonolith::AffineTransform<double, 2>;
		using Point2 = moonolith::Vector<double, 2>;

		AT2 t;
		make({0., 0.}, {1., 0.}, {0., 1.}, t);

		Point2 p_in(0.1, 0.1);
		Point2 p_out;
		Point2 p_actual;

		t.apply(p_in,  p_out);
		t.apply_inverse(p_out, p_actual);

		assert(approxeq(p_in, p_out, 1e-10));
		assert(approxeq(p_in, p_actual, 1e-10));

		make({0.1, 0.}, {1.1, 0.}, {1.1, 1.}, t);

		t.apply(p_in,  p_out);
		t.apply_inverse(p_out, p_actual);

		Point2 p_trafo(0.3, 0.1);

		assert(approxeq(p_trafo, p_out, 1e-10));
		assert(approxeq(p_in, p_actual, 1e-10));
	}

	void test_affine_trafo3()
	{
		using AT3 = moonolith::AffineTransform<double, 3>;
		using Point3 = moonolith::Vector<double, 3>;

		AT3 t;
		make({0., 0., 0.}, {1., 0., 0.}, {0., 1., 0.}, {0., 0., 1.}, t);

		Point3 p_in(0.1, 0.1, 0.1);
		Point3 p_out;
		Point3 p_actual;

		t.apply(p_in,  p_out);
		t.apply_inverse(p_out, p_actual);

		assert(approxeq(p_in, p_out, 1e-10));
		assert(approxeq(p_in, p_actual, 1e-10));

		make({0.1, 0., 0.}, {1.1, 0., 0.}, {0.1, 1., 0.}, {0.1, 0., 2.}, t);

		t.apply(p_in,  p_out);
		t.apply_inverse(p_out, p_actual);

		assert(!approxeq(p_in, p_out, 1e-10));
		assert(approxeq(p_in, p_actual, 1e-10));
	}
	
	void run_mesh_test()
	{
		std::cout << "running mesh_test" << std::endl;
		test_affine_trafo2();
		test_affine_trafo3();
	}

}

