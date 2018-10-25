#include "moonolith_test_intersection.hpp"


#include <cmath>
#include "opencl_adapter.hpp"

#include <vector>
#include <iostream>

#define USE_DOUBLE_PRECISION
#define DEFAULT_TOLLERANCE 1e-12

namespace test_ {
	class Intersector : public moonolith::OpenCLAdapter {
	public:
		//I do not know why the compiler wants this...
		template<typename T>
		inline static T sqrt(const T v) {
			return std::sqrt(v);
		}

		#include "all_kernels.cl"
	};

	typedef test_::Intersector::PMesh Polyhedron;
}


namespace moonolith {

	void intersect_convex_polyhedra_test()
	{
		using namespace test_;

		Polyhedron poly1, poly2;


		poly1.n_elements = 6;
		poly1.n_nodes = 8;
		poly1.n_dims = 3;

		std::vector<int> el_ptr =
		{
		    0, 	//[0]
		    4, 	//[1]
		    8, 	//[2]
		    12, //[3]
		    16, //[4]
		    20, //[5]
		    24 	//[6]
		};

		std::vector<int> el_index = 
		{
		    0, 	//[0]
		    1, 	//[1]
		    5, 	//[2]
		    4, 	//[3]
		    1, 	//[4]
		    2, 	//[5]
		    6, 	//[6]
		    5, 	//[7]
		    3, 	//[8]
		    7, 	//[9]
		    6, 	//[10]
		    2, 	//[11]
		    0, 	//[12]
		    4, 	//[13]
		    7, 	//[14]
		    3, 	//[15]
		    2, 	//[16]
		    1, 	//[17]
		    0, 	//[18]
		    3, 	//[19]
		    6, 	//[20]
		    7, 	//[21]
		    4, 	//[22]
		    5 	//[23]
		};

		std::vector<double>  points = 
		{
		    -0.30000000000000004, 	//[0]
		    -0.30000000000000004, 	//[1]
		    0.30000000000000004, 	//[2]
		    -0.19999999999999996, 	//[3]
		    -0.30000000000000004, 	//[4]
		    0.30000000000000004, 	//[5]
		    -0.19999999999999996, 	//[6]
		    -0.19999999999999996, 	//[7]
		    0.30000000000000004, 	//[8]
		    -0.30000000000000004, 	//[9]
		    -0.19999999999999996, 	//[10]
		    0.30000000000000004, 	//[11]
		    -0.30000000000000004, 	//[12]
		    -0.30000000000000004, 	//[13]
		    0.39999999999999991, 	//[14]
		    -0.19999999999999996, 	//[15]
		    -0.30000000000000004, 	//[16]
		    0.39999999999999991, 	//[17]
		    -0.19999999999999996, 	//[18]
		    -0.19999999999999996, 	//[19]
		    0.39999999999999991, 	//[20]
		    -0.30000000000000004, 	//[21]
		    -0.19999999999999996, 	//[22]
		    0.39999999999999991 	//[23]
		};

		poly1.type = 3;

		std::copy(std::begin(el_ptr),   std::end(el_ptr),   std::begin(poly1.el_ptr));
		std::copy(std::begin(el_index), std::end(el_index), std::begin(poly1.el_index));
		std::copy(std::begin(points),   std::end(points),   std::begin(poly1.points));

		/////////////////////////////////////////

		poly2.n_elements = 6;
		poly2.n_nodes = 8;
		poly2.n_dims = 3;
		
		el_ptr = {
		  0,		//[0]
		  4,		//[1]
		  8,		//[2]
		  12,		//[3]
		  16,		//[4]
		  20,		//[5]
		  24		//[6]
		};

		el_index = {
		  0,		//[0]
		  1,		//[1]
		  5,		//[2]
		  4,		//[3]
		  1,		//[4]
		  2,		//[5]
		  6,		//[6]
		  5,		//[7]
		  3,		//[8]
		  7,		//[9]
		  6,		//[10]
		  2,		//[11]
		  0,		//[12]
		  4,		//[13]
		  7,		//[14]
		  3,		//[15]
		  2,		//[16]
		  1,		//[17]
		  0,		//[18]
		  3,		//[19]
		  6,		//[20]
		  7,		//[21]
		  4,		//[22]
		  5		    //[23]
		};

		points = {
		  -0.22651513583561636,		//[0]
		  -0.22651513583561636,		//[1]
		  0.29887968534141401,		//[2]
		  -0.15241447521870757,		//[3]
		  -0.22651513583561642,		//[4]
		  0.300986262333859,		//[5]
		  -0.15241447521870757,		//[6]
		  -0.15241447521870757,		//[7]
		  0.30309283932630399,		//[8]
		  -0.22651513583561636,		//[9]
		  -0.15241447521870757,		//[10]
		  0.300986262333859,		//[11]
		  -0.26504358749434054,		//[12]
		  -0.26504358749434054,		//[13]
		  0.35174008807660145,		//[14]
		  -0.17834708691207959,		//[15]
		  -0.26504358749434054,		//[16]
		  0.35421713095038032,		//[17]
		  -0.17834708691207959,		//[18]
		  -0.17834708691207959,		//[19]
		  0.35669417382415919,		//[20]
		  -0.26504358749434054,		//[21]
		  -0.17834708691207959,		//[22]
		  0.35421713095038032		//[23]
		};

		poly2.type = 3;

		std::copy(std::begin(el_ptr),   std::end(el_ptr),   std::begin(poly2.el_ptr));
		std::copy(std::begin(el_index), std::end(el_index), std::begin(poly2.el_index));
		std::copy(std::begin(points),   std::end(points),   std::begin(poly2.points));


		std::cout << "-----------------------------\n";
		Intersector::p_mesh_print(&poly1);
		std::cout << "-----------------------------\n";
		Intersector::p_mesh_print(&poly2);
		std::cout << "-----------------------------\n";

		Polyhedron isect;
		bool ok = Intersector::intersect_convex_polyhedra(poly1, poly2, &isect);

		Intersector::p_mesh_print(&isect);
		std::cout << "-----------------------------\n";
		assert(ok);
	}

	void run_test_intersection()
	{
		intersect_convex_polyhedra_test();
	}
}