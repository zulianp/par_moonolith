#include "moonolith_test_intersection.hpp"
#include "moonolith_build_quadrature.hpp"
#include "moonolith_convex_decomposition.hpp"
#include "moonolith_elem_hexahedron.hpp"
#include "moonolith_elem_polymorphic.hpp"
#include "moonolith_elem_tetrahedron.hpp"
#include "moonolith_graham_scan.hpp"
#include "moonolith_intersect_polyhedra.hpp"
#include "moonolith_intersect_polyhedra_impl.hpp"
#include "moonolith_matlab_scripter.hpp"

#include <cmath>
#include "opencl_adapter.hpp"

#include <fstream>
#include <iostream>
#include <vector>

#define MOONOLITH_HAVE_DOUBLE_PRECISION
#define DEFAULT_TOLLERANCE 1e-12

namespace test_ {
    class Intersector : public moonolith::OpenCLAdapter {
    public:
        // I do not know why the compiler wants this...
        template <typename T>
        inline static T sqrt(const T v) {
            return std::sqrt(v);
        }

#include "all_kernels.cl"
    };

    typedef test_::Intersector::PMesh CPolyhedron;
}  // namespace test_

static const int repeat_test = 1;
// static const int repeat_test = 1000000;

namespace moonolith {

    template <typename Int, typename T>
    void make_polyhedron_1(Storage<Int> &el_ptr, Storage<Int> &el_index, Storage<Vector<T, 3>> &points) {
        using Point = moonolith::Vector<T, 3>;

        el_ptr.resize(7);
        el_ptr[0] = 0;
        el_ptr[1] = 4;
        el_ptr[2] = 8;
        el_ptr[3] = 12;
        el_ptr[4] = 16;
        el_ptr[5] = 20;
        el_ptr[6] = 24;

        el_index.resize(24);
        el_index[0] = 0;
        el_index[1] = 1;
        el_index[2] = 5;
        el_index[3] = 4;
        el_index[4] = 1;
        el_index[5] = 2;
        el_index[6] = 6;
        el_index[7] = 5;
        el_index[8] = 3;
        el_index[9] = 7;
        el_index[10] = 6;
        el_index[11] = 2;
        el_index[12] = 0;
        el_index[13] = 4;
        el_index[14] = 7;
        el_index[15] = 3;
        el_index[16] = 2;
        el_index[17] = 1;
        el_index[18] = 0;
        el_index[19] = 3;
        el_index[20] = 6;
        el_index[21] = 7;
        el_index[22] = 4;
        el_index[23] = 5;

        points.resize(8);
        points[0] = {-0.30000000000000004, -0.30000000000000004, 0.30000000000000004};
        points[1] = {-0.19999999999999996, -0.30000000000000004, 0.30000000000000004};
        points[2] = {-0.19999999999999996, -0.19999999999999996, 0.30000000000000004};
        points[3] = {-0.30000000000000004, -0.19999999999999996, 0.30000000000000004};
        points[4] = {-0.30000000000000004, -0.30000000000000004, 0.39999999999999991};
        points[5] = {-0.19999999999999996, -0.30000000000000004, 0.39999999999999991};
        points[6] = {-0.19999999999999996, -0.19999999999999996, 0.39999999999999991};
        points[7] = {-0.30000000000000004, -0.19999999999999996, 0.39999999999999991};
    }

    template <typename Int, typename T>
    void make_polyhedron_2(Storage<Int> &el_ptr, Storage<Int> &el_index, Storage<Vector<T, 3>> &points) {
        using Point = moonolith::Vector<T, 3>;

        el_ptr.resize(7);

        el_ptr[0] = 0;
        el_ptr[1] = 4;
        el_ptr[2] = 8;
        el_ptr[3] = 12;
        el_ptr[4] = 16;
        el_ptr[5] = 20;
        el_ptr[6] = 24;

        el_index.resize(24);
        el_index[0] = 0;
        el_index[1] = 1;
        el_index[2] = 5;
        el_index[3] = 4;
        el_index[4] = 1;
        el_index[5] = 2;
        el_index[6] = 6;
        el_index[7] = 5;
        el_index[8] = 3;
        el_index[9] = 7;
        el_index[10] = 6;
        el_index[11] = 2;
        el_index[12] = 0;
        el_index[13] = 4;
        el_index[14] = 7;
        el_index[15] = 3;
        el_index[16] = 2;
        el_index[17] = 1;
        el_index[18] = 0;
        el_index[19] = 3;
        el_index[20] = 6;
        el_index[21] = 7;
        el_index[22] = 4;
        el_index[23] = 5;

        points.resize(8);
        points[0] = {-0.22651513583561636, -0.22651513583561636, 0.29887968534141401};
        points[1] = {-0.15241447521870757, -0.22651513583561642, 0.300986262333859};
        points[2] = {-0.15241447521870757, -0.15241447521870757, 0.30309283932630399};
        points[3] = {-0.22651513583561636, -0.15241447521870757, 0.300986262333859};
        points[4] = {-0.26504358749434054, -0.26504358749434054, 0.35174008807660145};
        points[5] = {-0.17834708691207959, -0.26504358749434054, 0.35421713095038032};
        points[6] = {-0.17834708691207959, -0.17834708691207959, 0.35669417382415919};
        points[7] = {-0.26504358749434054, -0.17834708691207959, 0.35421713095038032};
    }

    void intersect_convex_polyhedra_test() {
        using namespace test_;

        CPolyhedron poly1, poly2;

        poly1.n_elements = 6;
        poly1.n_nodes = 8;
        poly1.n_dims = 3;

        Storage<int> el_ptr = {
            0,   //[0]
            4,   //[1]
            8,   //[2]
            12,  //[3]
            16,  //[4]
            20,  //[5]
            24   //[6]
        };

        Storage<int> el_index = {
            0,  //[0]
            1,  //[1]
            5,  //[2]
            4,  //[3]
            1,  //[4]
            2,  //[5]
            6,  //[6]
            5,  //[7]
            3,  //[8]
            7,  //[9]
            6,  //[10]
            2,  //[11]
            0,  //[12]
            4,  //[13]
            7,  //[14]
            3,  //[15]
            2,  //[16]
            1,  //[17]
            0,  //[18]
            3,  //[19]
            6,  //[20]
            7,  //[21]
            4,  //[22]
            5   //[23]
        };

        Storage<Real> points = {
            -0.30000000000000004,  //[0]
            -0.30000000000000004,  //[1]
            0.30000000000000004,   //[2]
            -0.19999999999999996,  //[3]
            -0.30000000000000004,  //[4]
            0.30000000000000004,   //[5]
            -0.19999999999999996,  //[6]
            -0.19999999999999996,  //[7]
            0.30000000000000004,   //[8]
            -0.30000000000000004,  //[9]
            -0.19999999999999996,  //[10]
            0.30000000000000004,   //[11]
            -0.30000000000000004,  //[12]
            -0.30000000000000004,  //[13]
            0.39999999999999991,   //[14]
            -0.19999999999999996,  //[15]
            -0.30000000000000004,  //[16]
            0.39999999999999991,   //[17]
            -0.19999999999999996,  //[18]
            -0.19999999999999996,  //[19]
            0.39999999999999991,   //[20]
            -0.30000000000000004,  //[21]
            -0.19999999999999996,  //[22]
            0.39999999999999991    //[23]
        };

        poly1.type = 3;

        std::copy(std::begin(el_ptr), std::end(el_ptr), std::begin(poly1.el_ptr));
        std::copy(std::begin(el_index), std::end(el_index), std::begin(poly1.el_index));
        std::copy(std::begin(points), std::end(points), std::begin(poly1.points));

        /////////////////////////////////////////

        poly2.n_elements = 6;
        poly2.n_nodes = 8;
        poly2.n_dims = 3;

        el_ptr = {
            0,   //[0]
            4,   //[1]
            8,   //[2]
            12,  //[3]
            16,  //[4]
            20,  //[5]
            24   //[6]
        };

        el_index = {
            0,  //[0]
            1,  //[1]
            5,  //[2]
            4,  //[3]
            1,  //[4]
            2,  //[5]
            6,  //[6]
            5,  //[7]
            3,  //[8]
            7,  //[9]
            6,  //[10]
            2,  //[11]
            0,  //[12]
            4,  //[13]
            7,  //[14]
            3,  //[15]
            2,  //[16]
            1,  //[17]
            0,  //[18]
            3,  //[19]
            6,  //[20]
            7,  //[21]
            4,  //[22]
            5   //[23]
        };

        points = {
            -0.22651513583561636,  //[0]
            -0.22651513583561636,  //[1]
            0.29887968534141401,   //[2]
            -0.15241447521870757,  //[3]
            -0.22651513583561642,  //[4]
            0.300986262333859,     //[5]
            -0.15241447521870757,  //[6]
            -0.15241447521870757,  //[7]
            0.30309283932630399,   //[8]
            -0.22651513583561636,  //[9]
            -0.15241447521870757,  //[10]
            0.300986262333859,     //[11]
            -0.26504358749434054,  //[12]
            -0.26504358749434054,  //[13]
            0.35174008807660145,   //[14]
            -0.17834708691207959,  //[15]
            -0.26504358749434054,  //[16]
            0.35421713095038032,   //[17]
            -0.17834708691207959,  //[18]
            -0.17834708691207959,  //[19]
            0.35669417382415919,   //[20]
            -0.26504358749434054,  //[21]
            -0.17834708691207959,  //[22]
            0.35421713095038032    //[23]
        };

        poly2.type = 3;

        std::copy(std::begin(el_ptr), std::end(el_ptr), std::begin(poly2.el_ptr));
        std::copy(std::begin(el_index), std::end(el_index), std::begin(poly2.el_index));
        std::copy(std::begin(points), std::end(points), std::begin(poly2.points));

        // std::cout << "-----------------------------\n";
        // Intersector::p_mesh_print(&poly1);
        // std::cout << "-----------------------------\n";
        // Intersector::p_mesh_print(&poly2);
        // std::cout << "-----------------------------\n";

        CPolyhedron isect;

        for (int i = 0; i < repeat_test; ++i) {
            bool ok = Intersector::intersect_convex_polyhedra(poly1, poly2, &isect);
            assert(ok);
        }

        // Intersector::p_mesh_print(&isect);
        // std::cout << "-----------------------------\n";
    }

    void test_convex_aux(Storage<Polyhedron<Real>> &polys) {
        // MatlabScripter script;
        // script.close_all();
        for (std::size_t i = 0; i < polys.size(); ++i) {
            const auto &p = polys[i];
            // script.plot(p);
            // script.axis_equal();
            // script.wait_for_button_press();

            auto v = moonolith::measure(p);
            assert(v > 0.);

            if (!p.valid()) {
                assert(false);
            }
        }

        // script.save("convex_decomp.m");
    }

    static void plot_case(const moonolith::Polyhedron<Real> &p1, const moonolith::Polyhedron<Real> &p2) {
        MatlabScripter script;
        script.close_all();
        script.hold_on();
        script.plot(p1, true);
        script.plot(p2, true);
        script.save("bug_isect.m");
    }

    static void plot_case(const moonolith::Polyhedron<Real> &p1,
                          const moonolith::Polyhedron<Real> &p2,
                          const moonolith::Polyhedron<Real> &isect) {
        MatlabScripter script;
        script.close_all();
        script.hold_on();
        script.plot(p1, true);
        script.plot(p2, true);
        script.plot(isect, false);
        script.save("bug_isect.m");
    }

    void oop_convex_decomposition_test() {
        using Point = moonolith::Vector<Real, 3>;
        std::array<Point, 10> points;
        Reference<Tet10<Real>>::points(points);

        Storage<Polyhedron<Real>> polys;
        ConvexDecomposition<Real, 3>::decompose_tet10(points, polys);
        test_convex_aux(polys);
    }

    void oop_convex_decomposition_hex_test() {
        Hex1<Real> hex1;
        hex1.make_reference();

        Polyhedron<Real> poly1;
        make(hex1, poly1);

        assert(poly1.valid());

        using Point = moonolith::Vector<Real, 3>;
        std::array<Point, 27> points;
        Reference<Hex27<Real>>::points(points);

        Storage<Polyhedron<Real>> polys;
        ConvexDecomposition<Real, 3>::decompose_hex27(points, polys);
        test_convex_aux(polys);
    }

    void oop_intersect_convex_polyhedra_with_halfspace_test() {
        moonolith::Polyhedron<Real> p1, p2, result;
        moonolith::HPolytope<Real, 3> h_poly;

        make_polyhedron_1(p1.el_ptr, p1.el_index, p1.points);
        make_polyhedron_2(p2.el_ptr, p2.el_index, p2.points);

        h_poly.make(p2);

        moonolith::Polyhedron<Real> in = p1;

        // MatlabScripter script;
        // script.close_all();
        // script.plot(in);
        // script.axis_equal();
        // script.save("poly.m");

        for (std::size_t i = 0; i < h_poly.half_spaces.size();
             // i < 2;
             ++i) {
            auto ret = intersect_convex_polyhedra_with_halfspace(in, h_poly.half_spaces[i], result);
            assert(ret > 0);

            std::cout << ret << std::endl;

            if (ret == IntersectPolyhedronWithHalfSpace<Real>::INTERSECTED) {
                in = result;
            }
        }

        plot_case(p1, p2, result);

        assert(result.n_elements() == 7);
        assert(result.n_nodes() == 10);
    }

    void oop_intersect_convex_polyhedra_test() {
        using Vector3 = moonolith::Vector<Real, 3>;

        moonolith::Polyhedron<Real> p1, p2, result;

        make_polyhedron_1(p1.el_ptr, p1.el_index, p1.points);
        make_polyhedron_2(p2.el_ptr, p2.el_index, p2.points);

        IntersectConvexPolyhedra<Real> icp;  // this has an optimized memory re-allocation strategy
        for (int i = 0; i < repeat_test; ++i) {
            // bool ok = moonolith::intersect_convex_polyhedra(p1, p2, result); //This is slower than
            bool ok = icp.apply(p1, p2, result);  // this

            assert(ok);
            assert(result.n_elements() == 7);
            assert(result.n_nodes() == 10);
        }
    }

    void graham_scan_test() {
        Storage<Integer> order;
        GrahamScan<Real> graham;
        Polygon<Real, 2> p, hull;

        p.points = {{0, 0}, {0.0015, -0.0430}, {1.8168, -0.5624}, {1.8468, 0.5461}, {0.0383, -0.2600}};

        graham.apply(p.points, order);

        print(order, std::cout);

        p.points = {{-0.2000, -0.2650},
                    {-0.2000, -0.2000},
                    {-0.2650, -0.2000},
                    {-0.2650, -0.2650},
                    {-0.2650, -0.2523},
                    {-0.2650, -0.2131},
                    {-0.2650, -0.2596},
                    {-0.2000, -0.2650}};

        graham.apply(p.points, hull.points);

        assert(is_ccw(hull));

        Polygon<Real, 3> p3, hull3;

        p3.points = {{-0.2650, -0.2000, 0.3536},
                     {-0.2268, -0.2000, 0.3000},
                     {-0.2650, -0.2523, 0.3521},
                     {-0.2650, -0.2131, 0.3532},
                     {-0.2273, -0.2273, 0.3000},
                     {-0.2650, -0.2596, 0.3519},
                     {-0.2650, -0.2000, 0.3536}};

        RotatePointsToXYPlane<Real> rotate;
        rotate.apply(p3.points, {-0.8142, 0.0166, -0.5803}, p.points);
        MapToSphere<Real, 2>::apply(p.points);
        graham.apply(p.points, hull.points);

        assert(is_ccw(hull));

        p3.points = {{-0.0094, -0.0073, -0.0262},
                     {-0.0094, -0.0075, -0.0260},
                     {-0.0093, -0.0076, -0.0257},
                     {-0.0091, -0.0072, -0.0260},
                     {-0.0093, -0.0075, -0.0258},
                     {-0.0094, -0.0074, -0.0261},
                     {-0.0094, -0.0073, -0.0262}};

        rotate.apply(p3.points, {-0.1890, 0.1890, 0.1890}, p.points);
        MapToSphere<Real, 2>::apply(p.points);
        graham.apply(p.points, hull.points);

        assert(is_ccw(hull));

        p3.points = {{-0.0091828773067457996, -0.0077046331502902765, -0.026098547041098097},
                     {-0.009430673682427065, -0.0074145373371646093, -0.026124902851513723},
                     {-0.0092813076655166703, -0.0075990588703630721, -0.02569056735535117},
                     {-0.0094004501340267526, -0.0074518744477395623, -0.026037016997945587},
                     {-0.0093304898573554357, -0.0075383009173034124, -0.025833582293665197}};

        rotate.apply(p3.points, {-0.75960624461057991, -0.65021005885865413, -0.015007748253390199}, p.points);
        MapToSphere<Real, 2>::apply(p.points);
        graham.apply(p.points, hull.points);

        assert(is_ccw(hull));

        p3.points = {{-0.0093, -0.0076, -0.0257},
                     {-0.0094, -0.0075, -0.0260},
                     {-0.0094, -0.0074, -0.0261},
                     {-0.0092, -0.0077, -0.0261},
                     {-0.0093, -0.0075, -0.0258},
                     {-0.0093, -0.0076, -0.0257}};

        rotate.apply(p3.points, {0.0439, -0.0219, -0.0219}, p.points);
        MapToSphere<Real, 2>::apply(p.points);
        graham.apply(p.points, hull.points);

        assert(is_ccw(hull));

        {
            MatlabScripter script;
            script.close_all();

            script.plot(hull, "r*-");
            script.enumerate(hull.points);

            script.save("graham.m");
        }

        {
            MatlabScripter script;
            script.close_all();

            script.plot(p, "g*-");
            script.enumerate(p.points);

            script.save("graham_in.m");
        }

        print(order, std::cout);
    }

    void oop_intersect_convex_polyhedra_test_2() {
        moonolith::Polyhedron<Real> p1, p2, result;

        p1.el_ptr = {0, 3, 6, 9, 12};
        p1.el_index = {0, 2, 1, 0, 3, 2, 0, 1, 3, 1, 2, 3};
        p1.points = {{-0.0000052915374908479862, -0.009353109635412693, 0.0046137399040162563},
                     {-0.001859034295193851, -0.010618886910378933, 0.0053355623967945576},
                     {0.00039854043279774487, -0.010933933779597282, 0.0046588876284658909},
                     {-0.00041067117126658559, -0.011335679329931736, 0.0059056836180388927}};

        p1.type = 2;

        p2 = p1;
        p2.points = {{-0.00049920539306739587, -0.010735264158190042, 0.004560105125175096},
                     {-0.00054776940338993726, -0.010478816300962493, 0.00452750260369395},
                     {-0.0007500504266989682, -0.010723795892132397, 0.0047472852311625322},
                     {-0.00056532768399013072, -0.010733213493140067, 0.0048106333763011299}};

        // plot_case(p1, p2);
        bool intersected;
        intersected = moonolith::intersect_convex_polyhedra(p1, p2, result);
        assert(!intersected);

        p1.points = {{-0.0091020790860056877, -0.0029834203887730837, -0.0078517710790038109},
                     {-0.0090176407247781754, -0.004971945658326149, -0.0085350228473544121},
                     {-0.010637923143804073, -0.0035409634001553059, -0.0078661171719431877},
                     {-0.010200618766248226, -0.004068759735673666, -0.0095903268083930016}};

        p2.points = {{-0.0097743707541887853, -0.0037713370798588969, -0.0090200884232420307},
                     {-0.0099287146027656932, -0.0033954396953150036, -0.0085722698476305668},
                     {-0.010048163527408574, -0.0037762604172237586, -0.0090804790124927366},
                     {-0.009975847849733677, -0.0039878155684308038, -0.0084373780699560919}};

        // plot_case(p1, p2);
        intersected = moonolith::intersect_convex_polyhedra(p1, p2, result);
        assert(intersected);

        p1.points = {{-0.00038958055665716529, 0.00069189077476039529, 0.002243520226329565},
                     {-0.0022000723984092474, 0.00040463369805365801, 0.0021782456897199154},
                     {-0.00082492706133052707, -0.00015399423136841506, 0.00026582085411064327},
                     {-0.00085747335106134415, -0.0018696390325203538, 0.0015599874313920736}};

        p2.points = {{-0.00058614232246077911, -0.00033644188340388334, 0.0020707077830150467},
                     {-0.00073749945967365924, -0.0004242830312003038, 0.0020706103130259091},
                     {-0.0009107468457039275, -0.00018522693045107158, 0.0020882583390361997},
                     {-0.00084766076951022732, -0.00026165796852735076, 0.0017746468281863255}};

        // plot_case(p1, p2);
        intersected = moonolith::intersect_convex_polyhedra(p1, p2, result);
        assert(intersected);

        p1.points = {{-0.010371915996074677, -0.0073180706240236759, -0.025658575817942619},
                     {-0.0092077143490314483, -0.006968300323933363, -0.025313040241599083},
                     {-0.0095449443906545639, -0.0083124013617634773, -0.025555862113833427},
                     {-0.0089649595320224761, -0.0073388349264860153, -0.026425173506140709}};

        p2.points = {{-0.0087338943851261868, -0.0066872332746404761, -0.02633454665969796},
                     {-0.0095377764005812674, -0.0072822263994270584, -0.026436342583201627},
                     {-0.008664600014282528, -0.008302090495320569, -0.026445960405798174},
                     {-0.0091090016761713275, -0.0078119196401080062, -0.02518952562630121}};

        // plot_case(p1, p2);
        intersected = moonolith::intersect_convex_polyhedra(p1, p2, result);
        assert(intersected);
    }

    void oop_intersect_cubes_test() {
        using Vector3 = moonolith::Vector<Real, 3>;
        moonolith::Polyhedron<Real> p1, p2, result;

        make_cube({0., 0., 0.}, {1., 0.9, 1.}, p1);
        make_cube({0.0, 0., 0.1}, {0.9, 1., 1.}, p2);

        p1.fix_ordering();
        p2.fix_ordering();

        // plot_case(p1, p2);
        bool ok = moonolith::intersect_convex_polyhedra(p1, p2, result);

        assert(ok);
        assert(result.n_nodes() == 8);
        assert(result.n_elements() == 6);

        const auto vol = moonolith::measure(result);
        assert(std::abs(vol - static_cast<Real>(0.9 * 0.9 * 0.9)) < 1e-6);
    }

    void test_quadrature_2() {
        using Polygon2 = moonolith::Polygon<Real, 2>;
        BuildQuadrature<Polygon2> build_q;

        Quadrature2<Real> in_q;
        Quadrature2<Real> out_q;
        Polygon2 p1, p2;
        build_q.apply(in_q, p1, p2, out_q);
    }

    void test_quadrature_3() {
        using Polyhedron = moonolith::Polyhedron<Real>;
        BuildQuadrature<Polyhedron> build_q;

        Quadrature3<Real> in_q;
        in_q.points.push_back({0.5, 0.5, 0.5});
        in_q.weights.push_back(1.);

        Quadrature3<Real> out_q;
        Polyhedron p1, p2;

        make_cube({0., 0., 0.}, {1., 1., 1.}, p1);
        make_cube({0., 0., 0.1}, {0.9, 0.9, 1.}, p2);

        assert(p1.valid());
        assert(p2.valid());

        bool ok = build_q.apply(in_q, p1, p2, out_q);
        assert(ok);

        Real vol = 0.;
        for (auto w : out_q.weights) {
            vol += w;
        }

        Polyhedron isect;
        ok = moonolith::intersect_convex_polyhedra(p1, p2, isect);
        assert(ok);
        const auto vol_isect = moonolith::measure(isect);

        p1.save_obj("p1.obj");
        p2.save_obj("p2.obj");
        isect.save_obj("isect.obj");

        assert(isect.n_elements() == 6);
        assert(approxeq(vol_isect, static_cast<Real>(0.9 * 0.9 * 0.9), static_cast<Real>(1e-8)));
        assert(approxeq(vol, static_cast<Real>(0.9 * 0.9 * 0.9), static_cast<Real>(1e-8)));
    }

    void test_quadrature_23() {
        using Polygon3 = moonolith::Polygon<Real, 3>;
        using Polyhedron = moonolith::Polyhedron<Real>;
        BuildQuadrature<Polygon3, Polyhedron> build_q;

        Quadrature2<Real> in_q;
        in_q.points.push_back({0.1767, 0.1767});
        in_q.weights.push_back(1.);

        Quadrature3<Real> out_q;

        Polygon3 p1;
        Polyhedron p2;

        make_quad<Real, 3>({0., 0., 0.}, {1., 0., 1.}, {1., 1., 1.}, {0., 1., 0.}, p1);

        make_cube({0.0, 0.0, 0.0}, {1., 1., 1.}, p2);

        bool ok = build_q.apply(in_q, p1, p2, out_q);
        assert(ok);
        assert(out_q.n_points() == 2);

        auto a = p1.area();
        auto b = out_q.weights[0] + out_q.weights[1];

        assert(approxeq(a, b, static_cast<Real>(1e-8)));

        make_cube({0.0, 0.0, 0.0}, {0.5, 0.5, 0.5}, p2);

        ok = build_q.apply(in_q, p1, p2, out_q);
        assert(ok);
        assert(out_q.n_points() == 2);

        // 1/4 of the area
        a = 0.25 * p1.area();
        b = out_q.weights[0] + out_q.weights[1];

        assert(approxeq(a, b, static_cast<Real>(1e-8)));
    }

    void test_point_intersection_2() {
        using Polygon2 = moonolith::Polygon<Real, 2>;
        using HPolytope2 = moonolith::HPolytope<Real, 2>;
        using Point2 = moonolith::Vector<Real, 2>;

        Polygon2 p1;
        make_quad<Real, 2>({0., 0.}, {1., 0.}, {1., 1.}, {0., 1.}, p1);

        Point2 p2(0.5, 0.5);

        HPolytope2 h;
        h.make(p1);

        assert(h.contains(p2));
    }

    void test_point_intersection_3() {
        using Polyhedron = moonolith::Polyhedron<Real>;
        using HPolytope3 = moonolith::HPolytope<Real, 3>;
        using Point3 = moonolith::Vector<Real, 3>;

        Polyhedron p1;
        make_cube({0.0, 0.0, 0.0}, {1., 1., 1.}, p1);

        Point3 p2(0.5, 0.5, 0.5);

        HPolytope3 h;
        h.make(p1);

        assert(h.contains(p2));
    }

    void run_test_intersection() {
        graham_scan_test();

        intersect_convex_polyhedra_test();

        oop_intersect_cubes_test();
        oop_intersect_convex_polyhedra_with_halfspace_test();
        oop_intersect_convex_polyhedra_test();

        test_quadrature_2();
        test_quadrature_3();
        test_quadrature_23();
        test_point_intersection_2();
        test_point_intersection_3();

        // oop_convex_decomposition_test();
        oop_convex_decomposition_hex_test();
        oop_intersect_convex_polyhedra_test_2();
    }
}  // namespace moonolith
