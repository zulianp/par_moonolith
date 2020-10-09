#include "moonolith_test_interpolation.hpp"
#include "moonolith_elem_node1.hpp"
#include "moonolith_interpolator_impl.hpp"
#include "moonolith_stream_utils.hpp"

namespace moonolith {
    void run_test_interpolation() {
        logger() << "run_test_interpolation" << std::endl;

        using MasterElem = moonolith::Quad4<Real>;
        using SlaveElem1 = moonolith::Node1<Real, 2>;
        using SlaveElem2 = moonolith::Tri3<Real>;

        MasterElem master;
        SlaveElem1 slave1;
        SlaveElem2 slave2;

        master.make_reference();
        slave1.make_reference();
        slave2.make_reference();

        Interpolator<MasterElem, SlaveElem1> interp1;
        assert(interp1.assemble(master, slave1));

        interp1.coupling_matrix().describe(logger());

        Interpolator<MasterElem, SlaveElem2> interp2;
        assert(interp2.assemble(master, slave2));

        interp2.coupling_matrix().describe(logger());
    }
}  // namespace moonolith
