#include "moonolith_mars_l2_transfer_test.hpp"
#include "moonolith_mars_l2_transfer.hpp"
#include "generation/mars_mesh_generation.hpp"

#include <cassert>

namespace moonolith {

    static void run_mars_l2_transfer_2()
    {
        logger() << "--------------------------------\n";
        logger() << "run_mars_l2_transfer_2" << std::endl;

        Communicator comm;

        Integer res = 2;
        Integer n_ref_master = 6;
        Integer n_ref_slave  = 6;

        mars::Mesh2 mesh_master;

        if(comm.rank() == 0 || comm.is_alone()) {
            read_mesh("../src/external/mars/data/square_2.MFEM", mesh_master);
            mars::Bisection<mars::Mesh2> b(mesh_master);
            b.uniform_refine(res * n_ref_master);
            mesh_master.clean_up();

            mars::write_mesh("mesh_m", mesh_master);
        }

        mars::Mesh2 mesh_slave;

        if(comm.rank() == 1 || comm.is_alone()) {
            read_mesh("../src/external/mars/data/square_2.MFEM", mesh_slave);
            mars::Bisection<mars::Mesh2> b(mesh_slave);
            b.uniform_refine(res * n_ref_slave);
            mesh_slave.clean_up();

            mars::write_mesh("mesh_s", mesh_slave);
        }

        comm.barrier();

        logger() << "n_master " << mesh_master.n_elements() << " n_slave " << mesh_slave.n_elements() << " " << std::endl;

        MarsMeshTransfer<2, 2> transfer(comm);
        if(!transfer.assemble(mesh_master, mesh_slave)) {
            assert(false);
        }

        comm.barrier();
    }

    static void run_mars_l2_transfer_3()
    {
        logger() << "--------------------------------\n";
        logger() << "run_mars_l2_transfer_3" << std::endl;

        Communicator comm;

        Integer base = 1;
        Integer n_ref_master = 5;
        Integer n_ref_slave  = 6;
        
        mars::Mesh3 mesh_master;

        if(comm.rank() == 0 || comm.is_alone()) {
            auto n_master = base * n_ref_master;
            mars::generation::generate_cube(mesh_master, n_master, n_master, n_master);
            mars::write_mesh("mesh_m", mesh_master);
        }

        mars::Mesh3 mesh_slave;

        if(comm.rank() == 1 || comm.is_alone()) {
            auto n_slave = base * n_ref_slave;
            mars::generation::generate_cube(mesh_slave, n_slave, n_slave, n_slave);
            mars::write_mesh("mesh_s", mesh_slave);
        }

        comm.barrier();

        logger() << "n_master " << mesh_master.n_elements() << " n_slave " << mesh_slave.n_elements() << " " << std::endl;

        MarsMeshTransfer<3, 3> transfer(comm);
        if(!transfer.assemble(mesh_master, mesh_slave)) {
            assert(false);
        }

        comm.barrier();
    }

    void run_mars_l2_transfer_test()
    {
        run_mars_l2_transfer_2();
        run_mars_l2_transfer_3();
    }
}
