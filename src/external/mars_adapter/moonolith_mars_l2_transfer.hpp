#ifndef MOONOLITH_MARS_L2_TRANSFER_HPP
#define MOONOLITH_MARS_L2_TRANSFER_HPP

#include "par_moonolith_config.hpp"
#include "moonolith_sparse_matrix.hpp"
#include "moonolith_mars_mesh_adapter.hpp"
#include "moonolith_duplicate_intersection_avoidance.hpp"
#include "moonolith_one_master_one_slave_algorithm.hpp"

#include "moonolith_l2_assembler.hpp"
#include "moonolith_keast_quadrature_rule.hpp"
#include "moonolith_gauss_quadrature_rule.hpp"

namespace moonolith {

    template<class MarsElem>
    class MarsMoonolithConverter {
    public:
        //using Type = ...;
    };

    template<Integer Dim>
    class MarsMoonolithConverter<mars::Simplex<Dim, 1>> {
    public:
        using ElemType = moonolith::Segment<double, 1, Dim>;
        using QuadratureType = moonolith::Quadrature1<double>;
    };

    template<Integer Dim>
    class MarsMoonolithConverter<mars::Simplex<Dim, 2>> {
    public:
        using ElemType = moonolith::Triangle<double, 1, Dim>;
        using QuadratureType = moonolith::Quadrature2<double>;
    };

    template<Integer Dim>
    class MarsMoonolithConverter<mars::Simplex<Dim, 3>> {
    public:
        using ElemType = moonolith::Tetrahedron<double, 1, Dim>;
        using QuadratureType = moonolith::Quadrature3<double>;
    };

    ////////////////////////////////////////////////////////////

    template<Integer Dim, Integer ManifoldDim>
    class MarsMeshTransfer {
    public:
        using MeshT      = mars::Mesh<Dim, ManifoldDim>;
        using AlgorithmT = moonolith::OneMasterOneSlaveAlgorithm<Dim, MeshT>;
        using Adapter    = typename AlgorithmT::Adapter;

        using Converter = MarsMoonolithConverter<mars::Simplex<Dim, ManifoldDim>>;

        using Elem = typename Converter::ElemType;
        using QuadratureT = typename Converter::QuadratureType;
        using L2TransferT = moonolith::L2Transfer<Elem, Elem>;
        
        class LocalAssembler {
        public:

            inline bool operator()(const Adapter &master, const Adapter &slave)
            {
                auto &e_m = master.elem();
                auto &e_s = slave.elem();

                auto &m_m = master.collection();
                auto &m_s = slave.collection();

                make(m_m, e_m, master_elem);
                make(m_s, e_s, slave_elem);

                if(algo.assemble(master_elem, slave_elem)) {
                    return true;
                } else {
                    return false;
                }
            }

            LocalAssembler()
            {
                Gauss::get(2, q_rule);
                algo.set_quadrature(q_rule);
            }

            QuadratureT q_rule;
            L2TransferT algo;
            Elem master_elem, slave_elem;
        };

        MarsMeshTransfer(Communicator &comm) : comm(comm) {}

        bool assemble(
            const MeshT &mesh_master,
            const MeshT &mesh_slave)
        {
            double elapsed = MPI_Wtime();

            AlgorithmT algo(comm, moonolith::make_unique<CollectionManager<MeshT>>());
            
            algo.init_simple(
                mesh_master,
                mesh_slave,
                0.0
            );

            elapsed = MPI_Wtime() - elapsed;
            logger() << "init: " << elapsed  << std::endl;

            ////////////////////////////////////////////////////
            /////////////////// pair-wise method ///////////////////////
            elapsed = MPI_Wtime();
            
            LocalAssembler assembler;
            algo.compute([&](const Adapter &master, const Adapter &slave) -> bool {
                if(assembler(master, slave)) {
                    return true;
                }

                return false;
            });

            double vol = assembler.algo.intersection_area();
            
            comm.all_reduce(&vol, 1, MPISum());

            elapsed = MPI_Wtime() - elapsed;
            logger() << "time MarsMeshTransfer::assemble: " << elapsed  << std::endl;
            logger() << "vol " << vol << std::endl;
            return vol > 0.0;
        }

        Communicator &comm;
    };

}

#endif //MOONOLITH_MARS_L2_TRANSFER_HPP
