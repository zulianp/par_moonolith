#ifndef MOONOLITH_PAR_L2_TRANSFER_HPP
#define MOONOLITH_PAR_L2_TRANSFER_HPP

#include "par_moonolith_config.hpp"
#include "moonolith_sparse_matrix.hpp"
#include "moonolith_duplicate_intersection_avoidance.hpp"
#include "moonolith_one_master_one_slave_algorithm.hpp"
#include "moonolith_single_collection_one_master_one_slave_algorithm.hpp"

#include "moonolith_l2_assembler.hpp"
#include "moonolith_keast_quadrature_rule.hpp"
#include "moonolith_gauss_quadrature_rule.hpp"
#include "moonolith_function_space.hpp"
#include "moonolith_collection_manager.hpp"

#include <vector>
#include <tuple>

#include <mpi.h>

namespace moonolith {

    class MatrixBuffers {
    public:
        MatrixBuffers(Communicator &comm)
        : B(comm), D(comm), Q(comm)
        {}

        SparseMatrix<double> B, D, Q;
    };

    template<class MasterElem, class SlaveElem>
    class LocalL2Assembler {
    public:
        using T              = typename SlaveElem::T;
        static const int Dim = SlaveElem::Dim;

        using QuadratureT = moonolith::Quadrature<T, Dim>;
        using L2TransferT = moonolith::L2Transfer<MasterElem, SlaveElem>;

        template<class Elem>
        static int order_of_quadrature(const Elem &e)
        {
            if(e.is_simplex()) {
                return e.order();
            } else {
                return e.order() * Dim;
            }
        }

        void init_quadrature()
        {
            int master_order = order_of_quadrature(*master_elem);
            int slave_order  = order_of_quadrature(*slave_elem);

            if(slave_elem->is_affine()) {
                Gauss::get(master_order + slave_elem->order(), q_rule);
            } else {
                //assumes tensor product
                Gauss::get(master_order + slave_order + (slave_order - 1) * 2, q_rule);
            }

            algo.set_quadrature(q_rule);
        }

        template<class ElemAdapter>
        inline bool operator()(const ElemAdapter &master, const ElemAdapter &slave)
        {
            auto &e_m = master.elem();
            auto &e_s = slave.elem();

            auto &m_m = master.collection();
            auto &m_s = slave.collection();

            auto &dof_m = m_m.dof_map().dofs(master.element_handle());
            auto &dof_s = m_s.dof_map().dofs(slave.element_handle());

            make(m_m, e_m, master_elem);
            make(m_s, e_s, slave_elem);

            init_quadrature();
           
            if(algo.assemble(*master_elem, *slave_elem)) {
                uint n_dofs_master = dof_m.size();
                uint n_dofs_slave  = dof_s.size();

                const auto &B_e = algo.coupling_matrix();
                const auto &D_e = algo.mass_matrix();
                const auto &Q_e = algo.transformation();

                for(uint i = 0; i < n_dofs_slave; ++i) {
                    for(uint j = 0; j < n_dofs_master; ++j) {
                        buffers.B.add(dof_s[i], dof_m[j], B_e(i, j));
                    }

                    for(uint j = 0; j < n_dofs_slave; ++j) {
                        buffers.D.add(dof_s[i], dof_s[j], D_e(i, j));

                        auto Q_val = Q_e(i, j);

                        if(std::abs(Q_val) > 1e-15) {
                            buffers.Q.set(dof_s[i], dof_s[j], Q_val);
                        }
                    }
                }

                return true;
            } else {
                return false;
            }
        }

        void clear()
        {
            algo.clear();
        }

        LocalL2Assembler(MatrixBuffers &buffers)
        : buffers(buffers)
        {}

        QuadratureT q_rule;
        L2TransferT algo;
        std::shared_ptr<MasterElem> master_elem;
        std::shared_ptr<SlaveElem>  slave_elem;
        MatrixBuffers &buffers;
    };

    template<typename T, Integer CoDim, Integer MasterDim = CoDim, Integer SlaveDim = CoDim>
    class ParL2Transfer {
    public:
        using MeshT  = moonolith::Mesh<T, CoDim>;
        using SpaceT = moonolith::FunctionSpace<MeshT>;

        using SpaceAlgorithmT       = moonolith::OneMasterOneSlaveAlgorithm<CoDim, SpaceT>;
        using SingleSpaceAlgorithmT = moonolith::SingleCollectionOneMasterOneSlaveAlgorithm<CoDim, SpaceT>;

        using ElemAdapter        = typename SpaceAlgorithmT::Adapter;
        using SingleElemAdapter  = typename SingleSpaceAlgorithmT::Adapter;

        using MasterElem        = moonolith::Elem<T, MasterDim, CoDim>;
        using SlaveElem         = moonolith::Elem<T, SlaveDim,  CoDim>;
    
        ParL2Transfer(Communicator &comm) : comm(comm), buffers(comm), local_assembler(buffers) {}

        bool assemble(
            const SpaceT &mesh_master,
            const SpaceT &mesh_slave)
        {
            double elapsed = MPI_Wtime();

            SpaceAlgorithmT algo(comm, moonolith::make_unique<CollectionManager<SpaceT>>(comm));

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

            local_assembler.clear();

            algo.compute([&](const ElemAdapter &master, const ElemAdapter &slave) -> bool {
                if(local_assembler(master, slave)) {
                    return true;
                }

                return false;
            });

            double vol = local_assembler.algo.intersection_measure();

            comm.all_reduce(&vol, 1, MPISum());

            double sum_mat_B = buffers.B.sum();
            double sum_mat_D = buffers.D.sum();

            elapsed = MPI_Wtime() - elapsed;
            logger() << "time ParL2Transfer::assemble: " << elapsed  << std::endl;
            logger() << "vol: " << vol << " sum(B): " << sum_mat_B << " sum(D): " << sum_mat_D << std::endl;
            return vol > 0.0;
        }


        bool assemble(
            const std::vector<std::pair<int, int>> &tags,
            const SpaceT &space
            )
        {
            double elapsed = MPI_Wtime();

            SingleSpaceAlgorithmT algo(comm, moonolith::make_unique<CollectionManager<SpaceT>>(comm));

            algo.init(
                space,
                tags,
                0.0
            );

            elapsed = MPI_Wtime() - elapsed;
            logger() << "init: " << elapsed  << std::endl;

            ////////////////////////////////////////////////////
            /////////////////// pair-wise method ///////////////////////
            elapsed = MPI_Wtime();

            local_assembler.clear();
            
            algo.compute([&](const ElemAdapter &master, const ElemAdapter &slave) -> bool {
                if(local_assembler(master, slave)) {
                    return true;
                }

                return false;
            });

            double vol = local_assembler.algo.intersection_measure();

            comm.all_reduce(&vol, 1, MPISum());

            double sum_mat_B = buffers.B.sum();
            double sum_mat_D = buffers.D.sum();

            elapsed = MPI_Wtime() - elapsed;
            logger() << "time ParL2Transfer::assemble: " << elapsed  << std::endl;
            logger() << "vol: " << vol << " sum(B): " << sum_mat_B << " sum(D): " << sum_mat_D << std::endl;
            return vol > 0.0;
        }

        Communicator &comm;
        MatrixBuffers buffers;
        LocalL2Assembler<MasterElem, SlaveElem> local_assembler;
    };

}

#endif //MOONOLITH_PAR_L2_TRANSFER_HPP
