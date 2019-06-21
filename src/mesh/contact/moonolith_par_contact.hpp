#ifndef MOONOLITH_PAR_CONTACT_HPP
#define MOONOLITH_PAR_CONTACT_HPP

#include "par_moonolith_config.hpp"
#include "moonolith_sparse_matrix.hpp"
#include "moonolith_duplicate_intersection_avoidance.hpp"
#include "moonolith_one_master_one_slave_algorithm.hpp"
#include "moonolith_single_collection_one_master_one_slave_algorithm.hpp"

#include "moonolith_contact.hpp"
#include "moonolith_keast_quadrature_rule.hpp"
#include "moonolith_gauss_quadrature_rule.hpp"
#include "moonolith_function_space.hpp"
#include "moonolith_collection_manager.hpp"
#include "moonolith_matrix_inserter.hpp"
#include "moonolith_is_glue.hpp"
#include "moonolith_search_radius.hpp"


#include <vector>
#include <tuple>

#include <mpi.h>

namespace moonolith {

    template<typename T>
    class ContactBuffers {
    public:
        ContactBuffers(Communicator &comm)
        : B(comm), D(comm), Q(comm, false), gap(comm), normal(comm), area(comm), is_glue(comm, false)
        {}

        MatrixInserter<T> B, D, Q;
        MatrixInserter<T> gap, normal;
        MatrixInserter<T> area;
        MatrixInserter<T> is_glue;
    };

    template<class MasterElem, class SlaveElem>
    class LocalMortarContactAssembler {
    public:
        using T              = typename SlaveElem::T;
        static const int Dim = SlaveElem::Dim;

        using QuadratureT    = moonolith::Quadrature<T, Dim>;
        using ContactMortarT = moonolith::ContactMortar<MasterElem, SlaveElem>;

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

            int order = 0;
            if(slave_elem->is_affine()) {
                order = master_order + slave_order;
            } else {
                //assumes tensor product
                order = master_order + slave_order + (slave_order - 1) * 2;
            }

            if(order == current_quadrature_order_) return;

            if(slave_elem->is_affine()) {
                Gauss::get(order, algo.q_rule_affine());
            } else {
                Gauss::get(order, algo.q_rule_warped());
            }
            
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
                const auto &B_e = algo.coupling_matrix();
                const auto &D_e = algo.mass_matrix();
                const auto &Q_e = algo.transformation();
                const auto &g_e = algo.gap_vector();

                buffers.B.insert(dof_s, dof_m, B_e);
                buffers.D.insert(dof_s, dof_s, D_e);
                buffers.Q.insert(dof_s, dof_s, Q_e);
                // buffers.gap.insert(dof_s, g_e);
                return true;
            } else {
                return false;
            }
        }

        void clear()
        {
            algo.clear();
        }

        LocalMortarContactAssembler(ContactBuffers<T> &buffers)
        : buffers(buffers), current_quadrature_order_(-1) {}

        ContactMortarT algo;

        void set_is_glue(const std::shared_ptr<IsGlue> &is_glue)
        {
            is_glue_ = is_glue;
        }

    private:
        QuadratureT q_rule;
        std::shared_ptr<MasterElem> master_elem;
        std::shared_ptr<SlaveElem>  slave_elem;
        ContactBuffers<T> &buffers;
        int current_quadrature_order_;

        std::shared_ptr<IsGlue> is_glue_;
    };

    template<typename T, Integer CoDim>
    class ParContact {
    public:
        using MeshT  = moonolith::Mesh<T, CoDim>;
        using SpaceT = moonolith::FunctionSpace<MeshT>;

        using SpaceAlgorithmT       = moonolith::OneMasterOneSlaveAlgorithm<CoDim, SpaceT>;
        using SingleSpaceAlgorithmT = moonolith::SingleCollectionOneMasterOneSlaveAlgorithm<CoDim, SpaceT>;

        using ElemAdapter        = typename SpaceAlgorithmT::Adapter;
        using SingleElemAdapter  = typename SingleSpaceAlgorithmT::Adapter;

        using MasterElem        = moonolith::Elem<T, CoDim-1, CoDim>;
        using SlaveElem         = moonolith::Elem<T, CoDim-1,  CoDim>;
    
        ParContact(Communicator &comm) : comm(comm), buffers(comm), local_assembler(buffers) {}

        // bool assemble(
        //     const SpaceT &mesh_master,
        //     const SpaceT &mesh_slave)
        // {
        //     double elapsed = MPI_Wtime();

        //     SpaceAlgorithmT algo(comm, moonolith::make_unique<CollectionManager<SpaceT>>(comm));

        //     algo.init_simple(
        //         mesh_master,
        //         mesh_slave,
        //         0.0
        //     );

        //     elapsed = MPI_Wtime() - elapsed;
        //     logger() << "init: " << elapsed  << std::endl;

        //     ////////////////////////////////////////////////////
        //     /////////////////// pair-wise method ///////////////////////
        //     elapsed = MPI_Wtime();

        //     local_assembler.clear();

        //     algo.compute([&](const ElemAdapter &master, const ElemAdapter &slave) -> bool {
        //         if(local_assembler(master, slave)) {
        //             return true;
        //         }

        //         return false;
        //     });

        //     double meas = local_assembler.algo.projection_measure();

        //     comm.all_reduce(&meas, 1, MPISum());

        //     double sum_mat_B = buffers.B.m_matrix.sum();
        //     double sum_mat_D = buffers.D.m_matrix.sum();

        //     elapsed = MPI_Wtime() - elapsed;
        //     logger() << "time ParContact::assemble: " << elapsed  << std::endl;
        //     logger() << "meas: " << meas << " sum(B): " << sum_mat_B << " sum(D): " << sum_mat_D << std::endl;
        //     return meas > 0.0;
        // }


        bool assemble(
            const std::vector<std::pair<int, int>> &tags,
            const SpaceT &space,
            const std::shared_ptr<moonolith::SearchRadius<double>> search_radius,
            const std::shared_ptr<IsGlue> &is_glue = nullptr
            )
        {
            double elapsed = MPI_Wtime();

            SingleSpaceAlgorithmT algo(comm, moonolith::make_unique<CollectionManager<SpaceT>>(comm));

            algo.init(
                space,
                tags,
                search_radius
            );

            elapsed = MPI_Wtime() - elapsed;
            logger() << "init: " << elapsed  << std::endl;

            ////////////////////////////////////////////////////
            /////////////////// pair-wise method ///////////////////////
            elapsed = MPI_Wtime();

            local_assembler.clear();
            local_assembler.set_is_glue(is_glue);
            
            algo.compute([&](const ElemAdapter &master, const ElemAdapter &slave) -> bool {
                if(local_assembler(master, slave)) {
                    return true;
                }

                return false;
            });

            double meas = local_assembler.algo.projection_measure();

            comm.all_reduce(&meas, 1, MPISum());

            double sum_mat_B = buffers.B.m_matrix.sum();
            double sum_mat_D = buffers.D.m_matrix.sum();

            elapsed = MPI_Wtime() - elapsed;
            logger() << "time ParContact::assemble: " << elapsed  << std::endl;
            logger() << "meas: " << meas << " sum(B): " << sum_mat_B << " sum(D): " << sum_mat_D << std::endl;
            return meas > 0.0;
        }

        Communicator &comm;
        ContactBuffers<T> buffers;
        LocalMortarContactAssembler<MasterElem, SlaveElem> local_assembler;
    };

}

#endif //MOONOLITH_PAR_CONTACT_HPP
