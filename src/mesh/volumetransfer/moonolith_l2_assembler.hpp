#ifndef MOONOLITH_L2_ASSEMBLER_HPP
#define MOONOLITH_L2_ASSEMBLER_HPP

#include "moonolith_map_quadrature.hpp"
#include "moonolith_project_polygons.hpp"
#include "moonolith_project_convex_polygons.hpp"
#include "moonolith_transform.hpp"
#include "moonolith_iso_parametric_transform.hpp"
#include "moonolith_shape.hpp"
#include "moonolith_project_line_segments.hpp"
#include "moonolith_project_polylines.hpp"
#include "moonolith_affine_contact.hpp"
#include "moonolith_warped_contact.hpp"
#include "moonolith_fe.hpp"
#include "moonolith_elem_dual.hpp"
#include "moonolith_elem_shape.hpp"
#include "moonolith_build_quadrature.hpp"
#include "moonolith_polygon.hpp"
#include "moonolith_assembly.hpp"

#include <string>
#include <memory>

namespace moonolith {

    template<typename T, int CoDim, int MasterDim = CoDim, int SlaveDim = CoDim>
    class BuildQuadratureAffine {};

    ///@brief template method for building quadrature on physical element and mapping it to the reference element
    template<
        class MasterGeom,
        class SlaveGeom,
        class QReference,
        class QPhysical,
        class MasterTransform_,
        class SlaveTransform_ = MasterTransform_>
    class BuildQuadratureAffineInReference {
    public:
        using MasterTransform = MasterTransform_;
        using SlaveTransform  = SlaveTransform_;

        //INPUT
        MasterGeom master;
        SlaveGeom slave;
        QReference q_rule;
        std::shared_ptr<MasterTransform> trafo_master;
        std::shared_ptr<SlaveTransform>  trafo_slave;

        //OUTPUT
        QPhysical  q_physical;
        QReference q_master;
        QReference q_slave;

        virtual ~BuildQuadratureAffineInReference() {}

        bool compute()
        {
            assert(trafo_master);
            assert(trafo_slave);

            if(!build_q.apply(q_rule, master, slave, q_physical)) {
                return false;
            }

            const auto n_qp = q_physical.n_points();

            q_master.resize(n_qp);
            q_slave.resize(n_qp);

            const auto vol_master = measure(master);
            const auto vol_slave  = measure(slave);

            bool ok_master = true, ok_slave = true, ok = true;
            for(std::size_t k = 0; k < n_qp; ++k) {
                ok_master = trafo_master->apply_inverse(q_physical.point(k), q_master.point(k)); assert(ok_master);
                ok_slave  = trafo_slave->apply_inverse(q_physical.point(k), q_slave.point(k)); assert(ok_slave);

                q_master.weights[k] = q_physical.weights[k]/vol_master;
                q_slave.weights[k]  = q_physical.weights[k]/vol_slave;

                if(!ok_master || !ok_slave) {
                    ok = false;
                    break;
                }
            }

            return ok;
        }

    private:
        BuildQuadrature<MasterGeom, SlaveGeom> build_q;
    };

    //line domain of integration
    template<typename T, int CoDim>
    class BuildQuadratureAffine<T, CoDim, 1, 1> final
    : public BuildQuadratureAffineInReference<
        Line<T, CoDim>,
        Line<T, CoDim>,
        Quadrature<T, 1>,
        Quadrature<T, CoDim>,
        Transform<T, 1, CoDim>
        >
    {};

    //polygonal domain of integration
    template<typename T, int CoDim>
    class BuildQuadratureAffine<T, CoDim, 2, 2> final
    : public BuildQuadratureAffineInReference<
        Polygon<T, CoDim>,
        Polygon<T, CoDim>,
        Quadrature<T, 2>,
        Quadrature<T, CoDim>,
        Transform<T, 2, CoDim>
        >
    {};

    //polyhedral domain of integration
    template<typename T>
    class BuildQuadratureAffine<T, 3, 3, 3> final
    : public BuildQuadratureAffineInReference<
        Polyhedron<T>,
        Polyhedron<T>,
        Quadrature<T, 3>,
        Quadrature<T, 3>,
        Transform<T, 3, 3>
        >
    {};

    //mixed manifold dimensions
    template<typename T>
    class BuildQuadratureAffine<T, 3, 3, 2> final
    : public BuildQuadratureAffineInReference<
        Polyhedron<T>,
        Polygon<T, 3>,
        Quadrature<T, 2>,
        Quadrature<T, 3>,
        Transform<T, 3, 3>,
        Transform<T, 2, 3>
        >
    {};

    template<typename T>
    class BuildQuadratureAffine<T, 2, 2, 1> final
    : public BuildQuadratureAffineInReference<
        Polygon<T, 2>,
        Line<T, 2>,
        Quadrature<T, 1>,
        Quadrature<T, 2>,
        Transform<T, 2, 2>,
        Transform<T, 1, 2>
        >
    {};

    //TODO
    template<typename T, int CoDim>
    class Transfer {
    public:
        virtual ~Transfer() {}
    };

    template<class MasterElem, class SlaveElem>
    class L2Transfer : public Transfer<typename SlaveElem::T, SlaveElem::CoDim> {
    public:
        using T = typename SlaveElem::T;

        static const int MasterDim    = MasterElem::Dim;
        static const int SlaveDim     = SlaveElem::Dim;
        static const int CoDim        = SlaveElem::CoDim;
        static const int NMasterNodes = MasterElem::NNodes;
        static const int NSlaveNodes  = SlaveElem::NNodes;

        // using Shape       = moonolith::Shape<T, Dim, CoDim>;
        using CoVector          = moonolith::Vector<T, CoDim>;
        using AffineAlgo        = moonolith::BuildQuadratureAffine<T, CoDim, MasterDim, SlaveDim>;
        using MasterAffineTrafo = moonolith::AffineTransform<T, SlaveDim, CoDim>;
        using SlaveAffineTrafo  = moonolith::AffineTransform<T, MasterDim, CoDim>;

        void set_quadrature_affine(const Quadrature<T, SlaveDim> &q_rule)
        {
            affine_.q_rule = q_rule;
        }

        void set_quadrature_affine(Quadrature<T, SlaveDim> &&q_rule)
        {
            affine_.q_rule = std::move(q_rule);
        }

        // void set_quadrature_warped(const Quadrature<T, Dim> &q_rule)
        // {
        //     warped_.q_rule = q_rule;
        // }

        // void set_quadrature_warped(Quadrature<T, Dim> &&q_rule)
        // {
        //     warped_.q_rule = std::move(q_rule);
        // }

        bool assemble(
            MasterElem &master,
            SlaveElem  &slave
            )
        {
            const bool is_affine = master.is_affine() && slave.is_affine();

            if(is_affine) {
                return assemble_affine(master, slave);
            } else {
                return assemble_warped(master, slave);
            }

            return false;
        }

        bool assemble_affine(
            MasterElem &master,
            SlaveElem  &slave
        )
        {
            assert(!affine_.q_rule.empty());

            make(master, affine_.master);
            make(slave,  affine_.slave);

            make_transform(master, *trafo_master);
            make_transform(slave,  *trafo_slave);

            if(affine_.compute()) {
                assemble(
                         master,
                         slave,
                         affine_.q_master,
                         affine_.q_slave
                        );

                return true;
            } else {
                return false;
            }
        }

        bool assemble_warped(
            MasterElem &master,
            SlaveElem  &slave
        )
        {
            assert(false && "implement warped version");
            return false;
        }

        void assemble(MasterElem &master,
                      SlaveElem  &slave,
                      const Quadrature<T, MasterDim> &q_master,
                      const Quadrature<T, SlaveDim> &q_slave)
        {
            coupling_mat_.zero();
            mass_mat_.zero();

            master_fe_.init(master, q_master, true, false, false);
            slave_fe_.init(slave,   q_slave,  true, false, true);
            dual_fe_.init(slave_fe_);

            assemble_mass_matrix(master_fe_, slave_fe_, coupling_mat_);

            //FIXME use trafo_fe_
            assemble_mass_matrix(slave_fe_,  dual_fe_,  mass_mat_);

            intersection_area_ += mass_mat_.sum();
            assert(intersection_area_ > 0.0);
        }

        L2Transfer()
        : intersection_area_(0) {
            trafo_master = std::make_shared<MasterAffineTrafo>();
            trafo_slave  = std::make_shared<SlaveAffineTrafo>();

            affine_.trafo_master = trafo_master;
            affine_.trafo_slave  = trafo_slave;
        }

        inline void clear() {
            intersection_area_ = 0.0;
        }

        inline T intersection_area() const
        {
            return intersection_area_;
        }

    private:
        AffineAlgo affine_;
        T intersection_area_;

        FE<MasterElem>  master_fe_;
        FE<SlaveElem>   slave_fe_;
        Dual<SlaveElem> dual_fe_;

        Matrix<T, NSlaveNodes, NMasterNodes> coupling_mat_;
        Matrix<T, NSlaveNodes, NSlaveNodes>  mass_mat_;

        std::shared_ptr<MasterAffineTrafo> trafo_master;
        std::shared_ptr<SlaveAffineTrafo> trafo_slave;
    };

}

#endif //MOONOLITH_L2_ASSEMBLER_HPP
