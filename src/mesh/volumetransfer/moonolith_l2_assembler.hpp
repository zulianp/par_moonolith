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
#include "moonolith_fe.hpp"
#include "moonolith_elem_dual.hpp"
#include "moonolith_elem_shape.hpp"
#include "moonolith_build_quadrature.hpp"
#include "moonolith_polygon.hpp"
#include "moonolith_assembly.hpp"
#include "moonolith_build_quadrature_non_convex.hpp"

#include "moonolith_elem_tetrahedron.hpp"
#include "moonolith_elem_hexahedron.hpp"
#include "moonolith_transformed_fe.hpp"

#include <string>
#include <memory>

namespace moonolith {

    template<typename T, int CoDim, int MasterDim = CoDim, int SlaveDim = CoDim>
    class BuildQuadratureAlgo {};

    ///@brief template method for building quadrature on physical element and mapping it to the reference element
    template<
        class MasterGeom,
        class SlaveGeom,
        class QReferenceMaster,
        class QReferenceSlave,
        class QPhysical,
        class MasterTransform_,
        class SlaveTransform_ = MasterTransform_>
    class BuildQuadratureBase {
    public:
        using MasterTransform = MasterTransform_;
        using SlaveTransform  = SlaveTransform_;

        //INPUT
        MasterGeom master;
        SlaveGeom slave;
        QReferenceSlave q_rule;
        std::shared_ptr<MasterTransform> trafo_master;
        std::shared_ptr<SlaveTransform>  trafo_slave;

        //OUTPUT
        QPhysical  q_physical;
        QReferenceMaster q_master;
        QReferenceSlave q_slave;

        virtual ~BuildQuadratureBase() {}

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
    class BuildQuadratureAlgo<T, CoDim, 1, 1> final
    : public BuildQuadratureBase<
        Line<T, CoDim>,
        Line<T, CoDim>,
        Quadrature<T, 1>,
        Quadrature<T, 1>,
        Quadrature<T, CoDim>,
        Transform<T, 1, CoDim>
        >
    {};

    //polygonal domain of integration
    template<typename T, int CoDim>
    class BuildQuadratureAlgo<T, CoDim, 2, 2> final
    : public BuildQuadratureBase<
        Polygon<T, CoDim>,
        Polygon<T, CoDim>,
        Quadrature<T, 2>,
        Quadrature<T, 2>,
        Quadrature<T, CoDim>,
        Transform<T, 2, CoDim>
        >
    {};

    //polyhedral domain of integration
    template<typename T>
    class BuildQuadratureAlgo<T, 3, 3, 3> final
    : public BuildQuadratureNonAffine<T, 3, 3> {};

    //mixed manifold dimensions
    template<typename T>
    class BuildQuadratureAlgo<T, 3, 3, 2> final
    : public BuildQuadratureBase<
        Polyhedron<T>,
        Polygon<T, 3>,
        Quadrature<T, 3>,
        Quadrature<T, 2>,
        Quadrature<T, 3>,
        Transform<T, 3, 3>,
        Transform<T, 2, 3>
        >
    {};

    template<typename T>
    class BuildQuadratureAlgo<T, 2, 2, 1> final
    : public BuildQuadratureBase<
        Polygon<T, 2>,
        Line<T, 2>,
        Quadrature<T, 2>,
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
    class L2Transfer : public Transfer<typename SlaveElem::T, SlaveElem::CoDim>, public Describable {
    public:
        using T = typename SlaveElem::T;

        static const int MasterDim    = MasterElem::Dim;
        static const int SlaveDim     = SlaveElem::Dim;
        static const int CoDim        = SlaveElem::CoDim;
        static const int NMasterNodes = MasterElem::NNodes;
        static const int NSlaveNodes  = SlaveElem::NNodes;

        using CoVector          = moonolith::Vector<T, CoDim>;
        using Algo              = moonolith::BuildQuadratureAlgo<T, CoDim, MasterDim, SlaveDim>;
        using MasterAffineTrafo = moonolith::AffineTransform<T, MasterDim, CoDim>;
        using SlaveAffineTrafo  = moonolith::AffineTransform<T, SlaveDim, CoDim>;

        void set_quadrature(const Quadrature<T, SlaveDim> &q_rule)
        {
            algo_.q_rule = q_rule;
        }

        void set_quadrature(Quadrature<T, SlaveDim> &&q_rule)
        {
            algo_.q_rule = std::move(q_rule);
        }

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
            assert(!algo_.q_rule.empty());

            make(master, algo_.master);
            make(slave,  algo_.slave);

            make_transform(master, *trafo_master);
            make_transform(slave,  *trafo_slave);

            algo_.trafo_master = trafo_master;
            algo_.trafo_slave  = trafo_slave;

            if(algo_.compute()) {
                assemble(
                         master,
                         slave,
                         algo_.q_master,
                         algo_.q_slave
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
            assert(!algo_.q_rule.empty());

            make(master, algo_.master);
            make(slave,  algo_.slave);

            //polymorphic transformation
            make_transform(master, iso_trafo_master);
            make_transform(slave,  iso_trafo_slave);

            algo_.trafo_master = iso_trafo_master;
            algo_.trafo_slave  = iso_trafo_slave;

            if(algo_.compute()) {
                assemble(
                         master,
                         slave,
                         algo_.q_master,
                         algo_.q_slave
                        );

                return true;
            } else {
                return false;
            }
        }

        void assemble(MasterElem &master,
                      SlaveElem  &slave,
                      const Quadrature<T, MasterDim> &q_master,
                      const Quadrature<T, SlaveDim> &q_slave)
        {
            master_fe_.init(master, q_master, true, false, false);
            slave_fe_.init(slave,   q_slave,  true, false, true);
            dual_fe_.init(slave_fe_);
            trafo_fe_.init(slave_fe_);

            assemble_mass_matrix(master_fe_, dual_fe_, coupling_mat_);
            assemble_mass_matrix(trafo_fe_,  dual_fe_,  mass_mat_);

            trafo_ = trafo_fe_.transformation();
            //!!! The global transformation needs the transpose of the basis transform
            make_transpose(trafo_);

            intersection_measure_ += mass_mat_.sum();
            assert(intersection_measure_ > 0.0);
        }

        L2Transfer()
        : intersection_measure_(0) {
            trafo_master = std::make_shared<MasterAffineTrafo>();
            trafo_slave  = std::make_shared<SlaveAffineTrafo>();
        }

        inline void clear() {
            intersection_measure_ = 0.0;
        }

        inline const Matrix<T, NSlaveNodes, NMasterNodes> &coupling_matrix() const
        {
            return coupling_mat_;
        }

        inline const Matrix<T, NSlaveNodes, NSlaveNodes> &mass_matrix() const
        {
            return mass_mat_;
        }

        inline const Matrix<T, NSlaveNodes, NSlaveNodes> &transformation() const
        {
            return trafo_;
        }

        inline T intersection_measure() const
        {
            return intersection_measure_;
        }

        void describe(std::ostream &os) const override
        {
            os << "master:            " << measure(algo_.master)    << std::endl;
            os << "slave:             " << measure(algo_.slave)     << std::endl;
            os << "q_master:          " << measure(algo_.q_master)  << std::endl;
            os << "q_slave:           " << measure(algo_.q_slave)   << std::endl; 
            os << "intersection_measure: " << intersection_measure_       << std::endl;
        }

    private:
        Algo algo_;
        T intersection_measure_;

        FE<MasterElem>  master_fe_;
        FE<SlaveElem>   slave_fe_;
        Dual<SlaveElem> dual_fe_;
        TransformedFE<SlaveElem> trafo_fe_;

        Matrix<T, NSlaveNodes, NMasterNodes> coupling_mat_;
        Matrix<T, NSlaveNodes, NSlaveNodes>  mass_mat_;
        Matrix<T, NSlaveNodes, NSlaveNodes>  trafo_;

        std::shared_ptr<MasterAffineTrafo> trafo_master;
        std::shared_ptr<SlaveAffineTrafo>  trafo_slave;

        std::shared_ptr<Transform<T, MasterDim, CoDim>>  iso_trafo_master;
        std::shared_ptr<Transform<T, SlaveDim, CoDim>>   iso_trafo_slave;
    };

}

#endif //MOONOLITH_L2_ASSEMBLER_HPP
