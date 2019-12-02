#ifndef MOONOLITH_INTERPOLATOR_HPP
#define MOONOLITH_INTERPOLATOR_HPP

//FIXME
#include "moonolith_l2_assembler.hpp"
#include <ostream>

namespace moonolith {

    template<class MasterElem, class SlaveElem>
    class Interpolator : public Transfer<typename SlaveElem::T, SlaveElem::PhysicalDim>, public Describable {
    public:
        using T = typename SlaveElem::T;

        static const int MasterDim    = MasterElem::Dim;
        static const int SlaveDim     = SlaveElem::Dim;
        static const int PhysicalDim  = SlaveElem::PhysicalDim;
        static const int NMasterNodes = MasterElem::NNodes;
        static const int NSlaveNodes  = SlaveElem::NNodes;

        using CoVector          = moonolith::Vector<T, PhysicalDim>;
        using MasterAffineTrafo = moonolith::AffineTransform<T, MasterDim, PhysicalDim>;
        using SlaveAffineTrafo  = moonolith::AffineTransform<T, SlaveDim, PhysicalDim>;

        bool assemble(
            MasterElem &master,
            SlaveElem  &slave
            );

        Interpolator();
        ~Interpolator();

        void clear();

        inline const Matrix<T, NSlaveNodes, NMasterNodes> &coupling_matrix() const
        {
            return coupling_mat_;
        }

        void describe(std::ostream &os) const override;

    private:
        FE<MasterElem>  master_fe_;
        FE<SlaveElem>   slave_fe_;

        Matrix<T, NSlaveNodes, NMasterNodes> coupling_mat_;
        std::shared_ptr<MasterAffineTrafo> trafo_master;
        std::shared_ptr<SlaveAffineTrafo>  trafo_slave;

        std::shared_ptr<Transform<T, MasterDim, PhysicalDim>>  iso_trafo_master;
        std::shared_ptr<Transform<T, SlaveDim, PhysicalDim>>   iso_trafo_slave;
    };

}

#endif //MOONOLITH_INTERPOLATOR_HPP
