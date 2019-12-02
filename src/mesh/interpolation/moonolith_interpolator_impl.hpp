#include "moonolith_interpolator.hpp"

namespace moonolith {

    template<class MasterElem, class SlaveElem>
    Interpolator<MasterElem, SlaveElem>::Interpolator()
    {}

    template<class MasterElem, class SlaveElem>
    Interpolator<MasterElem, SlaveElem>::~Interpolator()
    {}

    template<class MasterElem, class SlaveElem>
    void Interpolator<MasterElem, SlaveElem>::clear()
    {}

    template<class MasterElem, class SlaveElem>
    void Interpolator<MasterElem, SlaveElem>::describe(std::ostream &os) const
    {

    }

    template<class MasterElem, class SlaveElem>
    bool Interpolator<MasterElem, SlaveElem>::assemble(
        MasterElem &master,
        SlaveElem  &slave
    )
    {

    }

}
