#ifndef PAR_MOONOLITH_INSTANCE_HPP
#define PAR_MOONOLITH_INSTANCE_HPP

#include <mpi.h>
#include <memory>

#include "par_moonolith_config.hpp"

namespace moonolith {
    class Communicator;

    class Moonolith {
    public:
        static void Init(int argc, char *argv[]);
        static void Init(int argc, char *argv[], MPI_Comm comm);
        static int Finalize();
        static void Abort();
        static const char *version();

        static std::shared_ptr<Communicator> world_communicator();
        static Moonolith &instance();
        Moonolith();
        ~Moonolith();

    private:
        std::shared_ptr<Communicator> world_communicator_;
    };
}  // namespace moonolith

#endif  // PAR_MOONOLITH_INSTANCE_HPP
