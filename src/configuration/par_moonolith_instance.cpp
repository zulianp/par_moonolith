#include "par_moonolith_instance.hpp"

#include "par_moonolith_config.hpp"

#include "moonolith_communicator.hpp"
#include "moonolith_stream_utils.hpp"

#include <mpi.h>
#include <string>

namespace moonolith {
    void Moonolith::Init(int argc, char *argv[]) {
        MPI_Init(&argc, &argv);

        const std::string log_file_opt = "--use_log_file";
        for (Integer i = 1; i < argc; ++i) {
            if (log_file_opt == argv[i]) {
                Logger::instance().set_use_file_stream("log_" + std::to_string(Communicator().rank()) + ".txt");
            }
        }
    }

    int Moonolith::Finalize() { return MPI_Finalize(); }

    void Moonolith::Abort() {
        // FIXME
        MPI_Abort(MPI_COMM_WORLD, -1);
    }

}  // namespace moonolith