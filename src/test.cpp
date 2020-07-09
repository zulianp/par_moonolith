
#include <mpi.h>
#include <stdlib.h>
#include <iostream>

// #ifndef NDEBUG
#include "moonolith_run_tests.hpp"
// #endif

#include "moonolith_communicator.hpp"
#include "moonolith_profiler.hpp"
#include "moonolith_stream_utils.hpp"

#include "par_moonolith_instance.hpp"

int main(int argc, char *argv[]) {
    using namespace moonolith;

    Moonolith::Init(argc, argv);

    MOONOLITH_PROFILING_BEGIN();

    const std::string log_file_opt = "-log_file";
    for (Integer i = 1; i < argc; ++i) {
        if (log_file_opt == argv[i]) {
            Logger::instance().set_use_file_stream("log_" + std::to_string(Communicator().rank()) + ".txt");
        }
    }

    run_tests();

    MOONOLITH_PROFILING_END();
    return Moonolith::Finalize();
}
