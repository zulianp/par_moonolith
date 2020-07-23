par_moonolith_add_library(${CMAKE_CURRENT_SOURCE_DIR} ".")

list(APPEND OPENCL_KERNELS
	kernels
)
install(DIRECTORY ${OPENCL_KERNELS} DESTINATION include)
target_include_directories(par_moonolith PUBLIC $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/kernels>)
