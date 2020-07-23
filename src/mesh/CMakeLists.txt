list(APPEND MESH_MODULES
	.
	intersect
	project
	quadrature
	elements
	contact
	smoothing
	volumetransfer
    assembly
    lowerdimtransfer
    volume2surface
    interpolation
    io
    nocovering
)
par_moonolith_add_library(${CMAKE_CURRENT_SOURCE_DIR} "${MESH_MODULES}")
