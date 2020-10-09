

Policies
- M1 (https://github.com/xsdk-project/xsdk-community-policies/blob/master/package_policies/M1.md) 

# xSDK installation policies
# https://figshare.com/articles/xSDK_Community_Installation_Policies_GNU_Autoconf_and_CMake_Options/4495133

# ##############################################################################
# 1) TODO!

# ##############################################################################
# 2) SUPPORTED! CMAKE_INSTALL_PREFIX=directory is supported

# ##############################################################################
# 3) SUPPORTED! Select compilers and compiler flags. mpi compiler works

# ##############################################################################
# 4) SUPPORTED! Create libraries with debugging information and possible
# additional error checking (default is debug in XSDK mode)

# ##############################################################################
# 5) Select option used for indicating whether to build shared libraries
# (default is shared in XSDK mode)

# ##############################################################################
# 6)

# option(XSDK_ENABLE_<language> "Build interface for a particular additional
# language." OFF)
# ##############################################################################
# 7) Precision of floating point, not working for SINGLE and QUAD
# set(XSDK_PRECISION DOUBLE)
# ##############################################################################
# 8) Index size, works for 64 not working for 32 
# set(XSDK_INDEX_SIZE 32)
# ##############################################################################
# 9) TPL_ENABLE_<package>
# TODO
# TPL_ENABLE_MPI
# TPL_ENABLE_LAPACK

