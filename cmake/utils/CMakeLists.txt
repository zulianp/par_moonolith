cmake_minimum_required(VERSION 3.5)
project(par_moonolith_gen_makefile_config)

include(CMakeFindDependencyMacro)

find_package(ParMoonolith 0 REQUIRED)

include(../GenerateMakeConfig.cmake)

generate_make_config(moonolith ParMoonolith::par_moonolith)
