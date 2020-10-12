par_moonolith_add_library(${CMAKE_CURRENT_SOURCE_DIR} ".")

# ##############################################################################

if(MOONOLITH_ENABLE_LAPACK OR TPL_ENABLE_LAPACK)
    find_package(LAPACK)
    if(LAPACK_FOUND)
        set(MOONOLITH_HAVE_LAPACK TRUE)
        list(APPEND MOONOLITH_DEP_LIBRARIES ${LAPACK_LIBRARIES})
        message(STATUS "LAPACK_LIBRARIES=${LAPACK_LIBRARIES}")
        target_link_libraries(par_moonolith PRIVATE ${LAPACK_LIBRARIES})
    endif()
endif()
