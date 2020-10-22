list(
    APPEND
    TREE_MODULES
    .
    datamanagement
    detection
    detection/ntreewithtags
    detection/search
    detection/navigator
    detection/queries
    detection/ntreewithspan
    detection/ntree)

scan_directories(${CMAKE_CURRENT_SOURCE_DIR} "${TREE_MODULES}"
                 MOONOLITH_BUILD_INCLUDES MOONOLITH_HEADERS MOONOLITH_SOURCES)

set(MOONOLITH_BUILD_INCLUDES
    ${MOONOLITH_BUILD_INCLUDES}
    PARENT_SCOPE)

set(MOONOLITH_HEADERS
    ${MOONOLITH_HEADERS}
    PARENT_SCOPE)

set(MOONOLITH_SOURCES
    ${MOONOLITH_SOURCES}
    PARENT_SCOPE)
