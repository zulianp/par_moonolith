list(APPEND TREE_MODULES
    .
    datamanagement
    detection
    detection/ntreewithtags
    detection/search
    detection/navigator
    detection/queries
    detection/ntreewithspan
    detection/ntree
)
par_moonolith_add_library(${CMAKE_CURRENT_SOURCE_DIR} "${TREE_MODULES}")
