include(FetchContent)
option(PRUNING_FETCH_DEPS "Download missing source dependencies at pinned revisions" ON)

# Explicit paths take precedence; existing sibling checkouts remain untouched.
# Populate only: the parent project chooses which dependency targets to build.
function(lopper_dependency variable name repository revision marker)
    if(DEFINED ${variable} AND NOT "${${variable}}" STREQUAL "")
        if(NOT EXISTS "${${variable}}/${marker}")
            message(FATAL_ERROR "${variable}=${${variable}} is not a usable ${name} checkout")
        endif()
        return()
    endif()
    if(EXISTS "${PROJECT_SOURCE_DIR}/../${name}/${marker}")
        set(source "${PROJECT_SOURCE_DIR}/../${name}")
    elseif(PRUNING_FETCH_DEPS)
        message(STATUS "Fetching ${name} at ${revision}")
        FetchContent_Declare(${name}
            GIT_REPOSITORY "${repository}" GIT_TAG "${revision}"
            GIT_SUBMODULES "" SOURCE_SUBDIR _lopper_source_only)
        FetchContent_MakeAvailable(${name})
        FetchContent_GetProperties(${name} SOURCE_DIR source)
    else()
        message(FATAL_ERROR "${name} is missing. Set ${variable} to a checkout, or enable PRUNING_FETCH_DEPS.")
    endif()
    if(NOT EXISTS "${source}/${marker}")
        message(FATAL_ERROR "${name} sources are incomplete at ${source}")
    endif()
    set(${variable} "${source}" CACHE PATH "${name} source checkout" FORCE)
endfunction()
