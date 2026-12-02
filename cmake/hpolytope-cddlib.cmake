function(hpolytope_find_cddlib use_gmp)
    if(TARGET hpolytope::cddlib)
        return()
    endif()

    if(use_gmp)
        set(module cddgmp)
    else()
        set(module cddlib)
    endif()

    pkg_check_modules(${module} QUIET IMPORTED_TARGET ${module})
    if(TARGET PkgConfig::${module})
        add_library(hpolytope::cddlib INTERFACE IMPORTED)
        target_link_libraries(hpolytope::cddlib INTERFACE PkgConfig::${module})
        return()
    endif()

    if(NOT use_gmp)
        return()
    endif()

    # cddlib 0.94m ships both libraries but only one pkg-config file.
    pkg_check_modules(cddlib QUIET cddlib)
    pkg_check_modules(gmp QUIET IMPORTED_TARGET gmp)
    if(NOT cddlib_FOUND OR NOT TARGET PkgConfig::gmp)
        return()
    endif()

    find_library(HPOLYTOPE_CDDGMP_LIBRARY NAMES cddgmp
        HINTS ${cddlib_LIBRARY_DIRS})
    if(NOT HPOLYTOPE_CDDGMP_LIBRARY)
        return()
    endif()

    add_library(hpolytope::cddlib UNKNOWN IMPORTED)
    set_target_properties(hpolytope::cddlib PROPERTIES
        IMPORTED_LOCATION "${HPOLYTOPE_CDDGMP_LIBRARY}")
    target_include_directories(hpolytope::cddlib INTERFACE ${cddlib_INCLUDE_DIRS})
    target_compile_definitions(hpolytope::cddlib INTERFACE GMPRATIONAL)
    target_link_libraries(hpolytope::cddlib INTERFACE PkgConfig::gmp)
endfunction()
