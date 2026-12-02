cmake_minimum_required(VERSION 3.20)
project(hpolytope-cpp LANGUAGES C CXX)

option(HPOLYTOPE_USE_GMP "Use GMP rational arithmetic in cddlib" OFF)

find_package(Eigen3 REQUIRED)
find_package(PkgConfig REQUIRED)

add_library(hpolytope
    src/hpolytope.cpp
    src/cddlib/adapter.cpp
    src/cddlib/runtime.cpp
    src/cddlib/linear_programming.cpp
)

add_library(hpolytope::hpolytope ALIAS hpolytope)

target_compile_features(hpolytope PUBLIC cxx_std_20)

target_include_directories(hpolytope
    PUBLIC
      $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
      $<INSTALL_INTERFACE:include>
    PRIVATE
      ${CMAKE_CURRENT_SOURCE_DIR}/src
)

target_link_libraries(hpolytope PUBLIC Eigen3::Eigen)

if(HPOLYTOPE_USE_GMP)
    pkg_check_modules(cddgmp QUIET IMPORTED_TARGET cddgmp)

    if(TARGET PkgConfig::cddgmp)
        target_link_libraries(hpolytope PRIVATE PkgConfig::cddgmp)
    else()
        # cddlib 0.94m ships both libraries but only one pkg-config file.
        pkg_check_modules(cddlib REQUIRED cddlib)
        pkg_check_modules(gmp REQUIRED IMPORTED_TARGET gmp)

        find_library(HPOLYTOPE_CDDGMP_LIBRARY NAMES cddgmp
            HINTS ${cddlib_LIBRARY_DIRS} REQUIRED)

        target_include_directories(hpolytope PRIVATE ${cddlib_INCLUDE_DIRS})
        target_compile_definitions(hpolytope PRIVATE GMPRATIONAL)
        target_link_libraries(hpolytope PRIVATE "${HPOLYTOPE_CDDGMP_LIBRARY}" PkgConfig::gmp)
    endif()
else()
    pkg_check_modules(cddlib REQUIRED IMPORTED_TARGET cddlib)
    target_link_libraries(hpolytope PRIVATE PkgConfig::cddlib)
endif()

include(CTest)

if(BUILD_TESTING)
    add_subdirectory(tests)
endif()
