cmake_minimum_required(VERSION 3.20)
project(hpolytope-cpp VERSION 0.1.3 LANGUAGES C CXX)

include(GNUInstallDirs)
include(CMakePackageConfigHelpers)

option(HPOLYTOPE_USE_GMP "Use GMP rational arithmetic in cddlib" OFF)

find_package(Eigen3 REQUIRED)
find_package(PkgConfig REQUIRED)

include(cmake/hpolytope-cddlib.cmake)

hpolytope_find_cddlib("${HPOLYTOPE_USE_GMP}")
if(NOT TARGET hpolytope::cddlib)
    message(FATAL_ERROR "Could not find cddlib (HPOLYTOPE_USE_GMP=${HPOLYTOPE_USE_GMP})")
endif()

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
      $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
    PRIVATE
      ${CMAKE_CURRENT_SOURCE_DIR}/src
)

target_link_libraries(hpolytope
    PUBLIC Eigen3::Eigen
    PRIVATE hpolytope::cddlib
)

set(hpolytope_install_cmake_dir "${CMAKE_INSTALL_LIBDIR}/cmake/hpolytope")
get_target_property(hpolytope_library_type hpolytope TYPE)

configure_package_config_file(
    cmake/hpolytopeConfig.cmake.in
    "${CMAKE_CURRENT_BINARY_DIR}/hpolytopeConfig.cmake"
    INSTALL_DESTINATION "${hpolytope_install_cmake_dir}"
)

write_basic_package_version_file(
    "${CMAKE_CURRENT_BINARY_DIR}/hpolytopeConfigVersion.cmake"
    COMPATIBILITY SameMinorVersion
)

install(TARGETS hpolytope EXPORT hpolytopeTargets
    ARCHIVE DESTINATION "${CMAKE_INSTALL_LIBDIR}"
    LIBRARY DESTINATION "${CMAKE_INSTALL_LIBDIR}"
    RUNTIME DESTINATION "${CMAKE_INSTALL_BINDIR}"
)

install(DIRECTORY include/hpolytope-cpp DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}")

install(EXPORT hpolytopeTargets
    NAMESPACE hpolytope::
    DESTINATION "${hpolytope_install_cmake_dir}"
)

install(FILES
    "${CMAKE_CURRENT_BINARY_DIR}/hpolytopeConfig.cmake"
    "${CMAKE_CURRENT_BINARY_DIR}/hpolytopeConfigVersion.cmake"
    cmake/hpolytope-cddlib.cmake
    DESTINATION "${hpolytope_install_cmake_dir}"
)

include(CTest)

if(BUILD_TESTING)
    add_subdirectory(tests)
endif()
