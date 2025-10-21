cmake_minimum_required(VERSION 3.16)
project(kim_force LANGUAGES CXX)

find_package(HOOMD REQUIRED CONFIG)
find_package(KIM-API 2.2 REQUIRED CONFIG)

hoomd_add_module(_kim_force MODULE
    src/KimForceCompute.cc
    src/KimNeighborContext.cc
    src/KIM.cc
    src/module.cc)

target_link_libraries(_kim_force PRIVATE
    HOOMD::_hoomd
    HOOMD::_md
    KIM-API::kim-api)

target_include_directories(_kim_force PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/src)

set_target_properties(_kim_force PROPERTIES
    OUTPUT_NAME "_kim_force"
    PREFIX "")

install(TARGETS _kim_force
    LIBRARY DESTINATION ${PYTHON_SITE_INSTALL_DIR}/kim_force)

install(DIRECTORY python/
    DESTINATION ${PYTHON_SITE_INSTALL_DIR}/kim_force)

install(DIRECTORY examples/
    DESTINATION ${PYTHON_SITE_INSTALL_DIR}/kim_force/examples)
