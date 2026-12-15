cmake_minimum_required(VERSION 3.20)
project(taris VERSION 0.0.5 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

option(TARIS_BUILD_TESTS "Build C++ unit tests" ON)

add_library(taris SHARED
    src/core/atomic_scf.cpp
    src/core/bessel.cpp
    src/core/continuum.cpp
    src/core/exchange_corr.cpp
    src/core/muffintin.cpp
    src/core/oracles.cpp
    src/core/periodic_table.cpp
    src/core/radial_integrals.cpp
    src/core/taris_api.cpp
)

set_target_properties(taris PROPERTIES
    VERSION ${PROJECT_VERSION}
    SOVERSION 0
    POSITION_INDEPENDENT_CODE ON
)

target_include_directories(taris
    PUBLIC
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
        $<INSTALL_INTERFACE:include>
)

target_compile_definitions(taris
    PRIVATE
        TARIS_VERSION_STRING="${PROJECT_VERSION}"
)

target_compile_options(taris PRIVATE
    -O3
    -Wall
    -Wextra
    -Wpedantic
)

if(TARIS_BUILD_TESTS)
    enable_testing()
    add_executable(test_taris_oracles tests/cpp/test_oracles.cpp)
    target_link_libraries(test_taris_oracles PRIVATE taris)
    target_compile_options(test_taris_oracles PRIVATE -O2 -Wall -Wextra -Wpedantic)
    add_test(NAME taris_oracles COMMAND test_taris_oracles)

    add_executable(test_taris_atomic tests/cpp/test_atomic.cpp)
    target_link_libraries(test_taris_atomic PRIVATE taris)
    target_compile_options(test_taris_atomic PRIVATE -O2 -Wall -Wextra -Wpedantic)
    add_test(NAME taris_atomic COMMAND test_taris_atomic)

    add_executable(test_taris_muffintin tests/cpp/test_muffintin.cpp)
    target_link_libraries(test_taris_muffintin PRIVATE taris)
    target_compile_options(test_taris_muffintin PRIVATE -O2 -Wall -Wextra -Wpedantic)
    add_test(NAME taris_muffintin COMMAND test_taris_muffintin)

    add_executable(test_taris_continuum tests/cpp/test_continuum.cpp)
    target_link_libraries(test_taris_continuum PRIVATE taris)
    target_compile_options(test_taris_continuum PRIVATE -O2 -Wall -Wextra -Wpedantic)
    add_test(NAME taris_continuum COMMAND test_taris_continuum)

    add_executable(test_taris_radial tests/cpp/test_radial_integrals.cpp)
    target_link_libraries(test_taris_radial PRIVATE taris)
    target_compile_options(test_taris_radial PRIVATE -O2 -Wall -Wextra -Wpedantic)
    add_test(NAME taris_radial COMMAND test_taris_radial)
endif()
