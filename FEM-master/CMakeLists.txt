cmake_minimum_required(VERSION 3.16)


project(MiniFEM
    VERSION 0.1.0
    LANGUAGES CXX
)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

find_package(Eigen3 QUIET NO_MODULE)

if(NOT Eigen3_FOUND)
    find_path(EIGEN3_INCLUDE_DIR
        NAMES Eigen/Dense
        DOC "Path to the Eigen include directory"
    )

    if(NOT EIGEN3_INCLUDE_DIR)
        message(FATAL_ERROR
            "Eigen was not found. Install Eigen or configure with "
            "-DEIGEN3_INCLUDE_DIR=C:/path/to/eigen"
        )
    endif()
endif()


find_package(OpenMP QUIET)

set(MINIFEM_CORE_SOURCES
    FEM/src/mesh2d.cpp
    FEM/src/boundary.cpp
    FEM/src/loads.cpp
    FEM/src/assembler.cpp
    FEM/src/poisson_solver.cpp
    FEM/src/heat_solver.cpp
)

add_library(minifem_core STATIC ${MINIFEM_CORE_SOURCES})

target_include_directories(minifem_core
    PUBLIC
        include
        FEM/src
)

if(Eigen3_FOUND)
    target_link_libraries(minifem_core PUBLIC Eigen3::Eigen)
else()
    target_include_directories(minifem_core PUBLIC ${EIGEN3_INCLUDE_DIR})
endif()

if(OpenMP_CXX_FOUND)
    target_link_libraries(minifem_core PUBLIC OpenMP::OpenMP_CXX)
endif()

if(MSVC)
    target_compile_options(minifem_core PUBLIC /utf-8)
endif()

add_executable(minifem_demo FEM/src/main.cpp)
target_link_libraries(minifem_demo PRIVATE minifem_core)

add_executable(poisson_demo examples/poisson_demo.cpp)
target_link_libraries(poisson_demo PRIVATE minifem_core)

add_executable(heat_demo examples/heat_demo.cpp)
target_link_libraries(heat_demo PRIVATE minifem_core)

set_target_properties(minifem_demo poisson_demo heat_demo PROPERTIES
    VS_DEBUGGER_WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}/FEM"
)

