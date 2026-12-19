cmake_minimum_required(VERSION 3.16)
project(OpenFHE_N16_24Q6P_Bench CXX)

find_package(OpenFHE REQUIRED)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} ${OpenFHE_CXX_FLAGS}")

include_directories(${OPENMP_INCLUDES})
include_directories(${OpenFHE_INCLUDE})
include_directories(${OpenFHE_INCLUDE}/third-party/include)
include_directories(${OpenFHE_INCLUDE}/core)
include_directories(${OpenFHE_INCLUDE}/pke)
include_directories(${OpenFHE_INCLUDE}/binfhe)

link_directories(${OpenFHE_LIBDIR})
set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} ${OpenFHE_EXE_LINKER_FLAGS} -Wl,-rpath,${OpenFHE_LIBDIR}")

add_executable(bench_openfhe_n16_24q6p bench_openfhe_n16_24q6p.cpp)
target_link_libraries(bench_openfhe_n16_24q6p ${OpenFHE_SHARED_LIBRARIES})