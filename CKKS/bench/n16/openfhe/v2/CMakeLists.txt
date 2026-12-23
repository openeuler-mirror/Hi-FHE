cmake_minimum_required(VERSION 3.16)
project(OpenFHE_N16_24Q6P_V2_Bench CXX)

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
set(CMAKE_SHARED_LINKER_FLAGS "${CMAKE_SHARED_LINKER_FLAGS} -Wl,-rpath,${OpenFHE_LIBDIR}")

# Shared interposer library loaded exclusively via LD_PRELOAD for bootstrap stage timing
add_library(stage_timer SHARED stage_timer.cpp)
target_link_libraries(stage_timer ${OpenFHE_SHARED_LIBRARIES} ${CMAKE_DL_LIBS})

# Bootstrapping stage-timing driver (no CLI arguments; optional LD_PRELOAD=libstage_timer.so)
add_executable(bench_bootstrap_stages bench_bootstrap_stages.cpp)
target_link_libraries(bench_bootstrap_stages ${OpenFHE_SHARED_LIBRARIES} ${CMAKE_DL_LIBS})

# Standalone 20Q micro-benchmark driver (EvalSquare+Rescale and EvalRotate(+1))
add_executable(bench_20q_ops bench_20q_ops.cpp)
target_link_libraries(bench_20q_ops ${OpenFHE_SHARED_LIBRARIES})
