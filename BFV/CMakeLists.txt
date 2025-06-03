cmake_minimum_required(VERSION 3.10)
project(KPBFV5.0)

# 设置 C++ 标准
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

set(CMAKE_BUILD_TYPE Release)

# Release 编译选项 (优化级别设置为 -O3)
set(CMAKE_CXX_FLAGS_RELEASE "-O3")
set(CMAKE_C_FLAGS_RELEASE "-O3")

# ================== 查找 OpenMP ==================
find_package(OpenMP REQUIRED)

if(OpenMP_CXX_FOUND)
    message(STATUS "OpenMP found")
    # 添加 OpenMP 编译选项
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} ${OpenMP_CXX_FLAGS}")
    set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} ${OpenMP_C_FLAGS}")
else()
    message(WARNING "OpenMP not found")
endif()

find_path(GMP_INCLUDE_DIR
        NAMES gmp.h
        PATHS /opt/homebrew/include /usr/local/include /usr/include
        NO_DEFAULT_PATH
)

find_library(GMP_LIB
        NAMES gmp
        PATHS /opt/homebrew/lib /usr/local/lib /usr/lib
        NO_DEFAULT_PATHs
)

find_library(GMPXX_LIB
        NAMES gmpxx
        PATHS /opt/homebrew/lib /usr/local/lib /usr/lib
        NO_DEFAULT_PATH
)

file(GLOB LIB_SOURCES "src/*.cpp")

list(FILTER LIB_SOURCES EXCLUDE REGEX "main\\.cpp$")

add_library(maintest STATIC ${LIB_SOURCES})

target_include_directories(maintest PUBLIC
        ${GMP_INCLUDE_DIR}
)

target_link_libraries(maintest PRIVATE
        ${GMP_LIB}
        ${GMPXX_LIB}
)

aux_source_directory(. SOURCES)

add_executable(BFV ${SOURCES}
        src/numb.h
        src/bootstrapping/karatsuba.h
        src/bootstrapping/slots.cpp
        src/bootstrapping/slots.h
        src/bootstrapping/polyarith.cpp
        src/bootstrapping/polyarith.h
        src/bootstrapping/transform.cpp
        src/bootstrapping/transform.h
        src/bootstrapping/bootstrapping.cpp
        src/bootstrapping/bootstrapping.h
        src/bootstrapping/contextchain.cpp
        src/bootstrapping/contextchain.h)

target_link_libraries(BFV PRIVATE
        maintest
        ${GMP_LIB}
        ${GMPXX_LIB}
)
