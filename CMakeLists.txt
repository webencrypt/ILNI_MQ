cmake_minimum_required(VERSION 3.10)
project(ILNI_MQ_C C)

set(CMAKE_C_STANDARD 99)
set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -O3 -march=native -Wall -Wextra -Wno-unused-parameter")

include_directories(include)

set(SOURCES
        src/fips202.c
        src/rng.c
        src/ilni.c
        src/gf16.c
        src/poly.c
        src/sign.c
        src/mq_math_gf16.c
)

add_executable(bench    tests/bench.c    ${SOURCES})
add_executable(test_kat tests/test_kat.c ${SOURCES})
add_executable(test_dist tests/test_dist.c ${SOURCES})
