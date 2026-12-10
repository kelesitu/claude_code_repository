# Linux development build of the ctrl library and its tests.
# (MATLAB/Windows builds use the matlab/*/ip_*_build.m scripts instead.)
#
#   cmake -S . -B build [-DCTRL_SANITIZE=address|thread]
#   cmake --build build && ctest --test-dir build --output-on-failure
cmake_minimum_required(VERSION 3.16)
project(ip_ctrl C)

set(CMAKE_C_STANDARD 99)
set(CMAKE_C_STANDARD_REQUIRED ON)
set(CTRL_SANITIZE "" CACHE STRING "address | thread | empty")

# ILP64 LAPACK/BLAS (64-bit integers, like MATLAB's libmwlapack)
find_library(OPENBLAS64 NAMES openblas64 REQUIRED)

add_compile_options(-Wall -Wextra -pedantic -Wno-unused-parameter)
if(CTRL_SANITIZE STREQUAL "address")
  add_compile_options(-fsanitize=address,undefined -fno-omit-frame-pointer -g -O1)
  add_link_options(-fsanitize=address,undefined)
elseif(CTRL_SANITIZE STREQUAL "thread")
  add_compile_options(-fsanitize=thread -g -O1)
  add_link_options(-fsanitize=thread)
endif()

file(GLOB CTRL_SOURCES ${CMAKE_CURRENT_SOURCE_DIR}/ctrl/src/*.c)
add_library(ctrl STATIC ${CTRL_SOURCES})
target_include_directories(ctrl PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/ctrl/include)
# gfortran-built LAPACK expects hidden string-length arguments
target_compile_definitions(ctrl PUBLIC CTRL_F77_STRLEN)
set_target_properties(ctrl PROPERTIES POSITION_INDEPENDENT_CODE ON)
target_link_libraries(ctrl PUBLIC ${OPENBLAS64} m)

# shared library for the Python reference harness (tests/py)
add_library(ctrl_shared SHARED ${CTRL_SOURCES})
target_include_directories(ctrl_shared PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/ctrl/include)
target_compile_definitions(ctrl_shared PUBLIC CTRL_F77_STRLEN)
target_link_libraries(ctrl_shared PUBLIC ${OPENBLAS64} m)
set_target_properties(ctrl_shared PROPERTIES OUTPUT_NAME ctrl)

enable_testing()
find_package(Threads REQUIRED)
foreach(t test_ss test_tf test_zpk)
  add_executable(${t} tests/c/${t}.c)
  target_link_libraries(${t} ctrl Threads::Threads)
  add_test(NAME ${t} COMMAND ${t})
  set_tests_properties(${t} PROPERTIES ENVIRONMENT "OPENBLAS_NUM_THREADS=1")
endforeach()

# mrt: MATLAB value runtime for the converter (Faz1); shared build for the
# Python reference harness tests/py/ref_temel_check.py
file(GLOB MRT_SOURCES ${CMAKE_CURRENT_SOURCE_DIR}/mrt/src/*.c)
add_library(mrt STATIC ${MRT_SOURCES})
target_include_directories(mrt PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/mrt/include)
set_target_properties(mrt PROPERTIES POSITION_INDEPENDENT_CODE ON)
target_compile_definitions(mrt PRIVATE MRT_F77_STRLEN)
target_link_libraries(mrt PUBLIC ${OPENBLAS64} m)
add_library(mrt_shared SHARED ${MRT_SOURCES})
target_include_directories(mrt_shared PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/mrt/include)
target_compile_definitions(mrt_shared PRIVATE MRT_F77_STRLEN)
target_link_libraries(mrt_shared PUBLIC ${OPENBLAS64} m)
set_target_properties(mrt_shared PROPERTIES OUTPUT_NAME mrt)
