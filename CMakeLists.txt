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
# (the ctrl gateway is part of it: mrt_ctrlmex.c, on the ctrl library)
#
# Control glue: the Control layer (matlab/ctrl, matlab/ctrl/mrt) converted
# to C by the converter (matlab/faz1/ipc_ctrlglue.m) at build time; it is
# not kept in the repository. -DMRT_CTRLGLUE=<file> uses a generated file;
# without Octave a stub is linked (models raise ctrl:noglue).
find_program(OCTAVE_CLI NAMES octave-cli octave)
set(MRT_CTRLGLUE "" CACHE FILEPATH "generated mrt_ctrlglue.c (empty: generate with Octave)")
if(MRT_CTRLGLUE)
  set(MRT_GLUE_SRC ${MRT_CTRLGLUE})
elseif(OCTAVE_CLI)
  file(GLOB MRT_GLUE_DEPS ${CMAKE_CURRENT_SOURCE_DIR}/matlab/ctrl/*.m
    ${CMAKE_CURRENT_SOURCE_DIR}/matlab/ctrl/mrt/*.m ${CMAKE_CURRENT_SOURCE_DIR}/matlab/faz1/ipc_*.m)
  set(MRT_GLUE_SRC ${CMAKE_CURRENT_BINARY_DIR}/mrt_ctrlglue.c)
  add_custom_command(OUTPUT ${MRT_GLUE_SRC}
    COMMAND ${OCTAVE_CLI} --no-gui --no-window-system -q --eval
      "addpath('${CMAKE_CURRENT_SOURCE_DIR}/matlab/faz1'); ipc_ctrlglue('${MRT_GLUE_SRC}');"
    DEPENDS ${MRT_GLUE_DEPS} ${CMAKE_CURRENT_SOURCE_DIR}/mrt/src/mrt_builtins.h
      ${CMAKE_CURRENT_SOURCE_DIR}/mrt/src/mrt_ctrlfns.h
    COMMENT "Converting the Control layer (matlab/ctrl) to C: mrt_ctrlglue.c"
    VERBATIM)
else()
  message(WARNING "Octave not found: mrt is built without the Control glue (ctrl:noglue)")
  set(MRT_GLUE_SRC ${CMAKE_CURRENT_SOURCE_DIR}/mrt/glue/mrt_ctrlglue_stub.c)
endif()
add_library(mrt_glue OBJECT ${MRT_GLUE_SRC})
target_include_directories(mrt_glue PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/mrt/include
  ${CMAKE_CURRENT_SOURCE_DIR}/mrt/src)
set_target_properties(mrt_glue PROPERTIES POSITION_INDEPENDENT_CODE ON)
target_compile_options(mrt_glue PRIVATE -Wno-unused-variable -Wno-unused-but-set-variable
  -Wno-unused-label -Wno-unused-function)
list(APPEND MRT_SOURCES $<TARGET_OBJECTS:mrt_glue>)
add_library(mrt STATIC ${MRT_SOURCES})
target_include_directories(mrt PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/mrt/include)
set_target_properties(mrt PROPERTIES POSITION_INDEPENDENT_CODE ON)
target_compile_definitions(mrt PRIVATE MRT_F77_STRLEN)
target_link_libraries(mrt PUBLIC ctrl ${OPENBLAS64} m)
add_library(mrt_shared SHARED ${MRT_SOURCES})
target_include_directories(mrt_shared PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/mrt/include)
target_compile_definitions(mrt_shared PRIVATE MRT_F77_STRLEN)
target_link_libraries(mrt_shared PUBLIC ctrl ${OPENBLAS64} m)
set_target_properties(mrt_shared PROPERTIES OUTPUT_NAME mrt)
