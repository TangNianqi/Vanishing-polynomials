cmake_minimum_required(VERSION 3.16)

project(vanishing LANGUAGES C)

add_library(vp STATIC
    src/GF.c
    src/FFT.c
    src/vanishing_poly.c
)

target_include_directories(vp PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)

add_executable(test_FFT test/test_FFT.c)
target_link_libraries(test_FFT PRIVATE vp)

add_executable(test_vanishing_poly test/test_vanishing_poly.c)
target_link_libraries(test_vanishing_poly PRIVATE vp)