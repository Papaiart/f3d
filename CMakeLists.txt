cmake_minimum_required(VERSION 3.16)

project(F3D
    VERSION 0.1.0
    DESCRIPTION "F3D - a small C99 rigid body physics engine"
    LANGUAGES C
)

#   cmake -S . -B build
#   cmake --build build --config Release
#   ctest --test-dir build -C Release --output-on-failure
#   build/Release/f3d_demo.exe            (Windows: the R3D-rendered test scene)
#
# The demo is drawn with R3D, which CMake downloads the first time it configures (the commit below, checked
# against its hash). To build it from a copy you already have instead: -DFETCHCONTENT_SOURCE_DIR_R3D=path/to/r3d

option(F3D_BUILD_TESTS "Build the test program and register it with CTest" ${PROJECT_IS_TOP_LEVEL})
option(F3D_BUILD_DEMO "Build f3d_demo, a Win32 scene drawn with the R3D software renderer" ${PROJECT_IS_TOP_LEVEL})
set(F3D_R3D_COMMIT e89e4a4e6a9137475d5e539f1774ced8ffddeeee)
set(F3D_R3D_SHA256 65afce1ef5474c6f7d53a5977edac309013cf0eb2258b6b122d81c0dcdf105a4)

function(f3d_warnings target)
    if(MSVC)
        target_compile_options(${target} PRIVATE /W4)
        target_compile_definitions(${target} PRIVATE _CRT_SECURE_NO_WARNINGS)
    else()
        target_compile_options(${target} PRIVATE -Wall -Wextra)
    endif()
endfunction()

add_library(f3d STATIC f3d.h f3d_math.h f3d_internal.h f3d_world.c f3d_collide.c f3d_mesh.c f3d_joint.c f3d_vehicle.c)
add_library(f3d::f3d ALIAS f3d)
target_include_directories(f3d PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
target_compile_features(f3d PUBLIC c_std_99)
if(NOT MSVC)
    target_link_libraries(f3d PUBLIC m)
endif()
f3d_warnings(f3d)

if(F3D_BUILD_TESTS)
    enable_testing()
    add_executable(f3d_tests tests/test_f3d.c)
    target_link_libraries(f3d_tests PRIVATE f3d)
    f3d_warnings(f3d_tests)
    add_test(NAME f3d_tests COMMAND f3d_tests)
endif()

if(F3D_BUILD_DEMO AND WIN32)
    include(FetchContent)
    if(POLICY CMP0135)
        cmake_policy(SET CMP0135 NEW) # extracted files get the time they were extracted
    endif()
    FetchContent_Declare(r3d
        URL https://github.com/Papaiart/r3d/archive/${F3D_R3D_COMMIT}.zip
        URL_HASH SHA256=${F3D_R3D_SHA256}
    )
    FetchContent_MakeAvailable(r3d) # as a subproject R3D builds only its libraries
    add_executable(f3d_demo WIN32 demo/main.c)
    target_link_libraries(f3d_demo PRIVATE f3d r3d::r3d user32 gdi32 dwmapi)
    target_include_directories(f3d_demo PRIVATE ${r3d_SOURCE_DIR}/support) # r3d_bmp.h for --capture
    f3d_warnings(f3d_demo)
endif()
