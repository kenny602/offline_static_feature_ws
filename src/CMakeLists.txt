cmake_minimum_required(VERSION 3.10)
project(pillar_static_feature)

set(CMAKE_CXX_STANDARD 14)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_BUILD_TYPE Release)
set(CMAKE_CXX_FLAGS_RELEASE "-O3 -DNDEBUG")

# ── Eigen3 ────────────────────────────────────────────────────────────────
find_package(Eigen3 QUIET)
if(NOT Eigen3_FOUND)
    find_package(PkgConfig REQUIRED)
    pkg_check_modules(EIGEN3 REQUIRED eigen3)
    set(EIGEN3_INCLUDE_DIR ${EIGEN3_INCLUDE_DIRS})
    message(STATUS "Eigen3 found via pkg-config: ${EIGEN3_INCLUDE_DIR}")
else()
    message(STATUS "Eigen3 found via cmake: ${EIGEN3_INCLUDE_DIR}")
endif()

# ── PCL ───────────────────────────────────────────────────────────────────
find_package(PCL 1.8 REQUIRED COMPONENTS common io filters)

# ── OpenMP ────────────────────────────────────────────────────────────────
find_package(OpenMP)
if(OpenMP_CXX_FOUND)
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} ${OpenMP_CXX_FLAGS}")
    message(STATUS "OpenMP enabled")
endif()

include_directories(
    ${EIGEN3_INCLUDE_DIR}
    ${PCL_INCLUDE_DIRS}
    ${CMAKE_CURRENT_SOURCE_DIR}
)

link_directories(${PCL_LIBRARY_DIRS})
add_definitions(${PCL_DEFINITIONS})

# ── 실행파일 1: pillar_classifier ─────────────────────────────────────────
add_executable(pillar_classifier
    ${CMAKE_CURRENT_SOURCE_DIR}/main.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/voxel_map.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/pillar_pca.cpp
)
target_link_libraries(pillar_classifier ${PCL_LIBRARIES})

# ── 실행파일 2: pcd_green ─────────────────────────────────────────────────
add_executable(pcd_green
    ${CMAKE_CURRENT_SOURCE_DIR}/pcd_green.cpp
)
target_link_libraries(pcd_green ${PCL_LIBRARIES})

install(TARGETS pillar_classifier pcd_green
    RUNTIME DESTINATION lib/${PROJECT_NAME}
)

message(STATUS "Build type : ${CMAKE_BUILD_TYPE}")
message(STATUS "PCL version: ${PCL_VERSION}")
message(STATUS "Source dir : ${CMAKE_CURRENT_SOURCE_DIR}")