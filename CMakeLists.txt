# Created by the script cgal_create_CMakeLists
# This is the CMake script for compiling a set of CGAL applications.

cmake_minimum_required(VERSION 3.1...3.23)

project( banana )


# CGAL and its components
find_package( CGAL QUIET COMPONENTS  Qt5)

if ( NOT CGAL_FOUND )

  message(STATUS "This project requires the CGAL library, and will not be compiled.")
  return()  

endif()


# Boost and its components
find_package( Boost REQUIRED )

if ( NOT Boost_FOUND )

  message(STATUS "This project requires the Boost library, and will not be compiled.")

  return()  

endif()

set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -g")

# include for local directory
include_directories( BEFORE include )

# include for local package
set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -g")

# Add rounding math flag
add_compile_options(-frounding-math)

# Creating entries for target: banana
# ############################

add_definitions(-DCGAL_USE_BASIC_VIEWER)

add_executable( banana main.cpp json_parser.cpp reduce_obtuse_triangles.cpp steiner_algorithms.cpp helper_functions.cpp optimization_methods.cpp)

add_to_cached_list( CGAL_EXECUTABLE_TARGETS banana )

# Link the executable to CGAL and third-party libraries
target_link_libraries(banana PRIVATE CGAL::CGAL )

# Link Qt5 libraries only if CGAL_Qt5 is found
if (CGAL_Qt5_FOUND)
  add_definitions(-DCGAL_USE_BASIC_VIEWER)  # Enable viewer functionality
  target_link_libraries(banana PRIVATE CGAL::CGAL_Qt5)
endif()