cmake_minimum_required(VERSION 3.20)
project(ASC_ode)

set (CMAKE_CXX_STANDARD 20)


include_directories(src nanoblas/src)

add_subdirectory (nanoblas)


add_executable (test_ode demos/test_ode.cpp)
target_link_libraries (test_ode PUBLIC nanoblas)

add_executable (solve_massspring demos/solve_massspring.cpp)
target_link_libraries (solve_massspring PUBLIC nanoblas)

add_executable (solve_capacitor_voltage demos/solve_capacitor_voltage.cpp)
target_link_libraries (solve_capacitor_voltage PUBLIC nanoblas)

add_executable (demo_autodiff demos/demo_autodiff.cpp)
target_link_libraries (demo_autodiff PUBLIC nanoblas)

