cmake_minimum_required(VERSION 3.20)
project(ASC_ode)

set (CMAKE_CXX_STANDARD 20)


include_directories(src nanoblas/src)

add_subdirectory (nanoblas)

add_subdirectory (mechsystem)

add_executable (test_ode demos/test_ode.cpp)
target_link_libraries (test_ode PUBLIC nanoblas)

add_executable (solve_capacitor_voltage demos/solve_capacitor_voltage.cpp)
target_link_libraries (solve_capacitor_voltage PUBLIC nanoblas)

add_executable (demo_autodiff demos/demo_autodiff.cpp)
target_link_libraries (demo_autodiff PUBLIC nanoblas)

add_executable (demo_legendre demos/demo_legendre.cpp)
target_link_libraries (demo_legendre PUBLIC nanoblas)

add_executable (energy_constraints demos/energy_constraints.cpp)
target_include_directories (energy_constraints PRIVATE mechsystem)
target_link_libraries (energy_constraints PRIVATE nanoblas)

add_executable (demo_butcher demos/demo_butcher.cpp)
target_link_libraries (demo_butcher PUBLIC nanoblas)

add_executable (demo_pendulum demos/demo_pendulum.cpp)
target_link_libraries (demo_pendulum PUBLIC nanoblas)

add_executable (test_rk demos/test_rk.cpp)
target_link_libraries (test_rk PUBLIC nanoblas)

add_executable (demo_arenstorf demos/demo_arenstorf.cpp)
target_link_libraries (demo_arenstorf PUBLIC nanoblas)

add_executable (demo_bogacki_shampine demos/demo_bogacki_shampine.cpp)
target_link_libraries (demo_bogacki_shampine PUBLIC nanoblas)

add_executable (demo_oregonator demos/demo_oregonator.cpp)
target_link_libraries (demo_oregonator PUBLIC nanoblas)

add_executable (demo_gauss_legendre demos/demo_gauss_legendre.cpp)
target_link_libraries (demo_gauss_legendre PUBLIC nanoblas)