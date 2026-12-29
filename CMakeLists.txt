cmake_minimum_required(VERSION 4.0)
project(cryptoalgo)

set(CMAKE_CXX_STANDARD 14)

add_executable(cryptoalgo
        classical/babystepgiantstep.cpp
        include/base_num.hpp
        classical/rho.cpp
        classical/kangaroo.cpp
        classical/pohlig_hellman.cpp
        classical/mov.cpp
        classical/frey_ruck.cpp
        classical/smart_attack.cpp
        classical/invalid_curve_attack.cpp
        classical/twist_attack.cpp
        classical/ecdsa_nonce_attack.cpp
        algebraic/weil_descent.cpp
        algebraic/groebner_semaev.cpp
        algebraic/pairing_reduction.cpp)

target_include_directories(cryptoalgo PRIVATE
        "${CMAKE_CURRENT_SOURCE_DIR}/include"
)
