cmake_minimum_required(VERSION 4.0)
project(cryptoalgo)

set(CMAKE_CXX_STANDARD 14)

add_executable(cryptoalgo
        babystepgiantstep.cpp
        base_num.hpp
        rho.cpp
        kangaroo.cpp
        pohlig_hellman.cpp
        mov.cpp
        frey_ruck.cpp)
