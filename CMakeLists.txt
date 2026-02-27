cmake_minimum_required(VERSION 3.12)  
project(CPLEXProject LANGUAGES CXX)



set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

set(CPLEX_ROOT "/home/user/ibm/ILOG/CPLEX_Studio2211")#Modify according to the actual installation path
set(CPLEX_INCLUDE_DIRS 
    ${CPLEX_ROOT}/cplex/include
    ${CPLEX_ROOT}/concert/include)
set(CPLEX_LIB_DIRS
    ${CPLEX_ROOT}/cplex/lib/x86-64_linux/static_pic
    ${CPLEX_ROOT}/concert/lib/x86-64_linux/static_pic)

add_executable(main
    Main.cpp
    ILP.cpp
    Graph.cpp)

target_include_directories(main PRIVATE ${CPLEX_INCLUDE_DIRS})

target_link_directories(main PRIVATE ${CPLEX_LIB_DIRS})


target_compile_options(main PRIVATE
    -O3
    -m64
    -fPIC
    -fno-strict-aliasing
    -fexceptions
    -w
    #-Wall
    -DMOMC
    #-fsanitize=address,undefined 
    #-fno-omit-frame-pointer
    #-mcmodel=medium
    )  

target_compile_definitions(main PRIVATE
    NDEBUG
    IL_STD)

target_link_libraries(main PRIVATE
    concert
    ilocplex
    cplex
    pthread
    m)