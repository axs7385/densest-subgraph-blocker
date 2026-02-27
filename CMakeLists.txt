cmake_minimum_required(VERSION 3.12)  # 需支持C++17
project(CPLEXProject LANGUAGES CXX)



# 设置C++标准
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# 或者通过命令行传递（推荐）
# cmake -DCMAKE_BUILD_TYPE=Debug ..

# 指定CPLEX安装路径
set(CPLEX_ROOT "/home/axs/ibm/ILOG/CPLEX_Studio2211")
set(CPLEX_INCLUDE_DIRS 
    ${CPLEX_ROOT}/cplex/include
    ${CPLEX_ROOT}/concert/include)
set(CPLEX_LIB_DIRS
    ${CPLEX_ROOT}/cplex/lib/x86-64_linux/static_pic
    ${CPLEX_ROOT}/concert/lib/x86-64_linux/static_pic)

# 添加可执行文件
add_executable(main
    Main.cpp
    ILP.cpp
    Graph.cpp)

# 包含头文件目录
target_include_directories(main PRIVATE ${CPLEX_INCLUDE_DIRS})

# 链接库目录
target_link_directories(main PRIVATE ${CPLEX_LIB_DIRS})


# 添加编译选项
target_compile_options(main PRIVATE
    -O3
    -m64
    -fPIC
    -fno-strict-aliasing
    -fexceptions
    -w
    #-Wall
    -g
    -DMOMC
    #-fsanitize=address,undefined 
    #-fno-omit-frame-pointer
    #-mcmodel=medium
    )  # 禁用警告（与-w等效）

# 添加预处理器定义
target_compile_definitions(main PRIVATE
    NDEBUG
    IL_STD)

# 链接库
target_link_libraries(main PRIVATE
    concert
    ilocplex
    cplex
    pthread
    m)