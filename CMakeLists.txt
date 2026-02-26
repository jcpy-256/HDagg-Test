# Detects whether this is a top-level project
get_directory_property(HAS_PARENT PARENT_DIRECTORY)
if(HAS_PARENT)
    set(HDAGG_TOPLEVEL_PROJECT OFF)
else()
    set(HDAGG_TOPLEVEL_PROJECT ON)
endif()


# Check required CMake version
set(REQUIRED_CMAKE_VERSION "3.14")
set(CMAKE_POLICY_DEFAULT_CMP0127 NEW)

if(HDAGG_TOPLEVEL_PROJECT)
    cmake_minimum_required(VERSION ${REQUIRED_CMAKE_VERSION})
else()
    # Don't use cmake_minimum_required here to avoid implicitly overriding parent policies
    if(${CMAKE_VERSION} VERSION_LESS ${REQUIRED_CMAKE_VERSION})
        message(FATAL_ERROR "CMake required version to build IPC is ${REQUIRED_CMAKE_VERSION}")
    endif()
endif()


# 把 ${CMAKE_CURRENT_LIST_DIR}/cmake 添加到 CMAKE_MODULE_PATH 中，以便后续 find_package() 或 include() 指令可以在这个目录中查找自定义模块。
list(APPEND CMAKE_MODULE_PATH ${CMAKE_CURRENT_LIST_DIR}/cmake)

# 设置项目名称为 HDAGG 等信息
project(HDAGG DESCRIPTION "A upgraded version of LBC library with HDagg functionality" LANGUAGES CXX)

################################################################################

#Project options
# 为构建项目提供可选功能开关，用户可通过命令行启用或关闭这些功能。
# cmake -B build -DHDAGG_WITH_SPMP=ON -DHDAGG_WITH_DAGP=OFF -DHDAGG_WITH_DEMO=ON
option(HDAGG_WITH_SPMP "Use SpMP library with HDAGG" ON)
option(HDAGG_WITH_DAGP "Add DAGP for benchmarking" OFF)
option(HDAGG_WITH_DEMO "Add demo executables" ON)
# option(HDAGF)

################################################################################

### Configuration
set(HDAGG_EXTERNAL "${CMAKE_CURRENT_SOURCE_DIR}/external")
# CMAKE_MODULE_PATH 是一个搜索路径列表，用来让 find_package() 或 include() 在额外目录中查找 .cmake 模块文件。
# 这行的作用是：你可以在 cmake/ 目录里写自己的模块或封装的依赖查找逻辑，比如 FindMKL.cmake、FindSSE.cmake 等。
set(CMAKE_MODULE_PATH ${CMAKE_MODULE_PATH} ${CMAKE_CURRENT_SOURCE_DIR}/cmake)

include(${PROJECT_NAME}Dependencies)
add_compile_options(-w)
################################################################################
# LBC Library
################################################################################

# project source files
file(GLOB SRCFILES
        "src/dense_blas/*.cpp"
        "src/hdagg/*.cpp"
        "src/Group/*.cpp"
        "src/lbc/*.cpp"
        "src/profiler/*.cpp"
        "src/sparse_blas/*.cpp"
        "src/utils/*.cpp"
        "src/utils/external/MatrixMarketIO/*.cpp"
        )
# 从多个模块中收集源文件并打包为一个静态库 HDAGG_lib
add_library(${PROJECT_NAME}_lib ${SRCFILES})

# 项目头文件包含路径
target_include_directories(${PROJECT_NAME}_lib PUBLIC
        "src/dense_blas/includes"
        "src/hdagg/includes"
        "src/Group/includes"
        "src/lbc/includes"
        "src/profiler/includes"
        "src/sparse_blas/includes"
        "src/utils/includes"
        "src/utils/external/MatrixMarketIO/includes"
        )

################################################################################
# Compiler options
################################################################################

# add_compile_options(-Wno-write-strings)
# add_compile_options(-Wunused-result)
add_compile_options(-w)
# add_compile_options(-lm -ldl)


find_package(OpenMP REQUIRED)
target_link_libraries(${PROJECT_NAME}_lib PUBLIC OpenMP::OpenMP_CXX)

# Figure out SSE level support
message(STATUS "Seaching for SSE...")
find_package(SSE)

# Figure out AVX level support
message(STATUS "Searching for AVX...")
find_package(AVX)

# Figure out FMA level support
message(STATUS "Searching for FMA...")
find_package(FMA)

# Add SSE, AVX, and FMA flags to compiler flags
string(REPLACE " " ";" SIMD_FLAGS "${SSE_FLAGS} ${AVX_FLAGS} ${FMA_FLAGS}")
target_compile_options(${PROJECT_NAME}_lib PUBLIC ${SIMD_FLAGS})

# # Add -pthread to compilation and linking
# find_package(Threads)
# target_link_libraries(${PROJECT_NAME}_lib PUBLIC ${CMAKE_THREAD_LIBS_INIT})

# find_package(Threads REQUIRED)  # 查找系统的线程库
# target_link_libraries(${PROJECT_NAME} PRIVATE Threads::Threads)



# # 必须放在 project() 之后
# find_package(Threads REQUIRED)  # REQUIRED 确保找不到时报错

# # 明确要求使用 pthread 并启用标准标志
# set(THREADS_PREFER_PTHREAD_FLAG TRUE)  # 关键配置：优先使用 -pthread 而非 -lpthread

# 链接到你的目标
# target_link_libraries(${PROJECT_NAME}_lib PUBLIC 
#     Threads::Threads  # 现代 CMake 目标模式
#     ${METIS_LIBRARIES}  # 你的其他依赖
# )

target_link_libraries(${PROJECT_NAME}_lib PUBLIC pthread m dl)



# Use C++11
target_compile_features(${PROJECT_NAME}_lib PUBLIC cxx_std_17)

################################################################################
# Required Libraries
################################################################################

### Find Metis
# find_package(METIS OPTIONAL_COMPONENTS)

set(METIS_INCLUDES "$ENV{METIS_HOME}/include/")
set(METIS_LIBRARY "$ENV{METIS_HOME}/lib/")

if(EXISTS "${METIS_INCLUDES}")
    add_definitions(-DMETIS)
    message(STATUS "METIS_INCLUDES = ${METIS_INCLUDES}")
    target_include_directories(${PROJECT_NAME}_lib PUBLIC ${METIS_INCLUDES})
    target_link_libraries(${PROJECT_NAME}_lib PUBLIC ${METIS_LIBRARIES})
    target_link_libraries(${PROJECT_NAME}_lib PUBLIC metis)
else()
    message(STATUS "The METIS is not found")
endif()

# gklib在metis之后
set(GKLIB_LIBRARY "$ENV{GKLIB_HOME}/lib/libGKlib.a")
set(GKLIB_INCLUDES "$ENV{GKLIB_HOME}/include/")
target_include_directories(${PROJECT_NAME}_lib PUBLIC ${GKLIB_INCLUDES})
target_link_libraries(${PROJECT_NAME}_lib PUBLIC ${GKLIB_LIBRARY})



# find_package(PAPI OPTIONAL_COMPONENTS)
# if(EXISTS "${PAPI_INCLUDE_DIRS}")
#     target_include_directories(${PROJECT_NAME}_lib PUBLIC ${PAPI_INCLUDE_DIRS})
#     target_link_libraries(${PROJECT_NAME}_lib PUBLIC  ${PAPI_LIBRARIES} )
# else()
#     message(STATUS "PAPI is not found.")
# endif()

## Find Intel MKL if available


### Find Intel MKL if available
# find_package(MKL OPTIONAL_COMPONENTS)
set(MKL_INCLUDE_DIRS "$ENV{MKL_HOME}/include/")
set(MKL_LIBRARY "$ENV{MKL_HOME}/lib/")

if (EXISTS "${MKL_INCLUDE_DIRS}")
    # link_directories(MKL_LIBRARIE)
    message(STATUS "The MKL include path has been found")
    target_link_directories(${PROJECT_NAME}_lib PUBLIC ${MKL_LIBRARY})
    target_include_directories(${PROJECT_NAME}_lib PUBLIC "${MKL_INCLUDE_DIRS}")
    target_link_libraries(${PROJECT_NAME}_lib PUBLIC mkl_rt)
else ()
    message(STATUS "Intel MKL not found.")
    set(MKL_LIBRARIES "")
    set(MKL 0)
endif ()


### Check whether DAGP root exists - Relative works
if(HDAGG_WITH_DAGP)
    if(EXISTS "$ENV{DAGPROOT}")
        message(STATUS "The DAGP is found - $ENV{DAGPROOT}.")
        target_include_directories(${PROJECT_NAME}_lib PUBLIC
                "$ENV{DAGPROOT}/src/recBisection/"
                "$ENV{DAGPROOT}/src/common/"
                "src/utils/external/DAGPInterface/includes"
                )
        target_link_libraries(${PROJECT_NAME}_lib PUBLIC
                "$ENV{DAGPROOT}/lib/libdagp.a"
                "src/utils/external/DAGPInterface/*.cpp"
                )
        add_definitions(-DDAGP)
    else()
        message(STATUS "Please defined the DAGP directory using DAGP_ROOT variable")
    endif()
endif()

### Check whether SPMP root exists - Relative works
if(HDAGG_WITH_SPMP)
    if(EXISTS "$ENV{SPMPROOT}")
        message(STATUS "Found SpMP - $ENV{SPMPROOT}.")
        target_include_directories(${PROJECT_NAME}_lib PUBLIC
                $ENV{SPMPROOT}
                "src/utils/external/SpMPInterface/includes"
                )
        target_link_libraries(${PROJECT_NAME}_lib PUBLIC
                "$ENV{SPMPROOT}/libspmp.a"
                )
        add_definitions(-DSPMP)
    else()
        message(STATUS "Please defined the SpMP directory using SPMPROOT variable - not found")
    endif()
endif()

# Logger
#target_link_libraries(${PROJECT_NAME}_lib PUBLIC spdlog::spdlog)

# Unit tests
# 1. CMake 会进入 demo/ 子目录。
# 2. 查找该目录下的 CMakeLists.txt 文件。
# 3. 执行 demo/CMakeLists.txt 中的所有构建配置（如添加可执行文件、设置依赖、编译选项等）。
# 4. 把生成的目标（例如 demo 可执行程序）添加到整个项目的构建中。
if(HDAGG_WITH_DEMO)
    add_subdirectory(spm)
    add_subdirectory(demo)
endif()