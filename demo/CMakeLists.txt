set(REQUIRED_CMAKE_VERSION "3.9")

################################################################################
# Testing SpTRSV kernel
add_executable(${PROJECT_NAME}_SpTRSV SpTRSV_runtime.cpp)
target_link_libraries(${PROJECT_NAME}_SpTRSV PUBLIC ${PROJECT_NAME}_lib)

add_executable(SpTRSV_test SpTRSV_test.cpp)
message(STATUS "project source dir ${CMAKE_SOURCE_DIR}")
target_include_directories(SpTRSV_test PUBLIC "${CMAKE_SOURCE_DIR}/spm/include/")
target_include_directories(SpTRSV_test PUBLIC "${CMAKE_SOURCE_DIR}/utils/")
target_link_directories(SpTRSV_test PUBLIC "../spm/")
target_link_libraries(SpTRSV_test PUBLIC spm)
target_link_libraries(SpTRSV_test PUBLIC ${PROJECT_NAME}_lib)
# CLI11
#target_link_libraries(${PROJECT_NAME}_SpTRSV PUBLIC CLI11::CLI11)
################################################################################


################################################################################
# Testing SpIC0 kernel
# add_executable(${PROJECT_NAME}_IC0 IC0_test.cpp)
# target_link_libraries(${PROJECT_NAME}_IC0 PUBLIC ${PROJECT_NAME}_lib)

add_executable(IC0_test IC0_test.cpp)
message(STATUS "project source dir ${CMAKE_SOURCE_DIR}")
target_include_directories(IC0_test PUBLIC "${CMAKE_SOURCE_DIR}/spm/include/")
target_include_directories(IC0_test PUBLIC "${CMAKE_SOURCE_DIR}/utils/")
target_link_directories(IC0_test PUBLIC "../spm/")
target_link_libraries(IC0_test PUBLIC spm)
target_link_libraries(IC0_test PUBLIC ${PROJECT_NAME}_lib)
# CLI11
#target_link_libraries(${PROJECT_NAME}_SpTRSV PUBLIC CLI11::CLI11)
################################################################################

################################################################################
# Testing SpIC0 kernel
# add_executable(${PROJECT_NAME}_IC0 IC0_test.cpp)
# target_link_libraries(${PROJECT_NAME}_IC0 PUBLIC ${PROJECT_NAME}_lib)

add_executable(ILU0_test ILU0_test.cpp)
message(STATUS "project source dir ${CMAKE_SOURCE_DIR}")
target_include_directories(ILU0_test PUBLIC "${CMAKE_SOURCE_DIR}/spm/include/")
target_include_directories(ILU0_test PUBLIC "${CMAKE_SOURCE_DIR}/utils/")
target_link_directories(ILU0_test PUBLIC "../spm/")
target_link_libraries(ILU0_test PUBLIC spm)
target_link_libraries(ILU0_test PUBLIC ${PROJECT_NAME}_lib)
# CLI11
#target_link_libraries(${PROJECT_NAME}_SpTRSV PUBLIC CLI11::CLI11)
################################################################################


################################################################################
# Testing ICCG kernel
add_executable(ICCG_test ICCG_test.cpp)
message(STATUS "project source dir ${CMAKE_SOURCE_DIR}")
target_include_directories(ICCG_test PUBLIC "${CMAKE_SOURCE_DIR}/spm/include/")
target_include_directories(ICCG_test PUBLIC "${CMAKE_SOURCE_DIR}/utils/")
target_link_directories(ICCG_test PUBLIC "../spm/")
target_link_libraries(ICCG_test PUBLIC spm)
target_link_libraries(ICCG_test PUBLIC ${PROJECT_NAME}_lib)
# CLI11
#target_link_libraries(${PROJECT_NAME}_SpTRSV PUBLIC CLI11::CLI11)
################################################################################



