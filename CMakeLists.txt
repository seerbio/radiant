CMAKE_MINIMUM_REQUIRED(VERSION 3.16)
PROJECT(PythiaDIACpp)

enable_testing(true)

SET(ROOT_PROJECT_NAME ${PROJECT_NAME})

SET(CMAKE_CXX_STANDARD 17)

SET(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -O0")
SET(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -O0")

# ignore BOOST deprecated headers
add_definitions("-DBOOST_ALLOW_DEPRECATED_HEADERS")
add_definitions("-DBOOST_BIND_GLOBAL_PLACEHOLDERS")

IF(APPLE)
    # QtConcurrent (Qt5) reads std::bind(...)::result_type, which libc++ removes
    # in C++20; dependencies such as libtorch raise the standard to C++20.
    add_definitions("-D_LIBCPP_ENABLE_CXX20_REMOVED_BINDER_TYPEDEFS")
    # SeqAn 2.4 derives from std::unary_function / std::binary_function.
    add_definitions("-D_LIBCPP_ENABLE_CXX17_REMOVED_UNARY_BINARY_FUNCTION")
ENDIF()

SET(EIGEN_DIRECTORY "${PROJECT_SOURCE_DIR}/ThirdPartyLibs/eigen-3.4.90")
SET(NANOFLANN_DIRECTORY "${PROJECT_SOURCE_DIR}/ThirdPartyLibs/nanoflann/include")


ADD_SUBDIRECTORY("AlgorithmsFFLib")
ADD_SUBDIRECTORY("Apps/LycaonMzMLTransmorgitron")
ADD_SUBDIRECTORY("Apps/FeatureOptimizerPrime")
ADD_SUBDIRECTORY("Apps/RadiantDIA")
ADD_SUBDIRECTORY("ChemLib")
ADD_SUBDIRECTORY("EigenLib")
ADD_SUBDIRECTORY("FileReadersLib")
ADD_SUBDIRECTORY("PyTorchLib")
ADD_SUBDIRECTORY("WorkFlowsLib")
ADD_SUBDIRECTORY("UtilsLib")
