cmake_minimum_required(VERSION 3.1)

project(MDAtom)

# Activate c++11 flag
set(CMAKE_CXX_STANDARD 11)

set(CMAKE_CXX_FLAGS "-O3 -Wall")

# set default build type to Release
if (NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE "Release" CACHE STRING "Choose the type of build, options are: Debug Release RelWithDebInfo MinSizeRel." FORCE)
endif ()

set(headers
        source/MDParameters.h
        source/ParameterIO.h
        source/ParameterValidityChecker.h
        source/CoordinatesAndVelocitiesInitializer.h
        source/Timer.h
        source/TrajectoryFileWriter.h
        source/MDSimulation.h
        source/MDRun.h
        source/MDRunOutput.h
        source/InteractionCalculator.h
        source/RadialDistribution.h
        source/InstantaneousRadialDistribution.h
        source/AveragedRadialDistribution.h
        source/PeriodicBoundaryConditions.h
        source/CenterOfMassCalculator.h
        source/RandomNumberGenerator.h
        )

set(sources
        source/MDParameters.cc
        source/ParameterIO.cc
        source/ParameterValidityChecker.cc
        source/CoordinatesAndVelocitiesInitializer.cc
        source/Timer.cc
        source/TrajectoryFileWriter.cc
        source/MDSimulation.cc
        source/MDRun.cc
        source/MDRunOutput.cc
        source/InteractionCalculator.cc
        source/InstantaneousRadialDistribution.cc
        source/AveragedRadialDistribution.cc
        source/PeriodicBoundaryConditions.cc
        source/CenterOfMassCalculator.cc
        source/RandomNumberGenerator.cc
        )

add_library(mdatomLib ${sources} ${headers})
set_target_properties(mdatomLib PROPERTIES POSITION_INDEPENDENT_CODE ON)
target_include_directories(mdatomLib PUBLIC source)

add_executable(mdatom main.cc)
target_link_libraries(mdatom mdatomLib)
