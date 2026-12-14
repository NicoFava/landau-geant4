cmake_minimum_required(VERSION 3.20)
project(landau_sim LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# Batch mode only: no Qt/OpenGL UI or Vis components requested
find_package(Geant4 REQUIRED)
include(${Geant4_USE_FILE})

set(SIM_SOURCES
    src/ActionInitialization.cc
    src/DetectorConstruction.cc
    src/DetectorMessenger.cc
    src/EventAction.cc
    src/PhysicsList.cc
    src/PrimaryGeneratorAction.cc
    src/RunAction.cc
    src/StackingAction.cc
    src/StackingMessenger.cc
    src/SteppingAction.cc
    src/main.cc
)

add_executable(landau_sim ${SIM_SOURCES})
target_include_directories(landau_sim PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_link_libraries(landau_sim PRIVATE ${Geant4_LIBRARIES})
target_compile_options(landau_sim PRIVATE -Wall -Wextra)
