#----------------------------------------------------------------------------
# SipmScint - Geant4 optical simulation of hexagonal scintillator tiles
# read out by SiPMs (SND@LHC fast timing layer).
#
#   mkdir build && cd build
#   cmake .. && make -j$(nproc)
#
# Every src/*.cc is compiled; macros/ and data/ are copied into the build
# folder, so the program can be run from there with relative macro paths.
#----------------------------------------------------------------------------
cmake_minimum_required(VERSION 3.16...3.31)
project(SipmScint)

find_package(Geant4 REQUIRED ui_all vis_all)
include(${Geant4_USE_FILE})

file(GLOB sources ${PROJECT_SOURCE_DIR}/src/*.cc)
file(GLOB headers ${PROJECT_SOURCE_DIR}/include/*.hh)

add_executable(SipmScint SipmScint.cc ${sources} ${headers})
target_include_directories(SipmScint PRIVATE ${PROJECT_SOURCE_DIR}/include)
target_link_libraries(SipmScint ${Geant4_LIBRARIES})
target_compile_features(SipmScint PRIVATE cxx_std_17)

# Data files (e.g. data/pde_S14160-3050HS.txt for /sipm/optics/pdeFile).
# The built-in S14160 PDE curve does not need them.
file(GLOB datafiles RELATIVE ${PROJECT_SOURCE_DIR} data/*.txt)
foreach(d ${datafiles})
  configure_file(${PROJECT_SOURCE_DIR}/${d} ${PROJECT_BINARY_DIR}/${d} COPYONLY)
endforeach()

# Macros, with their sub-folders. Re-run cmake after adding a new macro.
file(GLOB_RECURSE macros RELATIVE ${PROJECT_SOURCE_DIR} macros/*.mac)
foreach(m ${macros})
  configure_file(${PROJECT_SOURCE_DIR}/${m} ${PROJECT_BINARY_DIR}/${m} COPYONLY)
endforeach()
