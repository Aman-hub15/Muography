# =============================================================================
# MuoTomoG4 - Parts 1 and 2: rectangular / triangular bar trackers, EcoMug muons, PoCA
# =============================================================================
cmake_minimum_required(VERSION 3.16...3.27)
project(MuoTomoG4 CXX)

# All UI and visualisation drivers this Geant4 was built with (missing ones are
# skipped, not an error). Geant4_USE_FILE sets the same C++ standard (17) and
# flags Geant4 itself was compiled with.
find_package(Geant4 REQUIRED ui_all vis_all)
include(${Geant4_USE_FILE})

set(ECOMUG_DIR ${PROJECT_SOURCE_DIR}/external/EcoMug)
if(NOT EXISTS ${ECOMUG_DIR}/EcoMug.h)
  message(FATAL_ERROR "external/EcoMug/EcoMug.h not found - run scripts/get_ecomug.sh")
endif()

include_directories(${PROJECT_SOURCE_DIR}/include ${ECOMUG_DIR})
file(GLOB sources ${PROJECT_SOURCE_DIR}/src/*.cc)   # re-run cmake after adding files
file(GLOB headers ${PROJECT_SOURCE_DIR}/include/*.hh)

add_executable(muotomo muotomo.cc ${sources} ${headers})
target_link_libraries(muotomo ${Geant4_LIBRARIES})

# macros and scripts next to the executable, so everything runs from build/
foreach(f calib.mac calib_tri.mac part1_1h.mac quick_test.mac quick_test_tri.mac quick_test_module.mac calib_module.mac vis.mac)
  configure_file(${PROJECT_SOURCE_DIR}/macros/${f} ${PROJECT_BINARY_DIR}/${f} COPYONLY)
endforeach()
file(COPY ${PROJECT_SOURCE_DIR}/scripts/run_imaging.sh DESTINATION ${PROJECT_BINARY_DIR}
     FILE_PERMISSIONS OWNER_READ OWNER_WRITE OWNER_EXECUTE GROUP_READ GROUP_EXECUTE WORLD_READ WORLD_EXECUTE)
