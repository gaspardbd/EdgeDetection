cmake_minimum_required(VERSION 2.6)

project(boundary)
add_library(Shape
            flst.cpp
            shape.h shape.cpp
            tree.h tree.cpp)

option(BOUNDARY "Store boundary of shapes" ON)
if(BOUNDARY)
    add_definitions(-DBOUNDARY)
endif()

#add_subdirectory(libImage)
#add_executable(check_FLST check_FLST.cpp)
#target_link_libraries(check_FLST image Shape)

#add_executable(test_FLST test_FLST.cpp)
#target_link_libraries(test_FLST image Shape)

#add_executable(test_oldFLST test_oldFLST.cpp ClassicalFLST/oldFlst.cpp)
#target_link_libraries(test_oldFLST image Shape)

find_package(Imagine)
if(Imagine_FOUND)
  add_executable(boundaries main.cpp)
  ImagineUseModules(boundaries Images)
  target_link_libraries(boundaries Shape)

  #add_executable(DMM projet/main_dmm.cpp projet/tools.h projet/tools.cpp projet/tools_dmm.h projet/tools_dmm.cpp)
  #ImagineUseModules(DMM Images)
  #target_link_libraries(DMM Shape)

  add_executable(DMM-MCB projet/main_dmmmcb.cpp projet/tools.h projet/tools.cpp projet/tools_dmm.h projet/tools_dmm.cpp)
  ImagineUseModules(DMM-MCB Images)
  target_link_libraries(DMM-MCB Shape)

  add_executable(DMM-MRB projet/main_dmmmrb.cpp projet/tools.h projet/tools.cpp projet/tools_dmm.h projet/tools_dmm.cpp)
  ImagineUseModules(DMM-MRB Images)
  target_link_libraries(DMM-MRB Shape)

  add_executable(DMM-MCRB projet/main_dmmmcrb.cpp projet/tools.h projet/tools.cpp projet/tools_dmm.h projet/tools_dmm.cpp)
  ImagineUseModules(DMM-MCRB Images)
  target_link_libraries(DMM-MCRB Shape)

  add_executable(TMA-MCB projet/main_tmamcb.cpp projet/tools.h projet/tools.cpp)
  ImagineUseModules(TMA-MCB Images)
  target_link_libraries(TMA-MCB Shape)

  add_executable(TMA-MRB projet/main_tmamrb.cpp projet/tools.h projet/tools.cpp)
  ImagineUseModules(TMA-MRB Images)
  target_link_libraries(TMA-MRB Shape)

  add_executable(TMA-MCRB projet/main_tmamcrb.cpp projet/tools.h projet/tools.cpp)
  ImagineUseModules(TMA-MCRB Images)
  target_link_libraries(TMA-MCRB Shape)
endif()
