cmake_minimum_required(VERSION 3.16)
project(mintz VERSION 0.1.0 LANGUAGES C CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release)
endif()

include(GNUInstallDirs)

add_library(mintz SHARED src/Mesh.cpp src/capi.cpp src/vtk_reader.cpp src/vtu_reader.cpp src/vtk_writer.cpp)
# optional: needed to read compressed .vtu files
find_package(ZLIB)
if(ZLIB_FOUND)
  target_link_libraries(mintz PRIVATE ZLIB::ZLIB)
  target_compile_definitions(mintz PRIVATE MINTZ_HAVE_ZLIB)
endif()
target_include_directories(mintz PUBLIC
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
  $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>)
set_target_properties(mintz PROPERTIES VERSION ${PROJECT_VERSION}
  SOVERSION ${PROJECT_VERSION_MAJOR} WINDOWS_EXPORT_ALL_SYMBOLS ON)

install(TARGETS mintz
  LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
  ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
  RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
install(DIRECTORY include/ DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})

include(CTest)

option(MINTZ_BUILD_EXAMPLES "Build the example programs" ON)
if(MINTZ_BUILD_EXAMPLES)
  add_executable(visualize_pullback examples/visualize_pullback.c)
  target_link_libraries(visualize_pullback mintz)
  if(UNIX)
    target_link_libraries(visualize_pullback m)
  endif()
  if(BUILD_TESTING)
    add_test(NAME visualize_pullback COMMAND visualize_pullback)
  endif()
endif()

if(BUILD_TESTING)
  if(UNIX)
    link_libraries(m)  # the maths library is separate on Linux
  endif()
  add_executable(test_pullback tests/test_pullback.cpp)
  target_link_libraries(test_pullback mintz)
  # internal vector helpers
  target_include_directories(test_pullback PRIVATE src)
  add_test(NAME pullback COMMAND test_pullback)

  add_executable(test_coordinates tests/test_coordinates.cpp)
  target_link_libraries(test_coordinates mintz)
  target_include_directories(test_coordinates PRIVATE src)
  add_test(NAME coordinates COMMAND test_coordinates)

  add_executable(test_capi tests/test_capi.c)
  target_link_libraries(test_capi mintz)
  add_test(NAME capi COMMAND test_capi)

  add_executable(test_simple_pullback tests/test_simple_pullback.c)
  target_link_libraries(test_simple_pullback mintz)
  add_test(NAME simple_pullback COMMAND test_simple_pullback)

  add_executable(test_read_vtk tests/test_read_vtk.c)
  target_link_libraries(test_read_vtk mintz)
  add_test(NAME read_vtk COMMAND test_read_vtk ${CMAKE_CURRENT_SOURCE_DIR}/tests/data
    $<IF:$<BOOL:${ZLIB_FOUND}>,zlib,nozlib>)
endif()
