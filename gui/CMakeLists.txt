# =========================================
#
# GROOPS GUI (Qt 6.4 or newer)
#
# mkdir build && cd build
# cmake .. -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX=$HOME/groops
# cmake --build . --parallel 4
# cmake --install .
#
# =========================================

cmake_minimum_required(VERSION 3.16)

project(groopsGui LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

find_package(Qt6 6.4 REQUIRED COMPONENTS Widgets)
qt_standard_project_setup()
set(CMAKE_AUTORCC ON)

# parser and basic classes of GROOPS are compiled into the GUI
set(GROOPS_SOURCE_DIR "${CMAKE_CURRENT_SOURCE_DIR}/../source" CACHE PATH "Directory of the GROOPS source code")

set(SOURCES
    main.cpp
    base/importGroops.h
    base/xml.cpp                              base/xml.h
    base/schema.cpp                           base/schema.h
    tree/tree.cpp                             tree/tree.h
    tree/treeItem.cpp                         tree/treeItem.h
    tree/treeElement.cpp                      tree/treeElement.h
    tree/treeElementSimple.cpp                tree/treeElementSimple.h
    tree/treeElementBool.cpp                  tree/treeElementBool.h
    tree/treeElementFileName.cpp              tree/treeElementFileName.h
    tree/treeElementTime.cpp                  tree/treeElementTime.h
    tree/treeElementComplex.cpp               tree/treeElementComplex.h
    tree/treeElementSequence.cpp              tree/treeElementSequence.h
    tree/treeElementChoice.cpp                tree/treeElementChoice.h
    tree/treeElementAdd.cpp                   tree/treeElementAdd.h
    tree/treeElementGlobal.cpp                tree/treeElementGlobal.h
    tree/treeElementProgram.cpp               tree/treeElementProgram.h
    tree/treeElementComment.cpp               tree/treeElementComment.h
    tree/treeElementUnknown.cpp               tree/treeElementUnknown.h
    tree/treeElementInputfileVariables.cpp    tree/treeElementInputfileVariables.h
                                              tree/treeElementLoopCondition.h
    tree/variableCompleter.cpp                tree/variableCompleter.h
    executeDialog/executeDialog.cpp           executeDialog/executeDialog.h           executeDialog/executeDialog.ui
    findReplaceDock/findReplaceDock.cpp       findReplaceDock/findReplaceDock.h       findReplaceDock/findReplaceDock.ui
    programDialog/programDialog.cpp           programDialog/programDialog.h           programDialog/programDialog.ui
    settingsDialog/settingsCommandDialog.cpp  settingsDialog/settingsCommandDialog.h  settingsDialog/settingsCommandDialog.ui
    settingsDialog/settingsPathDialog.cpp     settingsDialog/settingsPathDialog.h     settingsDialog/settingsPathDialog.ui
    addVariableDialog/addVariableDialog.cpp   addVariableDialog/addVariableDialog.h   addVariableDialog/addVariableDialog.ui
    mainWindow/mainWindow.cpp                 mainWindow/mainWindow.h                 mainWindow/mainWindow.ui
    mainWindow/sideBar.cpp                    mainWindow/sideBar.h
    mainWindow/tabs.cpp                       mainWindow/tabs.h
    resources/icons.qrc
    ${GROOPS_SOURCE_DIR}/parser/expressionParser.cpp
    ${GROOPS_SOURCE_DIR}/parser/stringParser.cpp
    ${GROOPS_SOURCE_DIR}/base/format.cpp
    ${GROOPS_SOURCE_DIR}/base/time.cpp
    ${GROOPS_SOURCE_DIR}/base/constants.cpp
)
if(WIN32)
  list(APPEND SOURCES resources/groops.rc) # application icon
elseif(APPLE)
  set(MACOSX_BUNDLE_ICON_FILE groops.icns)
  set(GROOPS_MACOSX_ICON "${CMAKE_CURRENT_SOURCE_DIR}/resources/groops.icns")
  set_source_files_properties("${GROOPS_MACOSX_ICON}" PROPERTIES MACOSX_PACKAGE_LOCATION "Resources")
  list(APPEND SOURCES "${GROOPS_MACOSX_ICON}")
endif()

qt_add_executable(groopsGui WIN32 MACOSX_BUNDLE ${SOURCES})

target_include_directories(groopsGui PRIVATE ${CMAKE_CURRENT_SOURCE_DIR} ${GROOPS_SOURCE_DIR})
target_link_libraries(groopsGui PRIVATE Qt6::Widgets)
set_target_properties(groopsGui PROPERTIES INSTALL_RPATH_USE_LINK_PATH TRUE) # find Qt libraries outside the system directories

install(TARGETS groopsGui BUNDLE DESTINATION ${CMAKE_INSTALL_BINDIR} RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
