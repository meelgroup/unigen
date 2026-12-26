# Copyright (c) 2017, Mate Soos
#
# Permission is hereby granted, free of charge, to any person obtaining a copy
# of this software and associated documentation files (the "Software"), to deal
# in the Software without restriction, including without limitation the rights
# to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
# copies of the Software, and to permit persons to whom the Software is
# furnished to do so, subject to the following conditions:
#
# The above copyright notice and this permission notice shall be included in
# all copies or substantial portions of the Software.
#
# THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
# IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
# FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
# AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
# LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
# OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN
# THE SOFTWARE.

cmake_minimum_required(VERSION 3.20 FATAL_ERROR)

# -----------------------------------------------------------------------------
# Make RelWithDebInfo the default build type if otherwise not set
# -----------------------------------------------------------------------------
set(build_types Debug Release RelWithDebInfo MinSizeRel)
if(NOT CMAKE_BUILD_TYPE)
    message(STATUS "You can choose the type of build, options are:${build_types}")
    set(CMAKE_BUILD_TYPE RelWithDebInfo CACHE STRING
        "Options are ${build_types}"
        FORCE
    )

    # Provide drop down menu options in cmake-gui
    set_property(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS ${build_types})
endif()
message(STATUS "Doing a ${CMAKE_BUILD_TYPE} build")

# -----------------------------------------------------------------------------
# Option to enable/disable assertions
# -----------------------------------------------------------------------------

# Filter out definition of NDEBUG from the default build configuration flags.
# We will add this ourselves if we want to disable assertions
foreach(build_config ${build_types})
    string(TOUPPER ${build_config} upper_case_build_config)
    foreach(language CXX C)
        set(VAR_TO_MODIFY "CMAKE_${language}_FLAGS_${upper_case_build_config}")
        string(REGEX REPLACE "(^| )[/-]D *NDEBUG($| )"
                             " "
                             replacement
                             "${${VAR_TO_MODIFY}}")
        set(${VAR_TO_MODIFY} "${replacement}" CACHE STRING "Default flags for ${build_config} configuration" FORCE)
    endforeach()
endforeach()

set(CMAKE_FIND_PACKAGE_NO_PACKAGE_REGISTRY ON)
set(CMAKE_EXPORT_PACKAGE_REGISTRY OFF)
project(unigen)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_C_STANDARD 99)
set(CMAKE_CXX_STANDARD 23)
set(CMAKE_POSITION_INDEPENDENT_CODE ON)
include(GenerateExportHeader)
include(GNUInstallDirs)

message(STATUS "LIB directory is '${CMAKE_INSTALL_LIBDIR}'")
message(STATUS "BIN directory is '${CMAKE_INSTALL_BINDIR}'")

# contains some library search cmake scripts
list(APPEND CMAKE_MODULE_PATH ${PROJECT_SOURCE_DIR}/cmake)

# generate JSON file of compile commands -- useful for code extension
set(CMAKE_EXPORT_COMPILE_COMMANDS 1)

option(BUILD_PYTHON_EXTENSION "Build the pyunigen Python extension module" OFF)

# static compilation
option(BUILD_SHARED_LIBS "Build the shared library" ON)
# STATIC_BINARY: link the unigen executable fully statically. Defaults to ON
# with BUILD_SHARED_LIBS=OFF, but can be turned off independently.
if(NOT BUILD_SHARED_LIBS)
    option(STATIC_BINARY "Link the unigen binary fully statically" ON)
else()
    option(STATIC_BINARY "Link the unigen binary fully statically" OFF)
endif()

set(THREADS_PREFER_PTHREAD_FLAG ON)
find_package(Threads REQUIRED)

if((${CMAKE_SYSTEM_NAME} MATCHES "Linux") OR (${CMAKE_SYSTEM_NAME} MATCHES "Darwin"))
    if(STATIC_BINARY AND ${CMAKE_SYSTEM_NAME} MATCHES "Linux")
        message(STATUS "Linking unigen binary fully statically")
        set(CMAKE_EXE_LINKER_FLAGS
            "${CMAKE_EXE_LINKER_FLAGS} -static -static-libgcc -static-libstdc++")

        # CMake probes the compiler without -static, so its captured
        # CMAKE_<LANG>_IMPLICIT_LINK_LIBRARIES name the *shared* libgcc/libatomic
        # variants (gcc_s, gcc_s_asneeded, atomic_asneeded) whose .a counterparts
        # don't exist. Under -static -static-libgcc -static-libstdc++ the gcc/clang
        # driver links libgcc.a + libgcc_eh.a + libstdc++.a itself, so we don't
        # need CMake to re-inject anything. Clear both lists outright rather than
        # playing whack-a-mole with distro-specific names.
        set(CMAKE_C_IMPLICIT_LINK_LIBRARIES   "")
        set(CMAKE_CXX_IMPLICIT_LINK_LIBRARIES "")
    endif()
endif()

option(SANITIZE "Use Clang sanitizers. You MUST use clang++ as the compiler for this to work" OFF)
if(SANITIZE)
    message(WARNING " --Using clang sanitizers -- you MUST use clang++ or the compile WILL fail")
    add_compile_options("-fsanitize=address")
    add_link_options("-fsanitize=address")
    add_link_options("-fsanitize=undefined")
    add_compile_options("-fsanitize=undefined")
    add_compile_options("-fsanitize=null")
    add_compile_options("-fsanitize=alignment")
    add_compile_options("-fno-sanitize-recover")
    add_compile_options("-fsanitize=return")
    add_compile_options("-fsanitize=bounds")
    add_compile_options("-fsanitize=bool")
    add_compile_options("-fsanitize=enum")
    add_compile_options("-fsanitize=float-cast-overflow")
    add_compile_options("$<$<CONFIG:RelWithDebInfo>:-D_GLIBCXX_ASSERTIONS>")
endif()

include(CheckCXXCompilerFlag)
macro(add_cxx_flag_if_supported flagname)
  check_cxx_compiler_flag("${flagname}" HAVE_FLAG_${flagname})

  if(HAVE_FLAG_${flagname})
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} ${flagname}")
  endif()
endmacro()

option(ENABLE_ASSERTIONS "Build with assertions enabled" ON)
message(STATUS "build type is ${CMAKE_BUILD_TYPE}")
if(CMAKE_BUILD_TYPE STREQUAL "Release")
    set(ENABLE_ASSERTIONS OFF)
endif()

if(ENABLE_ASSERTIONS)
    # NDEBUG was already removed.
else()
    # Note this definition doesn't appear in the cache variables.
    add_compile_definitions(NDEBUG)
    add_cxx_flag_if_supported("-fno-stack-protector")
    add_compile_definitions(_FORTIFY_SOURCE=0)
endif()


# Note: O3 gives slight speed increase, 1 more solved from SAT Comp'14 @ 3600s
if(NOT MSVC)
    add_compile_options(-g)

    add_compile_options("$<$<CONFIG:RelWithDebInfo>:-O3>")

    add_compile_options("$<$<CONFIG:Release>:-O3>")
    add_compile_options("$<$<CONFIG:Release>:-g0>")

    add_compile_options("$<$<CONFIG:Debug>:-O0>")

else()
    # see https://msdn.microsoft.com/en-us/library/fwkeyyhe.aspx for details
    # /ZI = include debug info
    # /Wall = all warnings

    add_compile_options("$<$<CONFIG:RELWITHDEBINFO>:/Ox>")
    add_compile_options("$<$<CONFIG:RELWITHDEBINFO>:/ZI>")

    add_compile_options("$<$<CONFIG:RELEASE>:/Ox>")
    add_compile_options("$<$<CONFIG:RELEASE>:/DNDEBUG>")
    add_compile_options("$<$<CONFIG:RELEASE>:/ZI>")

    add_compile_options("$<$<CONFIG:DEBUG>:/Od>")

    if(NOT BUILD_SHARED_LIBS)
        # We statically link to reduce dependencies
        foreach(flag_var CMAKE_CXX_FLAGS CMAKE_CXX_FLAGS_DEBUG CMAKE_CXX_FLAGS_RELEASE CMAKE_CXX_FLAGS_MINSIZEREL CMAKE_CXX_FLAGS_RELWITHDEBINFO)
            # /MD -- Causes the application to use the multithread-specific and DLL-specific version of the run-time library.
            #        Defines _MT and _DLL and causes the compiler to place the library name MSVCRT.lib into the .obj file.
            if(${flag_var} MATCHES "/MD")
                string(REGEX REPLACE "/MD" "/MT" ${flag_var} "${${flag_var}}")
            endif()

            # /MDd	-- Defines _DEBUG, _MT, and _DLL and causes the application to use the debug multithread-specific and DLL-specific version of the run-time library.
            #          It also causes the compiler to place the library name MSVCRTD.lib into the .obj file.
            if(${flag_var} MATCHES "/MDd")
                string(REGEX REPLACE "/MDd" "/MTd" ${flag_var} "${${flag_var}}")
            endif()
        endforeach()

        # Creates a multithreaded executable (static) file using LIBCMT.lib.
        add_compile_options(/MT)
    endif()

    # buffers security check
    add_compile_options(/GS)

    # Proper warning level
    add_compile_options(/W1)

    # Disable STL used in DLL-boundary warning
    add_compile_options(/wd4251)
    add_compile_options(/D_CRT_SECURE_NO_WARNINGS)

    # Wall is MSVC's Weverything, so annoying unless used from the start
    # and with judiciously used warning disables
    # add_compile_options(/Wall)

    # /Za = only ansi C98 & C++11
    # /Za is not recommended for use, not tested, etc.
    # see: http://stackoverflow.com/questions/5489326/za-compiler-directive-does-not-compile-system-headers-in-vs2010
    # add_compile_options(/Za)

    add_compile_options(/fp:precise)

    # exception handling. s = The exception-handling model that catches C++ exceptions only and tells the compiler to assume that functions declared as extern "C" may throw an exception.
    # exception handling. c = If used with s (/EHsc), catches C++ exceptions only and tells the compiler to assume that functions declared as extern "C" never throw a C++ exception.
    add_compile_options(/EHsc)

    set(CMAKE_SHARED_LINKER_FLAGS "${CMAKE_SHARED_LINKER_FLAGS} /INCREMENTAL:NO")
    set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} /PDBCOMPRESS")
    set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} /STACK:1572864")

    set(DEF_INSTALL_CMAKE_DIR CMake)
endif()

option(ENABLE_TESTING "Enable testing" OFF)

if(NOT WIN32)
    add_cxx_flag_if_supported("-Wall")
    add_cxx_flag_if_supported("-Wextra")
    add_cxx_flag_if_supported("-Wunused")
    add_cxx_flag_if_supported("-Wsign-compare")
    if(NOT CMAKE_BUILD_TYPE STREQUAL "Release")
        add_cxx_flag_if_supported("-fno-omit-frame-pointer")
        add_cxx_flag_if_supported("-g")
    endif()
    add_cxx_flag_if_supported("-Wtype-limits")
    add_cxx_flag_if_supported("-Wuninitialized")
    add_cxx_flag_if_supported("-Wno-deprecated")
    add_cxx_flag_if_supported("-Wstrict-aliasing")
    add_cxx_flag_if_supported("-Wpointer-arith")
    add_cxx_flag_if_supported("-Wheader-guard")
    add_cxx_flag_if_supported("-msse4.2")
    if(NOT ENABLE_TESTING AND ${CMAKE_SYSTEM_NAME} MATCHES "Linux")
        add_cxx_flag_if_supported("-fvisibility=hidden")
    endif()
    add_cxx_flag_if_supported("-Wformat-nonliteral")
    add_cxx_flag_if_supported("-Winit-self")
    add_cxx_flag_if_supported("-Wparentheses")
    add_cxx_flag_if_supported("-Wunreachable-code")
endif()

if((NOT WIN32) AND (NOT ENABLE_TESTING))
    add_cxx_flag_if_supported("-fvisibility=hidden")
endif()

set(DEF_INSTALL_CMAKE_DIR lib/cmake/unigen)
set(UNIGEN_INSTALL_CMAKE_DIR ${DEF_INSTALL_CMAKE_DIR} CACHE PATH
    "Installation directory for unigen CMake files")

# -----------------------------------------------------------------------------
# Add GIT version
# -----------------------------------------------------------------------------
function(SetVersionNumber PREFIX VERSION_MAJOR VERSION_MINOR VERSION_PATCH)
  set(${PREFIX}_VERSION_MAJOR ${VERSION_MAJOR} PARENT_SCOPE)
  set(${PREFIX}_VERSION_MINOR ${VERSION_MINOR} PARENT_SCOPE)
  set(${PREFIX}_VERSION_PATCH ${VERSION_PATCH} PARENT_SCOPE)
  set(${PREFIX}_VERSION
        "${VERSION_MAJOR}.${VERSION_MINOR}.${VERSION_PATCH}"
        PARENT_SCOPE)
endfunction()

include("${CMAKE_CURRENT_SOURCE_DIR}/cmake/GetGitSHA1.cmake")
get_git_sha1(GIT_SHA1)
message(STATUS "GIT hash found: ${GIT_SHA1}")
file(READ "${CMAKE_CURRENT_SOURCE_DIR}/pyproject.toml" PYPROJECT_TOML)
string(REGEX MATCH "version = \"([0-9]+\\.[0-9]+\\.[0-9]+)\"" _ "${PYPROJECT_TOML}")
set(UNIGEN_FULL_VERSION "${CMAKE_MATCH_1}")
if(NOT UNIGEN_FULL_VERSION)
    message(FATAL_ERROR "Could not parse version from pyproject.toml")
endif()

string(REPLACE "." ";" UNIGEN_FULL_VERSION_LIST ${UNIGEN_FULL_VERSION})
SetVersionNumber("PROJECT" ${UNIGEN_FULL_VERSION_LIST})
message(STATUS "PROJECT_VERSION: ${PROJECT_VERSION}")
message(STATUS "PROJECT_VERSION_MAJOR: ${PROJECT_VERSION_MAJOR}")
message(STATUS "PROJECT_VERSION_MINOR: ${PROJECT_VERSION_MINOR}")
message(STATUS "PROJECT_VERSION_PATCH: ${PROJECT_VERSION_PATCH}")

# ----------
# manpage
# ----------
if(${CMAKE_SYSTEM_NAME} MATCHES "Linux" AND NOT EMSCRIPTEN)
    find_program(HELP2MAN_FOUND help2man)
    if(HELP2MAN_FOUND)
        add_custom_target(man_unigen
            ALL
            DEPENDS unigen-bin
        )

        add_custom_command(
            TARGET man_unigen
            POST_BUILD
            COMMAND help2man
            ARGS --version-string=${UNIGEN_FULL_VERSION} --help-option="-h" $<TARGET_FILE:unigen-bin> -o ${CMAKE_CURRENT_BINARY_DIR}/unigen.1
        )

        install(
            FILES ${CMAKE_CURRENT_BINARY_DIR}/unigen.1
            DESTINATION ${CMAKE_INSTALL_PREFIX}/man/man1)

        message(STATUS "Manpage will be created and installed")
    else()
        message(STATUS "Cannot find help2man, not creating manpage")
    endif()
else()
    message(STATUS "Not on Linux, not creating manpage")
endif()

set(CMAKE_LIBRARY_OUTPUT_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/lib)
set(CMAKE_ARCHIVE_OUTPUT_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/lib)

# Collect all compile definitions set so far into a string for embedding
# via @COMPILE_DEFINES@ in GitSHA1.cpp.in
get_directory_property(DirDefs COMPILE_DEFINITIONS)
set(COMPILE_DEFINES "")
foreach(d ${DirDefs})
    set(COMPILE_DEFINES "${COMPILE_DEFINES} -D${d}")
endforeach()
message(STATUS "All defines at startup: ${COMPILE_DEFINES}")

macro(unigen_add_public_header LIBTARGET HEADER)
    get_target_property(EXISTING_PUBLIC_HEADERS ${LIBTARGET} PUBLIC_HEADER)
    if(EXISTING_PUBLIC_HEADERS)
        list(APPEND EXISTING_PUBLIC_HEADERS "${HEADER}")
    else()
        # Do not append to empty list
        set(EXISTING_PUBLIC_HEADERS "${HEADER}")
    endif()
    set_target_properties(
        ${LIBTARGET}
        PROPERTIES
        PUBLIC_HEADER "${EXISTING_PUBLIC_HEADERS}"
     )
endmacro()

# -----------------------------------------------------------------------------
# Dependencies
# -----------------------------------------------------------------------------
# When building statically, prefer .a over .so for all find_library/find_package calls.
# In-tree deps (cryptominisat, arjun, …) are built directly and unaffected by this;
# it mainly controls how system libs are resolved.
if(NOT BUILD_SHARED_LIBS)
    set(CMAKE_FIND_LIBRARY_SUFFIXES ".a" ".so" ".dylib")
endif()
find_package(PkgConfig REQUIRED)
if(APPLE)
    execute_process(COMMAND brew --prefix OUTPUT_VARIABLE _homebrew_prefix OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
    if(_homebrew_prefix)
        set(ENV{PKG_CONFIG_PATH} "${_homebrew_prefix}/lib/pkgconfig:$ENV{PKG_CONFIG_PATH}")
    endif()
endif()
# A source-built static GMP typically lacks -fPIC and cannot go into the
# Python extension (.so) on Linux, so look for the shared ones then
if(BUILD_PYTHON_EXTENSION AND UNIX AND NOT APPLE)
    set(_saved_find_suffixes "${CMAKE_FIND_LIBRARY_SUFFIXES}")
    unset(CMAKE_FIND_LIBRARY_SUFFIXES)
endif()
pkg_check_modules(GMP REQUIRED IMPORTED_TARGET gmp)
find_library(GMPXX_LIBRARY NAMES gmpxx HINTS ${GMP_LIBRARY_DIRS})
if(GMPXX_LIBRARY)
    get_property(_gmp_iface_libs TARGET PkgConfig::GMP PROPERTY INTERFACE_LINK_LIBRARIES)
    set_property(TARGET PkgConfig::GMP PROPERTY INTERFACE_LINK_LIBRARIES "${GMPXX_LIBRARY}" ${_gmp_iface_libs})
endif()
pkg_check_modules(MPFR REQUIRED IMPORTED_TARGET mpfr)
if(BUILD_PYTHON_EXTENSION AND UNIX AND NOT APPLE)
    set(CMAKE_FIND_LIBRARY_SUFFIXES "${_saved_find_suffixes}")
endif()
# pkg_check_modules resolves libraries via pkg-config, which ignores
# CMAKE_FIND_LIBRARY_SUFFIXES and may return .so paths even when we need
# .a for a fully static binary.  Override GMP and MPFR targets here.
if(STATIC_BINARY)
    # MPFR: its interface is just the mpfr library itself.
    find_library(_MPFR_STATIC_LIB NAMES libmpfr.a
        HINTS /usr/local/lib ${MPFR_LIBRARY_DIRS} NO_DEFAULT_PATH)
    if(NOT _MPFR_STATIC_LIB)
        find_library(_MPFR_STATIC_LIB NAMES libmpfr.a HINTS ${MPFR_LIBRARY_DIRS})
    endif()
    if(_MPFR_STATIC_LIB)
        set_property(TARGET PkgConfig::MPFR PROPERTY INTERFACE_LINK_LIBRARIES "${_MPFR_STATIC_LIB}")
        message(STATUS "Static MPFR: ${_MPFR_STATIC_LIB}")
    else()
        message(WARNING "Static libmpfr.a not found; static link may fail")
    endif()
    # GMP: its interface is [gmpxx, gmp].  Find static gmp and rebuild the list,
    # keeping the already-resolved gmpxx path (which find_library got right via suffix order).
    find_library(_GMP_STATIC_LIB NAMES libgmp.a
        HINTS /usr/local/lib ${GMP_LIBRARY_DIRS} NO_DEFAULT_PATH)
    if(NOT _GMP_STATIC_LIB)
        find_library(_GMP_STATIC_LIB NAMES libgmp.a HINTS ${GMP_LIBRARY_DIRS})
    endif()
    if(_GMP_STATIC_LIB)
        if(GMPXX_LIBRARY)
            set_property(TARGET PkgConfig::GMP PROPERTY INTERFACE_LINK_LIBRARIES
                "${GMPXX_LIBRARY}" "${_GMP_STATIC_LIB}")
        else()
            set_property(TARGET PkgConfig::GMP PROPERTY INTERFACE_LINK_LIBRARIES "${_GMP_STATIC_LIB}")
        endif()
        message(STATUS "Static GMP: ${_GMP_STATIC_LIB}")
    else()
        message(WARNING "Static libgmp.a not found; static link may fail")
    endif()
endif()

# MSYS2's gmp.h declares the DLL symbols unless told that we link libgmp.a
if(WIN32 AND NOT BUILD_SHARED_LIBS)
    add_compile_definitions(GMP_STATICLIB)
endif()

include(FetchContent)
# FetchContent_Populate with declared details is deprecated in CMake 3.30+ (CMP0169).
# We call it intentionally to clone-only without add_subdirectory, so silence the warning.
if(POLICY CMP0169)
    cmake_policy(SET CMP0169 OLD)
endif()


# Deps built in-tree must not build their own tests: their gtest targets clash
set(_unigen_enable_testing ${ENABLE_TESTING})
set(ENABLE_TESTING OFF)
set(CMAKE_POLICY_DEFAULT_CMP0077 NEW)

# Fixed versions, so building a release from source gets the code it was tested with: bump them
# when releasing. FetchContent keeps the first declaration of a name, so these also override the
# master branches that CryptoMiniSat and Arjun fetch their own dependencies from.
macro(declare_pinned_deps)
    FetchContent_Declare(cryptominisat5
        GIT_REPOSITORY https://github.com/msoos/cryptominisat
        GIT_TAG        release/v5.20.0
        GIT_SHALLOW    TRUE)
    FetchContent_Declare(arjun
        GIT_REPOSITORY https://github.com/meelgroup/arjun.git
        GIT_TAG        release/v2.13.0
        GIT_SHALLOW    TRUE)
    FetchContent_Declare(approxmc
        GIT_REPOSITORY https://github.com/meelgroup/approxmc.git
        GIT_TAG        release/v4.4.5
        GIT_SHALLOW    TRUE)
    FetchContent_Declare(cadical
        GIT_REPOSITORY https://github.com/meelgroup/cadical
        GIT_TAG        rel-3.0.1-meel.2
        GIT_SHALLOW    TRUE)
    FetchContent_Declare(cadiback
        GIT_REPOSITORY https://github.com/meelgroup/cadiback
        GIT_TAG        rel-0.4.0
        GIT_SHALLOW    TRUE)
    FetchContent_Declare(sbva
        GIT_REPOSITORY https://github.com/meelgroup/SBVA.git
        GIT_TAG        release/v1.3.0
        GIT_SHALLOW    TRUE)
endmacro()

# ---- cadical, cadiback, sbva (deps of cryptominisat and arjun) ----
# Not used by unigen directly. Pre-built ones are imported so arjun's exported
# target resolves them to library paths, not bare -l flags. Sibling repos are
# added here, else cryptominisat and arjun would fetch them from GitHub and mix
# them with the sibling cryptominisat and arjun.
foreach(_dep cadical cadiback sbva)
    set(${_dep}_DIR "" CACHE PATH "${_dep} build dir containing ${_dep}Config.cmake. Auto-resolved if empty.")
    if(TARGET ${_dep})
    elseif(${_dep}_DIR)
        find_package(${_dep} CONFIG REQUIRED HINTS "${${_dep}_DIR}")
        message(STATUS "${_dep}: using pre-built at ${${_dep}_DIR}")
    elseif(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/../${_dep}/CMakeLists.txt")
        add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/../${_dep}"
                         "${CMAKE_CURRENT_BINARY_DIR}/${_dep}-build")
        message(STATUS "${_dep}: using sibling repo")
    endif()
endforeach()

# ---- CryptoMiniSat5 ----
set(cryptominisat5_DIR "" CACHE PATH "cryptominisat5 install/build prefix (contains lib/cmake/cryptominisat5/). Auto-resolved if empty.")
if(NOT TARGET cryptominisat5)
    if(cryptominisat5_DIR)
        find_package(cryptominisat5 CONFIG REQUIRED HINTS "${cryptominisat5_DIR}")
        message(STATUS "CryptoMiniSat5: using pre-built at ${cryptominisat5_DIR}")
    elseif(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/../cryptominisat/CMakeLists.txt")
        add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/../cryptominisat"
                         "${CMAKE_CURRENT_BINARY_DIR}/cryptominisat-build")
        message(STATUS "CryptoMiniSat5: using sibling repo")
    else()
        declare_pinned_deps()
        FetchContent_MakeAvailable(cryptominisat5)
        message(STATUS "CryptoMiniSat5: fetched from GitHub")
    endif()
endif()

# ---- Arjun ----
set(arjun_DIR "" CACHE PATH "arjun install/build prefix (contains lib/cmake/arjun/). Auto-resolved if empty.")
if(NOT TARGET arjun)
    if(arjun_DIR)
        find_package(arjun CONFIG REQUIRED HINTS "${arjun_DIR}")
        message(STATUS "Arjun: using pre-built at ${arjun_DIR}")
    elseif(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/../arjun/CMakeLists.txt")
        add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/../arjun"
                         "${CMAKE_CURRENT_BINARY_DIR}/arjun-build")
        message(STATUS "Arjun: using sibling repo")
    else()
        declare_pinned_deps()
        FetchContent_MakeAvailable(arjun)
        message(STATUS "Arjun: fetched from GitHub")
    endif()
endif()

# ---- ApproxMC ----
set(approxmc_DIR "" CACHE PATH "approxmc install/build prefix (contains lib/cmake/approxmc/). Auto-resolved if empty.")
if(NOT TARGET approxmc)
    if(approxmc_DIR)
        find_package(approxmc CONFIG REQUIRED HINTS "${approxmc_DIR}")
        message(STATUS "ApproxMC: using pre-built at ${approxmc_DIR}")
    elseif(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/../approxmc/CMakeLists.txt")
        add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/../approxmc"
                         "${CMAKE_CURRENT_BINARY_DIR}/approxmc-build")
        message(STATUS "ApproxMC: using sibling repo")
    else()
        declare_pinned_deps()
        FetchContent_MakeAvailable(approxmc)
        message(STATUS "ApproxMC: fetched from GitHub")
    endif()
endif()
set(ENABLE_TESTING ${_unigen_enable_testing})

option(NOZLIB "Don't use zlib" OFF)
if(NOT NOZLIB AND NOT (NOT BUILD_SHARED_LIBS AND WIN32))
    find_package(ZLIB)
    if(ZLIB_FOUND)
        message(STATUS "OK, Found ZLIB!")
        add_compile_definitions(USE_ZLIB)
    else()
        message(STATUS "WARNING: Did not find ZLIB, gzipped file support will be disabled")
    endif()
endif()

# -----------------------------------------------------------------------------
# Provide an export name to be used by targets that wish to export themselves.
# -----------------------------------------------------------------------------
set(UNIGEN_EXPORT_NAME "unigenTargets")

add_subdirectory(src src-unigen)

# Activated by scikit-build-core via -DBUILD_PYTHON_EXTENSION=ON
if(BUILD_PYTHON_EXTENSION)
    find_package(Python REQUIRED COMPONENTS Interpreter Development.Module)
    python_add_library(pyunigen MODULE WITH_SOABI python/src/pyunigen.cpp)
    target_compile_definitions(pyunigen PRIVATE UNIGEN_FULL_VERSION="${UNIGEN_FULL_VERSION}")
    target_link_libraries(pyunigen PRIVATE unigen approxmc arjun PkgConfig::GMP PkgConfig::MPFR)
    target_compile_features(pyunigen PRIVATE cxx_std_23)
    # Only the extension goes into the wheel, not the library, headers or binary
    install(TARGETS pyunigen DESTINATION . COMPONENT python)
endif()

# -----------------------------------------------------------------------------
# Add uninstall target for makefiles
# -----------------------------------------------------------------------------
configure_file(
    "${CMAKE_CURRENT_SOURCE_DIR}/cmake/cmake_uninstall.cmake.in"
    "${CMAKE_CURRENT_BINARY_DIR}/cmake_uninstall.cmake"
    IMMEDIATE @ONLY
)

add_custom_target(uninstall_unigen
    COMMAND ${CMAKE_COMMAND} -P ${CMAKE_CURRENT_BINARY_DIR}/cmake_uninstall.cmake
)

# -----------------------------------------------------------------------------
# Testing
# -----------------------------------------------------------------------------
if(ENABLE_TESTING)
    enable_testing()

    message(STATUS "Testing is enabled")
    set(UNIT_TEST_EXE_SUFFIX "Tests" CACHE STRING "Suffix for Unit test executable")
    add_subdirectory(tests)

else()
    message(WARNING "Testing is disabled")
endif()

# -----------------------------------------------------------------------------
# Export our targets so that other CMake based projects can interface with
# the build of unigen in the build-tree
# -----------------------------------------------------------------------------
set(UNIGEN_TARGETS_FILENAME "unigenTargets.cmake")
set(UNIGEN_CONFIG_FILENAME "unigenConfig.cmake")

# Export targets
export(
    TARGETS unigen
    FILE "${CMAKE_CURRENT_BINARY_DIR}/${UNIGEN_TARGETS_FILENAME}"
)

# Build-tree config (absolute paths, for use without installation)
configure_file(
    "${CMAKE_CURRENT_SOURCE_DIR}/cmake/unigenConfig-buildtree.cmake.in"
    "${CMAKE_CURRENT_BINARY_DIR}/${UNIGEN_CONFIG_FILENAME}"
    @ONLY
)

# Export this package to the CMake user package registry
# Now the user can just use find_package(unigen) on their system
export(PACKAGE unigen)

# Install-tree config and version files (relocatable via CMakePackageConfigHelpers)
set(UNIGEN_INSTALL_INCLUDEDIR "${CMAKE_INSTALL_INCLUDEDIR}")
set(UNIGEN_VERSION_FILENAME "unigenConfigVersion.cmake")

include(CMakePackageConfigHelpers)
configure_package_config_file(unigenConfig.cmake.in
    "${CMAKE_CURRENT_BINARY_DIR}/${CMAKE_FILES_DIRECTORY}/${UNIGEN_CONFIG_FILENAME}"
    INSTALL_DESTINATION "${UNIGEN_INSTALL_CMAKE_DIR}"
    PATH_VARS UNIGEN_INSTALL_INCLUDEDIR
)

write_basic_package_version_file(
    "${CMAKE_CURRENT_BINARY_DIR}/${UNIGEN_VERSION_FILENAME}"
    VERSION ${PROJECT_VERSION}
    COMPATIBILITY SameMajorVersion
)

install(FILES
    "${CMAKE_CURRENT_BINARY_DIR}/${CMAKE_FILES_DIRECTORY}/${UNIGEN_CONFIG_FILENAME}"
    "${CMAKE_CURRENT_BINARY_DIR}/${UNIGEN_VERSION_FILENAME}"
    DESTINATION "${UNIGEN_INSTALL_CMAKE_DIR}"
)

# Install the export set for use with the install-tree
install(
    EXPORT ${UNIGEN_EXPORT_NAME}
    DESTINATION "${UNIGEN_INSTALL_CMAKE_DIR}"
)
