# Copyright (c) 2026 Genesis Molecular AI, Inc.
# All rights reserved.
# Use of this source code is governed by a BSD-style
# license that can be found in the LICENSE file.

include(CheckCXXSourceCompiles)

# Reads, from the RDKit headers found, whether two threads may construct an
# RDKit::ControlCHandler at once (rdkit-cxx/control_c_lock.h), and sets one of
# two variables in the caller's scope, or neither:
#   RDKIT_CXX_CONTROL_C_ATOMIC   the handler's static variables are atomic
#                                (rdkit/rdkit#9826, RDKit 2026.09.3)
#   RDKIT_CXX_CONTROL_C_COUNTED  the library counts the live handlers
#                                (rdkit/rdkit#9947)
# Through 2026.09.2 the variables are a plain bool and a plain pointer, which
# every handler writes, and neither is set. The header is inline through
# 2026.09.3, so it is the code RDKit's libraries were compiled with. Neither
# is set for an RDKit built without RDK_BUILD_THREADSAFE_SSS, whose recursive
# queries have no locks. Nothing is cached: the RDKit in a prefix can change
# between builds.
function(rdkit_cxx_check_control_c)
  set(CMAKE_REQUIRED_LIBRARIES RDKit::RDGeneral)
  set(CMAKE_REQUIRED_INCLUDES ${RDKit_INCLUDE_DIRS})
  # Compile only: the second check defines functions the library also has.
  set(CMAKE_TRY_COMPILE_TARGET_TYPE STATIC_LIBRARY)
  unset(RDKIT_CXX_CONTROL_C_ATOMIC CACHE)
  unset(RDKIT_CXX_CONTROL_C_COUNTED CACHE)
  set(threadsafe_sss "
    #include <RDGeneral/RDConfig.h>
    #ifndef RDK_BUILD_THREADSAFE_SSS
    #error
    #endif
    #include <RDGeneral/ControlCHandler.h>")
  # An explicit instantiation may name private members.
  check_cxx_source_compiles("${threadsafe_sss}
    template <std::atomic<bool> *, std::atomic<void (*)(int)> *>
    struct Statics {};
    template struct Statics<&RDKit::ControlCHandler::d_gotSignal,
                            &RDKit::ControlCHandler::d_prev_handler>;
    " RDKIT_CXX_CONTROL_C_ATOMIC)
  # The constructor and destructor can be defined here only where the header
  # leaves them to the library, which is where #9947 counts the handlers.
  check_cxx_source_compiles("${threadsafe_sss}
    template <std::atomic<bool> *> struct Flag {};
    template struct Flag<&RDKit::ControlCHandler::d_gotSignal>;
    RDKit::ControlCHandler::ControlCHandler() {}
    RDKit::ControlCHandler::~ControlCHandler() {}
    " RDKIT_CXX_CONTROL_C_COUNTED)
  set(RDKIT_CXX_CONTROL_C_ATOMIC "${RDKIT_CXX_CONTROL_C_ATOMIC}" PARENT_SCOPE)
  set(RDKIT_CXX_CONTROL_C_COUNTED "${RDKIT_CXX_CONTROL_C_COUNTED}" PARENT_SCOPE)
endfunction()
