// Copyright (c) 2026 Genesis Molecular AI, Inc.
// All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include "rdkit-cxx/control_c_lock.h"

#include <GraphMol/Chirality.h>

namespace rdkit_cxx {

namespace {

// The lock the thread's innermost HoldControlC holds, if any.
thread_local std::unique_lock<ControlCMutex> *held_control_c = nullptr;

#ifdef RDKIT_CXX_CONTROL_C_ATOMIC
// Whether this thread's lock_shared took the lock exclusively.
thread_local bool shared_held_alone = false;
// The calls for which this thread's lock_shared shares without trying the
// exclusive lock, since it last found the lock held.
thread_local unsigned shared_skips_alone = 0;
#endif

}  // namespace

void ControlCMutex::lock() {
  ++d_exclusive;
  d_turn.lock();
  d_mutex.lock();
  control_c_held = true;
}

void ControlCMutex::unlock() {
  control_c_held = false;
  d_mutex.unlock();
  d_turn.unlock();
  --d_exclusive;
}

#if defined(RDKIT_CXX_CONTROL_C_ATOMIC) || defined(RDKIT_CXX_CONTROL_C_COUNTED)
void ControlCMutex::lock_shared() {
#ifdef RDKIT_CXX_CONTROL_C_ATOMIC
  // Alone, this holder's handler overlaps none, so it records nothing.
  // shortcut: a thread that finds the lock held shares for the next 64
  // calls, so threads that match at once rarely shut one another out; tune
  // the count if many threads that match now and then measure slower.
  if (shared_skips_alone != 0) {
    --shared_skips_alone;
  } else if (d_exclusive == 0 && d_mutex.try_lock()) {
    shared_held_alone = true;
    control_c_held = true;
    return;
  } else {
    shared_skips_alone = 64;
  }
#endif
  if (d_exclusive != 0) {
    std::lock_guard<std::mutex> turn(d_turn);
  }
  d_mutex.lock_shared();
  control_c_held = true;
#ifdef RDKIT_CXX_CONTROL_C_ATOMIC
  // Each handler restores the SIGINT handler it found, which is RDKit's own
  // when another handler was alive, so the handlers of holders that overlap
  // leave RDKit's installed. No handler is alive while the first shared
  // holder arrives or the last leaves: the first reads the process's own
  // disposition, and the last puts it back if another holder came between.
  std::lock_guard<std::mutex> lock(d_sharers_mutex);
  if (d_sharers++ == 0) {
    sigaction(SIGINT, nullptr, &d_sigint);
    d_overlapped = false;
  } else {
    d_overlapped = true;
  }
#endif
}

void ControlCMutex::unlock_shared() {
#ifdef RDKIT_CXX_CONTROL_C_ATOMIC
  if (shared_held_alone) {
    shared_held_alone = false;
    control_c_held = false;
    d_mutex.unlock();
    return;
  }
  {
    std::lock_guard<std::mutex> lock(d_sharers_mutex);
    if (--d_sharers == 0 && d_overlapped) {
      sigaction(SIGINT, &d_sigint, nullptr);
    }
  }
#endif
  control_c_held = false;
  d_mutex.unlock_shared();
}
#else
void ControlCMutex::lock_shared() { lock(); }

void ControlCMutex::unlock_shared() { unlock(); }
#endif

HoldControlC::HoldControlC()
    : d_lock(control_c_mutex()), d_outer(held_control_c) {
  held_control_c = &d_lock;
}

HoldControlC::~HoldControlC() { held_control_c = d_outer; }

ReleaseControlC::ReleaseControlC() : d_held(held_control_c) {
  if (d_held && d_held->owns_lock()) {
    d_held->unlock();
    return;
  }
  d_held = nullptr;
  if (control_c_held && !in_control_c_callback) {
    in_control_c_callback = true;
    d_marked = true;
  }
}

ReleaseControlC::~ReleaseControlC() {
  if (d_held) {
    d_held->lock();
  }
  if (d_marked) {
    in_control_c_callback = false;
  }
}

std::unique_lock<ControlCMutex> lock_control_c_for_cip() {
  if (RDKit::Chirality::getUseLegacyStereoPerception()) {
    return {};
  }
  return std::unique_lock<ControlCMutex>(control_c_mutex());
}

}  // namespace rdkit_cxx
