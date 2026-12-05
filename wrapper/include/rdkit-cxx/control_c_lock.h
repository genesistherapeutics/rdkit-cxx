/*
 * Copyright (c) 2026 Genesis Molecular AI, Inc.
 * All rights reserved.
 * Use of this source code is governed by a BSD-style
 * license that can be found in the LICENSE file.
 */

// RDKit::ControlCHandler (RDGeneral/ControlCHandler.h) swaps the process's
// SIGINT handler and keeps the previous one, and its flag, in static
// variables. Through RDKit 2026.09.2 they are a plain pointer and a plain
// bool that every handler writes, so two calls that construct one at once
// race, and can leave RDKit's handler installed after both. Every
// substructure match constructs one
// (boost::vf2 and vf2_all in Substruct/vf2.hpp), so it is reached from the
// match methods and the transforms that match, from descriptors and
// fingerprints that type atoms by patterns (Crippen, the SMARTS counts, MACCS,
// pattern fingerprints, feature invariants), from reactions, alignment,
// force-field builders, depiction with templates, standardization, the
// catalogs, and MCS; the embedder, DetermineBondOrders, and the CIP labeler
// construct one directly, and so does the fingerprint code that runs the CIP
// labeler for chirality. Every wrapper call that can construct one holds this
// mutex for the whole RDKit call, and runs RDKit's own threads, which the mutex
// cannot order, on the calling thread instead (CONVENTIONS.md U4). A wrapper
// that also needs random_mutex() (global_state.h) takes this one first.
//
// The build reads from RDKit's header whether handlers may be constructed at
// once (cmake/RDKitCxxControlC.cmake): they may where the variables are
// atomic (RDKIT_CXX_CONTROL_C_ATOMIC: rdkit/rdkit#9826, RDKit 2026.09.3) or
// the library counts the live handlers under its own lock
// (RDKIT_CXX_CONTROL_C_COUNTED: rdkit/rdkit#9947). There, a wrapper whose
// RDKit call shares nothing else with another thread's holds the mutex
// shared (std::shared_lock), so such calls run at once and still never beside
// a call that holds it exclusively. Elsewhere a shared lock is an exclusive
// one. A call may hold it shared when, besides the handler, its RDKit code
// touches only its arguments, which no other thread has (S1), and globals
// RDKit guards itself: pattern flyweights and recursive queries' locks. It
// must not call Rust closures or other wrappers, since a shared lock is not
// released for them.

#pragma once

#include <atomic>
#include <mutex>
#include <shared_mutex>
#include <stdexcept>

#include <signal.h>

namespace rdkit_cxx {

// Set while this thread runs a Rust closure that RDKit calls from inside a
// substructure match (FMCS's final match checks run inside vf2), so with a
// ControlCHandler alive: the thread holds control_c_mutex, which it cannot
// release for the closure. A wrapper the closure calls that would take the
// mutex again (undefined for a std::mutex the thread owns), or a lock that
// comes before it in U4's order (which could deadlock with a thread waiting
// for this one), fails with this check instead.
inline thread_local bool in_control_c_callback = false;

inline void check_not_in_control_c_callback() {
  if (in_control_c_callback) {
    throw std::runtime_error(
        "a closure RDKit calls inside a substructure match cannot call "
        "wrappers that match substructures, depict, or take another lock "
        "that comes before the match's (CONVENTIONS.md U4)");
  }
}

// Whether this thread holds control_c_mutex().
inline thread_local bool control_c_held = false;

// control_c_mutex()'s type: a read-write lock that records whether this
// thread holds it, so ReleaseControlC can tell when the thread holds it
// through a plain lock, which only that lock can release.
class ControlCMutex {
 public:
  void lock();
  void unlock();
  // An exclusive lock unless the build found that RDKit's handlers may be
  // constructed at once. With atomic handler variables, a shared locker
  // that finds the lock free and no exclusive locker waiting takes it
  // exclusively: no handler can then overlap its own, so it need not read
  // SIGINT's disposition, a system call that a thread alone would otherwise
  // make on every call. Shared lockers that come meanwhile wait for that
  // one call, and a thread that finds the lock held only shares for a
  // while, so threads that match at once keep sharing.
  void lock_shared();
  void unlock_shared();

 private:
  std::shared_mutex d_mutex;
  // Exclusive lockers take turns on d_turn, a plain mutex as before the lock
  // could be shared, and hold it with d_mutex. A shared locker that finds one
  // waiting or holding (d_exclusive) passes through d_turn first. glibc's
  // read-write locks prefer readers, so calls that match without pause would
  // otherwise keep an exclusive locker waiting for as long as they overlap.
  std::mutex d_turn;
  std::atomic<unsigned> d_exclusive{0};
  // Shared holders, the SIGINT disposition the first found, and whether
  // another came while one held, in which case the last puts the disposition
  // back (RDKIT_CXX_CONTROL_C_ATOMIC).
  std::mutex d_sharers_mutex;
  unsigned d_sharers = 0;
  bool d_overlapped = false;
  struct sigaction d_sigint;
};

// Defined inline so every wrapper source shares one mutex. Every lock site
// gets the mutex here, so each checks check_not_in_control_c_callback.
inline ControlCMutex &control_c_mutex() {
  check_not_in_control_c_callback();
  static ControlCMutex mutex;
  return mutex;
}

// Holds control_c_mutex() for an RDKit call that runs code that must not
// hold it: Rust closures, which may call wrappers that take it, and steps
// that take a lock ordered before it. A ReleaseControlC around such code
// releases the lock the thread's innermost HoldControlC holds, if it holds
// it, and takes it back after. RDKit runs such code between matches, when
// no ControlCHandler is alive. When the thread holds the mutex through
// another lock, which a ReleaseControlC cannot release, the code inside runs
// as in_control_c_callback, so a wrapper it calls that would take the mutex
// again fails instead.
class HoldControlC {
 public:
  HoldControlC();
  ~HoldControlC();
  HoldControlC(const HoldControlC &) = delete;
  HoldControlC &operator=(const HoldControlC &) = delete;

 private:
  std::unique_lock<ControlCMutex> d_lock;
  std::unique_lock<ControlCMutex> *d_outer;
};

class ReleaseControlC {
 public:
  ReleaseControlC();
  ~ReleaseControlC();
  ReleaseControlC(const ReleaseControlC &) = delete;
  ReleaseControlC &operator=(const ReleaseControlC &) = delete;

 private:
  std::unique_lock<ControlCMutex> *d_held;
  // Whether this set in_control_c_callback.
  bool d_marked = false;
};

// With the new stereo perception on, the fingerprint code runs the CIP
// labeler for chirality (MorganGenerator.cpp, and getAtomCode in
// FingerprintUtil.cpp, which the atom-pair code uses), so a call that may
// run it holds control_c_mutex then. The legacy perception, RDKit's
// default, never labels there; the lock returned then holds nothing.
std::unique_lock<ControlCMutex> lock_control_c_for_cip();

}  // namespace rdkit_cxx
