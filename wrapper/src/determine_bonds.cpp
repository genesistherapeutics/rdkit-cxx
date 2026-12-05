// Copyright (c) 2026 Genesis Molecular AI, Inc.
// All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include "rdkit-cxx/determine_bonds.h"

#include <climits>
#include <cmath>
#include <cstdint>
#include <memory>
#include <mutex>
#include <utility>
#include <vector>

#include <GraphMol/DetermineBonds/DetermineBonds.h>
#include <GraphMol/MonomerInfo.h>
#include <RDGeneral/Exceptions.h>
#include <RDGeneral/RDConfig.h>

#include "rdkit-cxx/control_c_lock.h"
#include "rdkit-cxx/eht.h"
#include "rdkit-cxx/errors.h"
#include "rdkit-cxx/ffi/eht.rs.h"
#include "rdkit-cxx/mol_checks.h"
#include "rdkit-cxx/relevant_cycles.h"

namespace rdkit_cxx {

namespace {

// RDKit sums formal charges in int (MolOps::getFormalCharge, U9) after
// setAtomicCharges, or the Hückel method, sets some, each stored in 8 bits;
// headroom for every atom's covers them. setAtomicRadicals takes std::abs of
// `charge`, undefined for INT_MIN.
void check_charges(const RWMol &mol, std::int32_t charge) {
  if (charge == INT_MIN) {
    throw ValueErrorException("charge must be above INT_MIN");
  }
  check_formal_charge_sum(mol, 128 * std::int64_t{mol.getNumAtoms()});
}

// ConnectTheDots_Large (FileParsers/ProximityBonds.cpp) hashes each atom's
// coordinates as int(x / 5.45) * 571 + ..., undefined for a coordinate that
// is not finite or whose hash overflows int; within 1e7 it fits.
void check_proximity_coordinates(const RWMol &mol) {
  if (!mol.getNumConformers()) {
    return;  // ConnectTheDots then adds no bonds.
  }
  for (const auto &pos : mol.getConformer().getPositions()) {
    for (double v : {pos.x, pos.y, pos.z}) {
      if (!(std::abs(v) <= 1e7)) {
        throw ValueErrorException(
            "connect-the-dots needs finite coordinates within 1e7");
      }
    }
  }
}

// ConnectTheDots_Large, pruning a hydrogen bonded to several atoms, reads each
// one's monomer info as an AtomPDBResidueInfo without checking even its type
// (CONVENTIONS.md U10), past the end of any other kind. Those are set aside for
// the call, so that RDKit sees no info there, and put back after it, even when
// it throws.
class OtherMonomerInfoSetAside {
 public:
  explicit OtherMonomerInfoSetAside(RWMol &mol) {
    for (auto atom : mol.atoms()) {
      auto *info = atom->getMonomerInfo();
      if (info && !dynamic_cast<RDKit::AtomPDBResidueInfo *>(info)) {
        d_saved.emplace_back(
            atom, std::unique_ptr<RDKit::AtomMonomerInfo>(info->copy()));
        atom->setMonomerInfo(nullptr);
      }
    }
  }
  ~OtherMonomerInfoSetAside() {
    for (auto &[atom, info] : d_saved) {
      atom->setMonomerInfo(info.release());
    }
  }
  OtherMonomerInfoSetAside(const OtherMonomerInfoSetAside &) = delete;
  OtherMonomerInfoSetAside &operator=(const OtherMonomerInfoSetAside &) =
      delete;

 private:
  std::vector<std::pair<RDKit::Atom *, std::unique_ptr<RDKit::AtomMonomerInfo>>>
      d_saved;
};

// RDKit's connectivityHueckel runs EHTTools::runMol, which no check of its
// input makes safe (eht.cpp): it reads outside the orbital energies for any
// molecule with one or two electrons or with every orbital full
// (calc_occupations), H2 among them, and passes its temporary FILEs to
// fileno after closing them. This is determineConnectivity's Hückel method
// with run_mol in runMol's place: the first atom takes the charge, the bonds
// go, and atoms whose reduced overlap population is at least 0.15 are
// bonded. run_mol throws for what YAeHMOP's routines cannot take, and the
// molecule then stays as it was.
void connectivity_hueckel(RWMol &mol, std::int32_t charge) {
  auto *first = mol.getAtomWithIdx(0);  // RDKit's range error without atoms
  const int old_charge = first->getFormalCharge();
  first->setFormalCharge(charge);
  EHTResultsData results;
  try {
    results = run_mol(mol, -1, false);
  } catch (...) {
    first->setFormalCharge(old_charge);
    throw;
  }
  mol.beginBatchEdit();
  for (auto bond : mol.bonds()) {
    mol.removeBond(bond->getBeginAtomIdx(), bond->getEndAtomIdx());
  }
  mol.commitBatchEdit();
  for (auto atom : mol.atoms()) {
    atom->setNoImplicit(true);
  }
  const auto &populations = results.reduced_overlap_population_matrix;
  std::size_t pair = 0;
  for (unsigned int i = 0; i < mol.getNumAtoms(); ++i) {
    for (unsigned int j = 0; j <= i; ++j, ++pair) {
      if (i != j && populations[pair] >= 0.15) {
        mol.addBond(i, j, RDKit::Bond::SINGLE);
      }
    }
  }
}

// What the connectivity step trusts, for the method it uses. run_mol checks
// what the Hückel method reads.
void check_connectivity(const RWMol &mol, bool use_hueckel, bool use_vdw) {
  if (use_hueckel) {
    return;
  }
  if (use_vdw) {
    // connectivityVdW reads the n * n 3D distance matrix.
    check_matrix_size(mol);
  } else {
    check_proximity_coordinates(mol);
  }
}

// As determineConnectivity. Without YAeHMOP, the Hückel method is RDKit's
// own ValueError.
void connectivity(RWMol &mol, bool use_hueckel, std::int32_t charge,
                  double cov_factor, bool use_vdw) {
  if (use_hueckel && hueckel_enabled()) {
    connectivity_hueckel(mol, charge);
  } else {
    RDKit::determineConnectivity(mol, use_hueckel, charge, cov_factor, use_vdw);
  }
}

}  // namespace

// determineConnectivity first removes the molecule's bonds, which trusts
// what check_removals checks, checked before the first edit.
void determine_connectivity(RWMol &mol, bool use_hueckel, std::int32_t charge,
                            double cov_factor, bool use_vdw) {
  check_connectivity(mol, use_hueckel, use_vdw);
  check_removals(mol);
  MatrixCacheGuard guard(mol);
  OtherMonomerInfoSetAside set_aside(mol);
  connectivity(mol, use_hueckel, charge, cov_factor, use_vdw);
}

namespace {

// With embedChiral, determineBondOrders sanitizes the molecule once it has
// given every bond an order (setChirality), symmetrizing the rings of the
// graph sanitization's cleanup leaves. Above the cycle bound, the orders are
// found first on a copy without embedding chirality, which perceives
// nothing, and the copy checked. The caller holds control_c_mutex().
void check_bond_orders(const RWMol &mol, std::int32_t charge,
                       bool allow_charged_fragments, bool use_atom_map,
                       std::size_t max_iterations) {
  if (few_relevant_cycles(mol, true, true, true)) {
    return;
  }
  RWMol copy(mol);
  try {
    RDKit::determineBondOrders(copy, charge, allow_charged_fragments, false,
                               use_atom_map, max_iterations);
  } catch (...) {
    return;  // RDKit fails the same way before it sanitizes
  }
  check_sanitize_relevant_cycles(copy,
                                 RDKit::MolOps::SanitizeFlags::SANITIZE_ALL);
}

}  // namespace

// determineBondOrders constructs a ControlCHandler (control_c_mutex), and
// sanitizes the molecule when it embeds chirality (U6).
void determine_bond_orders(RWMol &mol, std::int32_t charge,
                           bool allow_charged_fragments, bool embed_chiral,
                           bool use_atom_map, std::size_t max_iterations) {
  check_charges(mol, charge);
  MatrixCacheGuard guard(mol);
  std::lock_guard<ControlCMutex> control_c(control_c_mutex());
  if (embed_chiral) {
    check_bond_orders(mol, charge, allow_charged_fragments, use_atom_map,
                      max_iterations);
  }
  RDKit::determineBondOrders(mol, charge, allow_charged_fragments, embed_chiral,
                             use_atom_map, max_iterations);
}

// As determineBonds, which leaves a molecule of one atom or none as it is.
void determine_bonds(RWMol &mol, bool use_hueckel, std::int32_t charge,
                     double cov_factor, bool allow_charged_fragments,
                     bool embed_chiral, bool use_atom_map, bool use_vdw,
                     std::size_t max_iterations) {
  if (mol.getNumAtoms() <= 1) {
    return;
  }
  check_connectivity(mol, use_hueckel, use_vdw);
  check_removals(mol);
  // The bond orders start from the charge the Hückel option set.
  check_charges(mol, charge);
  MatrixCacheGuard guard(mol);
  std::lock_guard<ControlCMutex> control_c(control_c_mutex());
  OtherMonomerInfoSetAside set_aside(mol);
  // As determineBonds, with the bond orders checked once the connectivity is
  // known.
  connectivity(mol, use_hueckel, charge, cov_factor, use_vdw);
  if (embed_chiral) {
    check_bond_orders(mol, charge, allow_charged_fragments, use_atom_map,
                      max_iterations);
  }
  RDKit::determineBondOrders(mol, charge, allow_charged_fragments, embed_chiral,
                             use_atom_map, max_iterations);
}

bool hueckel_enabled() {
#ifdef RDK_BUILD_YAEHMOP_SUPPORT
  return true;
#else
  return false;
#endif
}

}  // namespace rdkit_cxx
