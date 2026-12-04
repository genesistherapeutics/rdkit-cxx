// Copyright (c) 2026 Genesis Molecular AI, Inc.
// All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include "rdkit-cxx/mol.h"

#include <iostream>
#include <string>

#include <GraphMol/MolPickler.h>

// set_default_pickle_properties is safe Rust only because RDKit guards the
// default with a mutex in thread-safe builds (CONVENTIONS.md S2).
#ifndef RDK_BUILD_THREADSAFE_SSS
#error "rdkit-cxx needs an RDKit built with RDK_BUILD_THREADSAFE_SSS"
#endif

#include "rdkit-cxx/errors.h"
#include "rdkit-cxx/mol_checks.h"
#include "rdkit-cxx/relevant_cycles.h"

namespace rdkit_cxx {

std::unique_ptr<RWMol> mol_new() { return std::make_unique<RWMol>(); }

std::unique_ptr<RWMol> mol_from_pkl_string(rust::Slice<const std::uint8_t> pkl,
                                           bool has_flags, unsigned flags) {
  std::string text(reinterpret_cast<const char *>(pkl.data()), pkl.size());
  check_mol_pickle_versions(text);
  auto mol = std::make_unique<RWMol>();
  if (has_flags) {
    RDKit::MolPickler::molFromPickle(text, mol.get(), flags);
  } else {
    RDKit::MolPickler::molFromPickle(text, mol.get());
  }
  check_pickled_mol(*mol);
  return mol;
}

// The pickle as a std::string, which Rust copies in one call: a rust::Vec
// takes each byte through calls into Rust.
std::unique_ptr<std::string> mol_to_binary(const RWMol &mol, bool has_flags,
                                           unsigned flags) {
  check_picklable(mol);
  auto res = std::make_unique<std::string>();
  if (has_flags) {
    RDKit::MolPickler::pickleMol(mol, *res, flags);
  } else {
    RDKit::MolPickler::pickleMol(mol, *res);
  }
  return res;
}

// RDKit guards the default with a mutex in thread-safe builds
// (RDK_BUILD_THREADSAFE_SSS), as conda-forge's is.
unsigned get_default_pickle_properties() {
  return RDKit::MolPickler::getDefaultPickleProperties();
}

void set_default_pickle_properties(unsigned props) {
  RDKit::MolPickler::setDefaultPickleProperties(props);
}

rust::Vec<std::uint32_t> property_pickle_option_values() {
  using namespace RDKit::PicklerOps;
  rust::Vec<std::uint32_t> values;
  for (unsigned v :
       {NoProps, MolProps, AtomProps, BondProps, QueryAtomData, PrivateProps,
        ComputedProps, AllProps, CoordsAsDouble, NoConformers}) {
    values.push_back(v);
  }
  return values;
}

std::unique_ptr<RWMol> mol_clone(const RWMol &mol) {
  return std::make_unique<RWMol>(mol);
}

unsigned mol_get_num_atoms(const RWMol &mol) { return mol.getNumAtoms(); }

unsigned mol_get_num_atoms_with_only_explicit(const RWMol &mol,
                                              bool only_explicit) {
  return mol.getNumAtoms(only_explicit);
}

unsigned mol_get_num_heavy_atoms(const RWMol &mol) {
  return mol.getNumHeavyAtoms();
}

unsigned mol_get_num_bonds(const RWMol &mol, bool only_heavy) {
  return mol.getNumBonds(only_heavy);
}

const Atom &mol_get_atom_with_idx(const RWMol &mol, unsigned idx) {
  check_index(idx, mol.getNumAtoms());
  return *mol.getAtomWithIdx(idx);
}

const Bond &mol_get_bond_with_idx(const RWMol &mol, unsigned idx) {
  check_index(idx, mol.getNumBonds());
  return *mol.getBondWithIdx(idx);
}

std::int64_t mol_get_bond_between_atoms(const RWMol &mol, unsigned idx1,
                                        unsigned idx2) {
  check_index(idx1, mol.getNumAtoms());
  check_index(idx2, mol.getNumAtoms());
  const auto *bond = mol.getBondBetweenAtoms(idx1, idx2);
  return bond ? static_cast<std::int64_t>(bond->getIdx()) : -1;
}

Atom &mol_get_atom_with_idx_mut(RWMol &mol, unsigned idx) {
  check_index(idx, mol.getNumAtoms());
  return *mol.getAtomWithIdx(idx);
}

Bond &mol_get_bond_with_idx_mut(RWMol &mol, unsigned idx) {
  check_index(idx, mol.getNumBonds());
  return *mol.getBondWithIdx(idx);
}

void mol_update_property_cache(RWMol &mol, bool strict) {
  mol.updatePropertyCache(strict);
}

void mol_clear_property_cache(RWMol &mol) { mol.clearPropertyCache(); }

bool mol_needs_update_property_cache(const RWMol &mol) {
  return mol.needsUpdatePropertyCache();
}

bool mol_has_query(const RWMol &mol) { return mol.hasQuery(); }

std::unique_ptr<std::string> mol_get_name(const RWMol &mol) {
  return std::make_unique<std::string>(mol.getName());
}

void mol_set_name(RWMol &mol, rust::Str name) {
  mol.setName(std::string(name));
}

void mol_debug(const RWMol &mol, bool use_stdout) {
  mol.debugMol(use_stdout ? std::cout : std::cerr);
}

// As MolGetAromaticAtoms in Code/GraphMol/Wrap/Mol.cpp, which matches an
// aromaticity query.
rust::Vec<std::uint32_t> mol_get_aromatic_atoms(const RWMol &mol) {
  rust::Vec<std::uint32_t> indices;
  for (const auto *atom : mol.atoms()) {
    if (atom->getIsAromatic()) {
      indices.push_back(atom->getIdx());
    }
  }
  return indices;
}

// As ReadWriteMol in Code/GraphMol/Wrap/Mol.cpp: the molecule copies the
// atom, and the bond functions return the new number of bonds. RDKit keeps
// cached matrices through these edits, so they clear them (U6).
unsigned rwmol_add_atom(RWMol &mol, const Atom &atom) {
  auto idx = mol.addAtom(atom.copy(), true, true);
  clear_matrix_caches(mol);
  return idx;
}

unsigned rwmol_add_bond(RWMol &mol, unsigned begin_atom_idx,
                        unsigned end_atom_idx, BondType order) {
  check_index(begin_atom_idx, mol.getNumAtoms());
  check_index(end_atom_idx, mol.getNumAtoms());
  auto num_bonds = mol.addBond(begin_atom_idx, end_atom_idx, order);
  clear_matrix_caches(mol);
  return num_bonds;
}

// RWMol's removals parse the bonds' _MolFileBondEndPts and follow the
// substance groups' PARENT chains unchecked (check_removals), so they are
// checked before anything is removed. In a batch the removals happen at the
// commit, which checks again.
void rwmol_remove_atom(RWMol &mol, unsigned idx) {
  check_index(idx, mol.getNumAtoms());
  check_removals(mol);
  mol.removeAtom(idx);
}

void rwmol_remove_bond(RWMol &mol, unsigned idx1, unsigned idx2) {
  check_index(idx1, mol.getNumAtoms());
  check_index(idx2, mol.getNumAtoms());
  check_removals(mol);
  mol.removeBond(idx1, idx2);
  clear_matrix_caches(mol);
}

void rwmol_replace_atom(RWMol &mol, unsigned index, const Atom &new_atom,
                        bool update_label, bool preserve_props) {
  check_index(index, mol.getNumAtoms());
  // replaceAtom copies the atom.
  mol.replaceAtom(index, const_cast<Atom *>(&new_atom), update_label,
                  preserve_props);
}

void rwmol_replace_bond(RWMol &mol, unsigned index, const Bond &new_bond,
                        bool preserve_props, bool keep_s_groups) {
  check_index(index, mol.getNumBonds());
  if (!keep_s_groups) {
    // replaceBond then removes the substance groups that hold the bond as
    // a bond removal does, following their PARENT chains unchecked.
    check_removals(mol);
  }
  // replaceBond copies the bond. RDKit's would leave a stereo group that
  // held the old bond pointing at it, deleted (replace_bond).
  replace_bond(mol, index, const_cast<Bond *>(&new_bond), preserve_props,
               keep_s_groups);
}

void rwmol_insert_mol(RWMol &mol, const RWMol &other) {
  mol.insertMol(other);
  clear_matrix_caches(mol);
}

void rwmol_begin_batch_edit(RWMol &mol) { mol.beginBatchEdit(); }

// A failed check leaves the batch open and the molecule as it was.
void rwmol_commit_batch_edit(RWMol &mol) {
  check_removals(mol);
  mol.commitBatchEdit();
}

void rwmol_rollback_batch_edit(RWMol &mol) { mol.rollbackBatchEdit(); }

}  // namespace rdkit_cxx
