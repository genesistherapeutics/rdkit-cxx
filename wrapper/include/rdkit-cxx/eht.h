/*
 * Copyright (c) 2026 Genesis Molecular AI, Inc.
 * All rights reserved.
 * Use of this source code is governed by a BSD-style
 * license that can be found in the LICENSE file.
 */

// rdEHTTools: extended Hückel calculations with YAeHMOP's routines, driven
// without EHTTools::runMol (see eht.cpp).

#pragma once

#include <cstdint>

#include "rdkit-cxx/mol.h"
#include "rust/cxx.h"

namespace rdkit_cxx {

struct EHTResultsData;

// As rdEHTTools.RunMol. The Hamiltonian and overlap matrices are empty
// unless `keep_matrices`. Throws ValueErrorException for a molecule YAeHMOP
// has no usable parameters for, and when RDKit was built without YAeHMOP.
EHTResultsData run_mol(const RWMol &mol, std::int32_t conf_id,
                       bool keep_matrices);

}  // namespace rdkit_cxx
