// Copyright (c) 2026 Genesis Molecular AI, Inc.
// All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#[cxx::bridge(namespace = "rdkit_cxx")]
pub(crate) mod ffi {
    /// `EHTResults`' values; the matrices are flat, row-major.
    #[derive(Clone, Debug, PartialEq)]
    struct EHTResultsData {
        num_orbitals: u32,
        num_electrons: u32,
        fermi_energy: f64,
        total_energy: f64,
        atomic_charges: Vec<f64>,
        /// Atoms by orbitals.
        reduced_charge_matrix: Vec<f64>,
        reduced_overlap_population_matrix: Vec<f64>,
        orbital_energies: Vec<f64>,
        /// Empty unless the matrices were kept.
        hamiltonian: Vec<f64>,
        overlap_matrix: Vec<f64>,
    }

    unsafe extern "C++" {
        include!("rdkit-cxx/errors.h");
        include!("rdkit-cxx/eht.h");

        type RWMol = crate::ffi::mol::ffi::RWMol;

        fn run_mol(mol: &RWMol, conf_id: i32, keep_matrices: bool) -> Result<EHTResultsData>;
    }
}
