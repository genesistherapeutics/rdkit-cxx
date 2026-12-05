// Copyright (c) 2026 Genesis Molecular AI, Inc.
// All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

//! Mirrors `rdkit.Chem.rdEHTTools`: extended Hückel calculations with
//! YAeHMOP, which RDKit must have been built with
//! ([`hueckel_enabled`](crate::chem::rd_determine_bonds::hueckel_enabled)).
//!
//! RDKit's own `runMol` reads files it has closed, and the YAeHMOP driver it
//! calls exits the process, or reads and writes outside its buffers, for
//! molecules it does not expect. [`run_mol`] does not call either: it runs
//! YAeHMOP's routines for the overlap matrix, the Hamiltonian, and the
//! population analyses on its own buffers, and does the steps between them
//! (the diagonalization, the occupations, the energies, and the charges) as
//! YAeHMOP does, with every index checked. The results are Python's, to
//! rounding.
//!
//! Where Python's process would exit or crash, `run_mol` returns
//! `Error::Value`: for a molecule with no atoms, a dummy atom, an element
//! past lawrencium or one whose parameters give it no s orbital (argon and
//! barium among them), a charge that leaves no electrons or more than two
//! per orbital, and more than 46340 orbitals. It also returns `Error::Value`
//! where Python returns numbers without meaning: when the overlap matrix is
//! not positive definite, as for atoms almost on top of each other, when the
//! diagonalization does not converge, and when the results are not finite.
//!
//! The parameters are YAeHMOP's built-in table, whose values are those of
//! RDKit's `Data/eht_parms.dat`; `BIND_PARM_FILE` and `RDBASE` are not read.

use crate::Result;
use crate::chem::Mol;
use crate::error::Error;
use crate::ffi::eht::ffi;

/// Parameters for [`run_mol_with_params`], with Python's defaults (A2).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RunMolParams {
    /// The conformer's id; -1 is the molecule's first.
    pub conf_id: i32,
    /// Keeps the Hamiltonian and the overlap matrix in the results.
    pub keep_overlap_and_hamiltonian_matrices: bool,
}

impl Default for RunMolParams {
    fn default() -> RunMolParams {
        RunMolParams {
            conf_id: -1,
            keep_overlap_and_hamiltonian_matrices: false,
        }
    }
}

/// The results of an extended Hückel calculation. Mirrors
/// `rdEHTTools.EHTResults`.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct EHTResults {
    data: ffi::EHTResultsData,
}

fn rows(values: &[f64], n: u32) -> Vec<Vec<f64>> {
    values.chunks(n as usize).map(<[f64]>::to_vec).collect()
}

impl EHTResults {
    /// The number of orbitals. Mirrors `EHTResults.numOrbitals`.
    pub fn num_orbitals(&self) -> u32 {
        self.data.num_orbitals
    }

    /// The number of valence electrons. Mirrors `EHTResults.numElectrons`.
    pub fn num_electrons(&self) -> u32 {
        self.data.num_electrons
    }

    /// The energy of the highest occupied orbital, in eV, rounded to single
    /// precision as YAeHMOP stores it. Mirrors `EHTResults.fermiEnergy`.
    pub fn fermi_energy(&self) -> f64 {
        self.data.fermi_energy
    }

    /// The sum of the occupied orbitals' energies, in eV, each rounded to
    /// single precision. Mirrors `EHTResults.totalEnergy`.
    pub fn total_energy(&self) -> f64 {
        self.data.total_energy
    }

    /// Each atom's share of each orbital: a row per atom, a column per
    /// orbital. Mirrors `EHTResults.GetReducedChargeMatrix`.
    pub fn get_reduced_charge_matrix(&self) -> Vec<Vec<f64>> {
        rows(&self.data.reduced_charge_matrix, self.data.num_orbitals)
    }

    /// The Mulliken overlap populations between atoms, as the lower
    /// triangle of a symmetric matrix, row by row: (0, 0), (1, 0), (1, 1),
    /// (2, 0), and so on. Mirrors
    /// `EHTResults.GetReducedOverlapPopulationMatrix`.
    pub fn get_reduced_overlap_population_matrix(&self) -> Vec<f64> {
        self.data.reduced_overlap_population_matrix.clone()
    }

    /// The atoms' net charges. Mirrors `EHTResults.GetAtomicCharges`.
    pub fn get_atomic_charges(&self) -> Vec<f64> {
        self.data.atomic_charges.clone()
    }

    /// The orbitals' energies in eV, ascending. Mirrors
    /// `EHTResults.GetOrbitalEnergies`.
    pub fn get_orbital_energies(&self) -> Vec<f64> {
        self.data.orbital_energies.clone()
    }

    /// The Hamiltonian, whose upper triangle YAeHMOP fills. `Error::Value`
    /// unless the calculation kept it. Mirrors `EHTResults.GetHamiltonian`.
    pub fn get_hamiltonian(&self) -> Result<Vec<Vec<f64>>> {
        self.kept(&self.data.hamiltonian, "Hamiltonian")
    }

    /// The overlap matrix, whose upper triangle YAeHMOP fills. `Error::Value`
    /// unless the calculation kept it. Mirrors `EHTResults.GetOverlapMatrix`.
    pub fn get_overlap_matrix(&self) -> Result<Vec<Vec<f64>>> {
        self.kept(&self.data.overlap_matrix, "Overlap matrix")
    }

    fn kept(&self, values: &[f64], name: &str) -> Result<Vec<Vec<f64>>> {
        if values.is_empty() {
            return Err(Error::Value {
                message: format!(
                    "{name} not available, set keepOverlapAndHamiltonianMatrices=True to preserve it."
                ),
            });
        }
        Ok(rows(values, self.data.num_orbitals))
    }
}

/// Runs an extended Hückel calculation on the molecule's first conformer.
/// The flag is always `true`, as Python's is. Mirrors `rdEHTTools.RunMol`.
///
/// ```no_run
/// use rdkit_cxx::chem::rd_dist_geom::embed_molecule;
/// use rdkit_cxx::chem::rd_eht_tools::run_mol;
/// use rdkit_cxx::chem::{add_hs, mol_from_smiles};
///
/// let mut mol = add_hs(&mol_from_smiles("CO")?)?;
/// embed_molecule(&mut mol)?;
/// let (_, results) = run_mol(&mol)?;
/// assert_eq!(results.num_electrons(), 14);
/// # Ok::<(), rdkit_cxx::Error>(())
/// ```
pub fn run_mol(mol: &Mol) -> Result<(bool, EHTResults)> {
    run_mol_with_params(mol, &RunMolParams::default())
}

/// Mirrors `rdEHTTools.RunMol(mol, confId,
/// keepOverlapAndHamiltonianMatrices)`. A conformer id the molecule lacks is
/// `Error::Value`; see the module's documentation for the molecules that are
/// `Error::Value` too.
pub fn run_mol_with_params(mol: &Mol, params: &RunMolParams) -> Result<(bool, EHTResults)> {
    let data = ffi::run_mol(
        mol.as_ffi(),
        params.conf_id,
        params.keep_overlap_and_hamiltonian_matrices,
    )?;
    Ok((true, EHTResults { data }))
}
