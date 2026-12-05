// Copyright (c) 2026 Genesis Molecular AI, Inc.
// All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

use rdkit_cxx::Error;
use rdkit_cxx::chem::rd_determine_bonds::hueckel_enabled;
use rdkit_cxx::chem::rd_eht_tools::*;
use rdkit_cxx::chem::{Atom, Conformer, RWMol};
use rdkit_cxx::geometry::Point3D;

mod common;
use common::assert_close_to;

// The molecules, and what Python's rdEHTTools.RunMol (RDKit 2026.09.1)
// gives for them, or "fail" where Python exits or crashes before it prints
// them; written by tests/data/eht_expected.py.
const EXPECTED: &str = include_str!("data/eht_expected.txt");

/// An atom's atomic number, formal charge, and position.
type AtomSpec = (u32, i32, [f64; 3]);

struct Case {
    name: &'static str,
    atoms: Vec<AtomSpec>,
    /// The scalars, charges, energies, reduced overlap populations, reduced
    /// charge matrix, Hamiltonian, and overlap matrix.
    expected: Option<Vec<Vec<f64>>>,
}

fn cases() -> Vec<Case> {
    EXPECTED
        .lines()
        .map(|line| {
            let fields: Vec<&str> = line.split('|').collect();
            let atoms = fields[1]
                .split(';')
                .map(|atom| {
                    let v: Vec<&str> = atom.split(',').collect();
                    let position = [v[2], v[3], v[4]].map(|x| x.parse().unwrap());
                    (v[0].parse().unwrap(), v[1].parse().unwrap(), position)
                })
                .collect();
            let numbers = |field: &&str| {
                field
                    .split_whitespace()
                    .map(|x| x.parse().unwrap())
                    .collect()
            };
            Case {
                name: fields[0],
                atoms,
                expected: (fields[3] != "fail").then(|| fields[3..].iter().map(numbers).collect()),
            }
        })
        .collect()
}

fn molecule(atoms: &[AtomSpec]) -> RWMol {
    let mut mol = RWMol::default();
    let mut positions = Vec::new();
    for &(atomic_num, charge, [x, y, z]) in atoms {
        let mut atom = Atom::from_num(atomic_num);
        atom.set_formal_charge(charge);
        mol.add_atom(&atom);
        positions.push(Point3D::new(x, y, z));
    }
    let mut conf = Conformer::new(atoms.len() as u32);
    conf.set_positions(&positions).unwrap();
    mol.add_conformer(&conf).unwrap();
    mol
}

fn keep() -> RunMolParams {
    RunMolParams {
        keep_overlap_and_hamiltonian_matrices: true,
        ..Default::default()
    }
}

fn run(atoms: &[AtomSpec]) -> rdkit_cxx::Result<EHTResults> {
    run_mol_with_params(&molecule(atoms), &keep()).map(|(ok, results)| {
        assert!(ok);
        results
    })
}

fn value<T>(result: rdkit_cxx::Result<T>) -> bool {
    matches!(result, Err(Error::Value { .. }))
}

fn assert_all_close(actual: &[f64], expected: &[f64], tol: f64, what: &str) {
    assert_eq!(actual.len(), expected.len(), "{what}");
    for (a, e) in actual.iter().zip(expected) {
        assert_close_to(*a, *e, tol);
    }
}

/// Compares everything RunMol returns. Orbitals that share an energy can be
/// any combination of each other, so an atom's share of one of them is
/// compared only when `orbital_shares`.
fn assert_matches(name: &str, results: &EHTResults, expected: &[Vec<f64>], orbital_shares: bool) {
    let scalars = [
        f64::from(results.num_orbitals()),
        f64::from(results.num_electrons()),
        results.fermi_energy(),
        results.total_energy(),
    ];
    assert_all_close(&scalars, &expected[0], 1e-9, name);
    assert_all_close(&results.get_atomic_charges(), &expected[1], 1e-7, name);
    assert_all_close(&results.get_orbital_energies(), &expected[2], 1e-9, name);
    assert_all_close(
        &results.get_reduced_overlap_population_matrix(),
        &expected[3],
        1e-7,
        name,
    );
    let shares = results.get_reduced_charge_matrix();
    assert!(
        shares
            .iter()
            .all(|row| row.len() == results.num_orbitals() as usize)
    );
    if orbital_shares {
        assert_all_close(&shares.concat(), &expected[4], 1e-7, name);
    }
    assert_all_close(
        &results.get_hamiltonian().unwrap().concat(),
        &expected[5],
        1e-12,
        name,
    );
    assert_all_close(
        &results.get_overlap_matrix().unwrap().concat(),
        &expected[6],
        1e-12,
        name,
    );
}

#[test]
fn defaults() {
    assert_eq!(
        RunMolParams::default(),
        RunMolParams {
            conf_id: -1,
            keep_overlap_and_hamiltonian_matrices: false,
        }
    );
}

#[test]
fn without_yaehmop() {
    if !hueckel_enabled() {
        assert!(value(run_mol(&common::ethanol())));
    }
}

/// The elements whose parameters `run_mol` refuses, without an s orbital or
/// with an orbital whose exponent is zero, although Python gives numbers for
/// them next to a hydrogen.
const REFUSED: [u32; 16] = [
    64, 72, 87, 89, 91, 93, 94, 95, 96, 97, 98, 99, 100, 101, 102, 103,
];

#[test]
fn matches_python() {
    if !hueckel_enabled() {
        return;
    }
    let mut refused: Vec<u32> = Vec::new();
    let mut compared = 0;
    for case in cases() {
        let element = case.name.strip_prefix("element");
        match (run(&case.atoms), &case.expected) {
            (Ok(results), Some(expected)) => {
                // The linear and the single-atom molecules have orbitals
                // with equal energies.
                let symmetric = ["fecl2", "h", "he", "hydride", "h2", "h2_far"]
                    .contains(&case.name)
                    || element.is_some();
                assert_matches(case.name, &results, expected, !symmetric);
                compared += 1;
            }
            (Ok(_), None) => panic!("{}: Python fails", case.name),
            // Python exits too: no electrons, or more than two an orbital.
            (Err(Error::Value { .. }), None) => {}
            (Err(Error::Value { .. }), Some(_)) => {
                refused.push(element.expect(case.name).parse().unwrap());
            }
            (Err(error), _) => panic!("{}: {error}", case.name),
        }
    }
    assert_eq!(refused, REFUSED);
    assert_eq!(compared, 80);
}

#[test]
fn conformers_and_matrices() {
    if !hueckel_enabled() {
        return;
    }
    let mol = common::ethanol_two_confs();
    let (ok, first) = run_mol(&mol).unwrap();
    assert!(ok);
    assert_eq!((first.num_orbitals(), first.num_electrons()), (18, 20));
    // Python: "Hamiltonian not available, set
    // keepOverlapAndHamiltonianMatrices=True to preserve it."
    assert!(value(first.get_hamiltonian()));
    assert!(value(first.get_overlap_matrix()));
    let conf = |conf_id| RunMolParams {
        conf_id,
        ..Default::default()
    };
    assert_eq!(run_mol_with_params(&mol, &conf(0)).unwrap().1, first);
    let second = run_mol_with_params(&mol, &conf(1)).unwrap().1;
    assert_ne!(second.total_energy(), first.total_energy());
    // Python raises ValueError: Bad Conformer Id.
    assert!(value(run_mol_with_params(&mol, &conf(2))));
    assert!(value(run_mol(&RWMol::default())));

    let kept = run_mol_with_params(&mol, &keep()).unwrap().1;
    let overlap = kept.get_overlap_matrix().unwrap();
    let hamiltonian = kept.get_hamiltonian().unwrap();
    assert_eq!((overlap.len(), hamiltonian.len()), (18, 18));
    for (i, row) in overlap.iter().enumerate() {
        assert_eq!(row.len(), 18);
        assert_eq!(row[i], 1.0);
        // YAeHMOP fills the upper triangle.
        assert!(row[..i].iter().all(|&v| v == 0.0));
    }
    // The first atom is a carbon: its 2s and 2p energies.
    assert_eq!(hamiltonian[0][0], -21.4);
    assert_eq!(hamiltonian[1][1], -11.4);
}

/// Molecules Python's process exits or crashes on, or gives numbers without
/// meaning for.
#[test]
fn refusals() {
    if !hueckel_enabled() {
        return;
    }
    let origin = [0.0; 3];
    // A dummy atom, whose parameters YAeHMOP reads from a null file, and an
    // element past its table.
    for atomic_num in [0, 104, 118] {
        assert!(value(run(&[
            (6, 0, origin),
            (atomic_num, 0, [1.5, 0.0, 0.0])
        ])));
    }
    // Methyl has 7 valence electrons in 7 orbitals: charges from -7 to 6.
    let methyl = |charge| {
        run(&[
            (6, charge, origin),
            (1, 0, [1.09, 0.0, 0.0]),
            (1, 0, [-0.545, 0.944, 0.0]),
            (1, 0, [-0.545, -0.944, 0.0]),
        ])
    };
    for (charge, ok) in [(-8, false), (-7, true), (6, true), (7, false)] {
        assert_eq!(methyl(charge).is_ok(), ok, "{charge}");
    }
    assert_eq!(methyl(-7).unwrap().num_electrons(), 14);
    // Atoms under 1e-6 A apart do not overlap for YAeHMOP at all.
    let results = run(&[(1, 0, origin), (1, 0, [1e-7, 0.0, 0.0])]).unwrap();
    assert_eq!(results.get_orbital_energies(), [-13.6, -13.6]);
    // Coordinates that are not finite, or overflow a distance, are atoms too
    // far apart to overlap, as in Python.
    for x in [f64::NAN, f64::INFINITY, 1e200, f64::MAX] {
        let results = run(&[(1, 0, origin), (1, 0, [x, 0.0, 0.0])]).unwrap();
        assert_eq!(results.get_orbital_energies(), [-13.6, -13.6], "{x}");
        assert_eq!(results.get_atomic_charges(), [0.0, 0.0], "{x}");
    }
}

/// Clusters of atoms with random coordinates, some of them close to singular:
/// each one gives finite results or `Error::Value`.
#[test]
fn random_geometries() {
    if !hueckel_enabled() {
        return;
    }
    let mut state = 0x2545_f491_4f6c_dd1d_u64;
    let mut next = || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state >> 11) as f64 / (1u64 << 53) as f64
    };
    let elements = [1, 6, 8, 16, 26, 58, 92];
    let (mut finished, mut refused) = (0, 0);
    for round in 0..400 {
        // Boxes from a point, and from 0.001 A, where every atom overlaps
        // every other, to 50 A.
        let size = [0.0, 0.001, 0.01, 0.1, 0.5, 1.5, 5.0, 50.0][round % 8];
        let atoms: Vec<AtomSpec> = (0..1 + round % 7)
            .map(|_| {
                let element = elements[(next() * elements.len() as f64) as usize];
                (element, 0, [next() * size, next() * size, next() * size])
            })
            .collect();
        match run(&atoms) {
            Ok(results) => {
                let values = [
                    results.get_atomic_charges(),
                    results.get_orbital_energies(),
                    results.get_reduced_overlap_population_matrix(),
                    results.get_reduced_charge_matrix().concat(),
                    vec![results.fermi_energy(), results.total_energy()],
                ];
                assert!(values.concat().iter().all(|v| v.is_finite()), "{atoms:?}");
                finished += 1;
            }
            Err(Error::Value { .. }) => refused += 1,
            Err(error) => panic!("{atoms:?}: {error}"),
        }
    }
    assert!(finished > 0 && refused > 0, "{finished} {refused}");
}
