// Copyright (c) 2026 Genesis Molecular AI, Inc.
// All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

mod common;

use common::ethanol;
use rdkit_cxx::Error;
use rdkit_cxx::chem::rd_determine_bonds::*;
use rdkit_cxx::chem::*;
use rdkit_cxx::geometry::Point3D;

// Expected values below come from Python's rdDetermineBonds on the same
// molecules.

/// Acrylate's atoms, with coordinates from ETKDG and no bonds.
const ACRYLATE: &str = "
     RDKit          3D

  8  0  0  0  0  0  0  0  0  0999 V2000
   -1.2358    0.0575    0.1045 C   0  0  0  0  0  0  0  0  0  0  0  0
   -0.0440   -0.5343    0.0873 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.1617    0.2599   -0.1471 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.0960    1.5116   -0.3360 O   0  0  0  0  0  0  0  0  0  0  0  0
    2.4330   -0.3171   -0.1739 O   0  0  0  0  0  0  0  0  0  0  0  0
   -1.3611    1.1228   -0.0500 H   0  0  0  0  0  0  0  0  0  0  0  0
   -2.1434   -0.5068    0.2756 H   0  0  0  0  0  0  0  0  0  0  0  0
    0.0936   -1.5936    0.2396 H   0  0  0  0  0  0  0  0  0  0  0  0
M  END
";

/// A methyl radical's atoms.
const METHYL: &str = "
     RDKit          3D

  4  0  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.0900    0.0000    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
   -0.5450    0.9440    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
   -0.5450   -0.9440    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
M  END
";

/// A hydrogen between two carbons, close enough to bond to both.
const BRIDGE: &str = "
     RDKit          3D

  3  0  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.0000    0.0000    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
    2.0500    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
M  END
";

fn atoms(mol_block: &str) -> Mol {
    let params = MolFromMolBlockParams {
        remove_hs: false,
        ..Default::default()
    };
    mol_from_mol_block_with_params(mol_block, &params).unwrap()
}

fn bonds(mol: &Mol) -> Vec<(u32, u32)> {
    let mut pairs: Vec<(u32, u32)> = mol
        .get_bonds()
        .map(|b| {
            let (i, j) = (b.get_begin_atom_idx(), b.get_end_atom_idx());
            (i.min(j), i.max(j))
        })
        .collect();
    pairs.sort();
    pairs
}

fn value<T: std::fmt::Debug>(result: rdkit_cxx::Result<T>) -> bool {
    matches!(result, Err(Error::Value { .. }))
}

#[test]
fn params_defaults() {
    assert_eq!(
        DetermineConnectivityParams::default(),
        DetermineConnectivityParams {
            use_hueckel: false,
            charge: 0,
            cov_factor: 1.3,
            use_vdw: false,
        }
    );
    assert_eq!(
        DetermineBondOrdersParams::default(),
        DetermineBondOrdersParams {
            charge: 0,
            allow_charged_fragments: true,
            embed_chiral: true,
            use_atom_map: false,
            max_iterations: 0,
        }
    );
    assert_eq!(
        DetermineBondsParams::default(),
        DetermineBondsParams {
            use_hueckel: false,
            charge: 0,
            cov_factor: 1.3,
            allow_charged_fragments: true,
            embed_chiral: true,
            use_atom_map: false,
            use_vdw: false,
            max_iterations: 0,
        }
    );
}

#[test]
fn connectivity() {
    let ethanol_bonds = vec![
        (0, 1),
        (0, 3),
        (0, 4),
        (0, 5),
        (1, 2),
        (1, 6),
        (1, 7),
        (2, 8),
    ];
    let mut mol = ethanol();
    determine_connectivity(&mut mol).unwrap();
    assert_eq!(bonds(&mol), ethanol_bonds);
    let vdw = DetermineConnectivityParams {
        use_vdw: true,
        ..Default::default()
    };
    let mut mol = ethanol();
    determine_connectivity_with_params(&mut mol, &vdw).unwrap();
    assert_eq!(bonds(&mol), ethanol_bonds);
    let mut mol = ethanol();
    let tight = DetermineConnectivityParams {
        cov_factor: 1.0,
        ..vdw.clone()
    };
    determine_connectivity_with_params(&mut mol, &tight).unwrap();
    assert_eq!(bonds(&mol), vec![(1, 2)]);

    // The atoms are left without implicit hydrogens.
    let mut mol = atoms(ACRYLATE);
    determine_connectivity(&mut mol).unwrap();
    assert_eq!(
        bonds(&mol),
        vec![(0, 1), (0, 5), (0, 6), (1, 2), (1, 7), (2, 3), (2, 4)]
    );
    assert!(mol.get_atoms().all(|atom| atom.get_no_implicit()));

    // Without a conformer, connect-the-dots adds no bonds, and the van der
    // Waals method has no distances.
    let mut mol = mol_from_smiles("CC").unwrap();
    determine_connectivity(&mut mol).unwrap();
    assert_eq!(mol.get_num_bonds(), 0);
    let mut mol = mol_from_smiles("CC").unwrap();
    assert!(value(determine_connectivity_with_params(&mut mol, &vdw)));
}

#[test]
fn bond_orders() {
    let connected = || {
        let mut mol = atoms(ACRYLATE);
        determine_connectivity(&mut mol).unwrap();
        mol
    };
    let anion = DetermineBondOrdersParams {
        charge: -1,
        ..Default::default()
    };
    let mut mol = connected();
    determine_bond_orders_with_params(&mut mol, &anion).unwrap();
    assert_eq!(mol_to_smiles(&mol).unwrap(), "[H]C([H])=C([H])C(=O)[O-]");
    let mapped = DetermineBondOrdersParams {
        use_atom_map: true,
        embed_chiral: false,
        ..anion.clone()
    };
    let mut mol = connected();
    determine_bond_orders_with_params(&mut mol, &mapped).unwrap();
    assert_eq!(
        mol_to_smiles(&mol).unwrap(),
        "[C:1](=[C:2]([C:3](=[O:4])[O-:5])[H:8])([H:6])[H:7]"
    );
    // No ordering gives a neutral molecule; Python raises RDKit's
    // ValueError.
    assert!(value(determine_bond_orders(&mut connected())));
    let radicals = DetermineBondOrdersParams {
        allow_charged_fragments: false,
        ..anion.clone()
    };
    assert!(value(determine_bond_orders_with_params(
        &mut connected(),
        &radicals
    )));

    let methyl = |embed_chiral: bool| {
        let mut mol = atoms(METHYL);
        let params = DetermineBondsParams {
            allow_charged_fragments: false,
            embed_chiral,
            ..Default::default()
        };
        determine_bonds_with_params(&mut mol, &params).unwrap();
        mol
    };
    let mol = methyl(true);
    assert_eq!(mol_to_smiles(&mol).unwrap(), "[H][C]([H])[H]");
    assert_eq!(
        mol.get_atom_with_idx(0)
            .unwrap()
            .get_num_radical_electrons(),
        1
    );
    assert_eq!(mol_to_smiles(&methyl(false)).unwrap(), "[H]C([H])[H]");
}

#[test]
fn bonds_from_coordinates() {
    let anion = DetermineBondsParams {
        charge: -1,
        ..Default::default()
    };
    for params in [
        anion.clone(),
        DetermineBondsParams {
            use_vdw: true,
            ..anion.clone()
        },
    ] {
        let mut mol = atoms(ACRYLATE);
        determine_bonds_with_params(&mut mol, &params).unwrap();
        assert_eq!(mol_to_smiles(&mol).unwrap(), "[H]C([H])=C([H])C(=O)[O-]");
    }
    // Python raises MaxFindBondOrdersItersExceeded, a RuntimeError.
    for max_iterations in [1, 2] {
        let params = DetermineBondsParams {
            max_iterations,
            ..anion.clone()
        };
        assert!(matches!(
            determine_bonds_with_params(&mut atoms(ACRYLATE), &params),
            Err(Error::Runtime { .. })
        ));
    }
    // A molecule of one atom or none is left as it is.
    let mut one = mol_from_smiles("[Rf]").unwrap();
    determine_bonds(&mut one).unwrap();
    determine_bonds(&mut Mol::default()).unwrap();
}

fn hueckel_params(charge: i32) -> DetermineConnectivityParams {
    DetermineConnectivityParams {
        use_hueckel: true,
        charge,
        ..Default::default()
    }
}

// Atoms without bonds, and what Python's rdDetermineBonds (RDKit 2026.09.3)
// leaves of them with useHueckel: "raises" where it raises, and "fail"
// where its process exits or crashes; written by
// tests/data/hueckel_expected.py.
const HUECKEL_EXPECTED: &str = include_str!("data/hueckel_expected.txt");

/// A molecule of the atoms in "atomic number,x,y,z;...".
fn hueckel_atoms(text: &str) -> Mol {
    let mut mol = RWMol::default();
    let mut positions = Vec::new();
    for atom in text.split(';') {
        let fields: Vec<&str> = atom.split(',').collect();
        mol.add_atom(&Atom::from_num(fields[0].parse().unwrap()));
        let [x, y, z] = [fields[1], fields[2], fields[3]].map(|v| v.parse().unwrap());
        positions.push(Point3D::new(x, y, z));
    }
    let mut conf = Conformer::new(positions.len() as u32);
    conf.set_positions(&positions).unwrap();
    mol.add_conformer(&conf).unwrap();
    mol.into()
}

/// The bonds as "begin-end:order", the formal charges, and the radical
/// electrons, as hueckel_expected.py writes them.
fn hueckel_state(mol: &Mol) -> String {
    let bonds: Vec<String> = mol
        .get_bonds()
        .map(|b| {
            let order = b.get_bond_type_as_double().unwrap();
            format!(
                "{}-{}:{order:?}",
                b.get_begin_atom_idx(),
                b.get_end_atom_idx()
            )
        })
        .collect();
    let charges: Vec<String> = mol
        .get_atoms()
        .map(|a| a.get_formal_charge().to_string())
        .collect();
    let radicals: Vec<String> = mol
        .get_atoms()
        .map(|a| a.get_num_radical_electrons().to_string())
        .collect();
    format!(
        "{}/{}/{}",
        bonds.join(" "),
        charges.join(" "),
        radicals.join(" ")
    )
}

#[test]
fn hueckel_matches_python() {
    if !hueckel_enabled() {
        return;
    }
    let check =
        |name: &str, atoms: &str, result: rdkit_cxx::Result<()>, mol: &Mol, expected: &str| {
            match expected {
                // Where Python's process exits or crashes, the molecule stays
                // as it was.
                "fail" => {
                    assert!(value(result), "{name}");
                    assert_eq!(
                        hueckel_state(mol),
                        hueckel_state(&hueckel_atoms(atoms)),
                        "{name}"
                    );
                }
                "raises" => assert!(value(result), "{name}"),
                _ => {
                    result.unwrap_or_else(|e| panic!("{name}: {e:?}"));
                    assert_eq!(hueckel_state(mol), expected, "{name}");
                }
            }
        };
    let mut cases = 0;
    for line in HUECKEL_EXPECTED.lines() {
        let fields: Vec<&str> = line.split('|').collect();
        let (name, charge) = (fields[0], fields[1].parse().unwrap());
        let mut mol = hueckel_atoms(fields[2]);
        let result = determine_connectivity_with_params(&mut mol, &hueckel_params(charge));
        check(name, fields[2], result, &mol, fields[3]);
        let mut mol = hueckel_atoms(fields[2]);
        let params = DetermineBondsParams {
            use_hueckel: true,
            charge,
            ..Default::default()
        };
        let result = determine_bonds_with_params(&mut mol, &params);
        check(name, fields[2], result, &mol, fields[4]);
        cases += 1;
    }
    assert_eq!(cases, 29);
}

#[test]
fn hueckel() {
    if !hueckel_enabled() {
        assert!(value(determine_connectivity_with_params(
            &mut ethanol(),
            &hueckel_params(0)
        )));
        return;
    }
    let hueckel = hueckel_params(0);
    // The bonds the molecule came with go first.
    let mut mol = ethanol();
    let ethanol_bonds = bonds(&mol);
    determine_connectivity_with_params(&mut mol, &hueckel).unwrap();
    assert_eq!(bonds(&mol), ethanol_bonds);

    // The Hückel method sets the first atom's charge.
    let mut mol = atoms(ACRYLATE);
    determine_connectivity_with_params(&mut mol, &hueckel_params(-1)).unwrap();
    assert_eq!(mol.get_num_bonds(), 7);
    assert_eq!(mol.get_atom_with_idx(0).unwrap().get_formal_charge(), -1);
    // Then the bond orders do not add up; Python raises RDKit's ValueError.
    let acrylate = DetermineBondsParams {
        use_hueckel: true,
        charge: -1,
        ..Default::default()
    };
    assert!(value(determine_bonds_with_params(
        &mut atoms(ACRYLATE),
        &acrylate
    )));

    // YAeHMOP reads a dummy atom's parameters from a null file, and Python
    // crashes; it has none for elements past lawrencium, and Python exits.
    // The molecule keeps its bonds and its first atom's charge.
    for atomic_num in [0, 104] {
        let mut mol = ethanol();
        mol.get_atom_with_idx_mut(1)
            .unwrap()
            .set_atomic_num(atomic_num);
        assert!(value(determine_connectivity_with_params(
            &mut mol,
            &hueckel_params(1)
        )));
        assert_eq!(bonds(&mol), ethanol_bonds);
        assert_eq!(mol.get_atom_with_idx(0).unwrap().get_formal_charge(), 0);
    }

    // Methyl has 7 valence electrons in 7 orbitals, so its charge can be
    // from -7 to 6. Python's YAeHMOP exits the process past them.
    // The first atom keeps the charge in 8 bits: 262 is 6, -200 is 56, and
    // i32::MIN is 0.
    for (charge, ok) in [
        (-8, false),
        (-7, true),
        (6, true),
        (7, false),
        (262, true),
        (-200, false),
        (i32::MIN, true),
    ] {
        let result =
            determine_connectivity_with_params(&mut atoms(METHYL), &hueckel_params(charge));
        assert_eq!(result.is_ok(), ok, "{charge}: {result:?}");
        assert!(ok || value(result));
    }

    // Python raises ValueError without a conformer, and RDKit's range error,
    // a RuntimeError, without atoms.
    let mut flat = mol_from_smiles("[H][H]").unwrap();
    assert!(value(determine_connectivity_with_params(
        &mut flat, &hueckel
    )));
    assert_eq!(flat.get_num_bonds(), 1);
    assert!(matches!(
        determine_connectivity_with_params(&mut Mol::default(), &hueckel),
        Err(Error::Runtime { .. })
    ));
}

#[test]
fn inputs_rdkit_trusts() {
    // Connect-the-dots casts each coordinate over 5.45 to int.
    for x in [f64::NAN, f64::INFINITY, 1e8] {
        let mut mol = ethanol();
        mol.get_conformer_mut()
            .unwrap()
            .set_atom_position(8, Point3D::new(x, 0.0, 0.0))
            .unwrap();
        assert!(value(determine_connectivity(&mut mol.clone())));
        assert!(value(determine_bonds(&mut mol.clone())));
        // The van der Waals method compares distances alone.
        let vdw = DetermineConnectivityParams {
            use_vdw: true,
            ..Default::default()
        };
        determine_connectivity_with_params(&mut mol, &vdw).unwrap();
    }

    // RDKit takes std::abs of the charge, undefined for i32::MIN.
    let radicals = DetermineBondsParams {
        allow_charged_fragments: false,
        charge: i32::MIN,
        ..Default::default()
    };
    assert!(value(determine_bonds_with_params(
        &mut atoms(METHYL),
        &radicals
    )));
}

#[test]
fn monomer_info_connect_the_dots_would_misread() {
    let pdb = |residue_number: i32| {
        AtomPDBResidueInfo::new_with_params(
            " X  ",
            &AtomPDBResidueInfoParams {
                residue_name: "ALA".to_owned(),
                residue_number,
                ..Default::default()
            },
        )
    };
    // Python's results: with no residues the hydrogen keeps its first
    // bond, and with PDB residues the bond within its residue.
    let mut mol = atoms(BRIDGE);
    determine_connectivity(&mut mol).unwrap();
    assert_eq!(bonds(&mol), vec![(0, 1)]);
    let mut mol = atoms(BRIDGE);
    for (i, residue) in [1, 2, 2].into_iter().enumerate() {
        mol.get_atom_with_idx_mut(i as u32)
            .unwrap()
            .set_pdb_residue_info(&pdb(residue));
    }
    determine_connectivity(&mut mol).unwrap();
    assert_eq!(bonds(&mol), vec![(1, 2)]);

    // RDKit would read other monomer info as PDB residue info, past its
    // end, whatever its type (U10); the call hides it, and puts it back.
    let mut mol = atoms(BRIDGE);
    for (i, residue) in [1, 2, 2].into_iter().enumerate() {
        let info = AtomMonomerInfo::new_with_params(
            AtomMonomerType::Other,
            &AtomMonomerInfoParams {
                res_num: residue,
                ..Default::default()
            },
        )
        .unwrap();
        mol.get_atom_with_idx_mut(i as u32)
            .unwrap()
            .set_monomer_info(&info);
    }
    determine_connectivity(&mut mol).unwrap();
    assert_eq!(bonds(&mol), vec![(0, 1)]);
    for (i, residue) in [1, 2, 2].into_iter().enumerate() {
        let info = mol
            .get_atom_with_idx(i as u32)
            .unwrap()
            .get_monomer_info()
            .unwrap();
        assert_eq!(info.get_residue_number(), residue);
        assert_eq!(info.get_monomer_type(), AtomMonomerType::Other);
    }
}

#[test]
fn concurrent_bond_orders() {
    // Each call swaps the process's SIGINT handler through RDKit's static
    // variables; the wrapper runs one at a time.
    let handles: Vec<_> = (0..4)
        .map(|_| {
            std::thread::spawn(|| {
                for _ in 0..5 {
                    let mut mol = atoms(ACRYLATE);
                    let params = DetermineBondsParams {
                        charge: -1,
                        ..Default::default()
                    };
                    determine_bonds_with_params(&mut mol, &params).unwrap();
                }
            })
        })
        .collect();
    for handle in handles {
        handle.join().unwrap();
    }
}
