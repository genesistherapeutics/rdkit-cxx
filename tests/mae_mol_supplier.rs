// Copyright (c) 2026 Genesis Molecular AI, Inc.
// All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

use rdkit_cxx::Error;
use rdkit_cxx::chem::rdchem::{GetPropNamesParams, GetPropsAsDictParams, Mol, PropValue};
use rdkit_cxx::chem::rdmolfiles::{MaeMolSupplier, MaeMolSupplierParams, mol_to_smiles};

// What Python's MaeMolSupplier (RDKit 2026.09.1) gives for the Maestro files
// in tests/data; written by tests/data/mae_expected.py, which describes the
// lines.
const EXPECTED: &str = include_str!("data/mae_expected.txt");

const FILES: [&str; 6] = [
    "NCI_aids_few",
    "bad_ppty",
    "benzene",
    "props_test",
    "residue",
    "stereochem",
];

fn path(name: &str) -> String {
    format!("{}/tests/data/{name}.mae", env!("CARGO_MANIFEST_DIR"))
}

fn params(sanitize: bool, remove_hs: bool) -> MaeMolSupplierParams {
    MaeMolSupplierParams {
        sanitize,
        remove_hs,
    }
}

fn props(
    tag: &str,
    names: Vec<String>,
    values: std::collections::BTreeMap<String, PropValue>,
    lines: &mut Vec<String>,
) {
    for name in names {
        let (kind, value) = match &values[&name] {
            PropValue::Bool(v) => ("b", u8::from(*v).to_string()),
            PropValue::Int(v) => ("i", v.to_string()),
            PropValue::Unsigned(v) => ("i", v.to_string()),
            PropValue::Double(v) => ("d", (v.to_bits() as i64).to_string()),
            PropValue::String(v) => {
                let v = v
                    .replace('\\', "\\\\")
                    .replace('\t', "\\t")
                    .replace('\n', "\\n");
                ("s", format!("\"{v}\""))
            }
            other => panic!("{name}: {other:?}"),
        };
        lines.push(format!("{tag}\t{name}\t{kind}\t{value}"));
    }
}

/// The molecule as mae_expected.py's `dump` writes it; the first line lacks
/// the structure's place.
fn dump(mol: &Mol) -> Vec<String> {
    let names = GetPropNamesParams {
        include_private: true,
        include_computed: false,
    };
    let dict = GetPropsAsDictParams {
        include_private: true,
        include_computed: false,
        auto_convert_strings: false,
    };
    let bits = |v: f64| v.to_bits() as i64;
    let name = |v: &dyn std::fmt::Debug| format!("{v:?}").to_lowercase();
    let conf = mol.get_conformer().unwrap();
    let smiles = if mol.needs_update_property_cache() {
        "-".to_owned()
    } else {
        mol_to_smiles(mol).unwrap()
    };
    let mut lines = vec![format!(
        "{}\t{}\t{smiles}",
        mol.get_num_atoms(),
        u8::from(conf.is_3d())
    )];
    props(
        "P",
        mol.get_prop_names_with_params(&names).unwrap(),
        mol.get_props_as_dict_with_params(&dict).unwrap(),
        &mut lines,
    );
    for atom in mol.get_atoms() {
        let pos = conf.get_atom_position(atom.get_idx()).unwrap();
        let pdb = match atom.get_pdb_residue_info().unwrap() {
            Some(info) => format!(
                "{}|{}|{}|{}|{}|{}|{}",
                info.get_name().unwrap(),
                info.get_residue_name().unwrap(),
                info.get_chain_id().unwrap(),
                info.get_insertion_code().unwrap(),
                info.get_residue_number(),
                bits(info.get_occupancy()),
                bits(info.get_temp_factor()),
            ),
            None => "-".to_owned(),
        };
        lines.push(format!(
            "A\t{}\t{}\t{}\t{}\t{}\t{}\t{pdb}",
            atom.get_atomic_num(),
            atom.get_formal_charge(),
            name(&atom.get_chiral_tag()),
            bits(pos.x),
            bits(pos.y),
            bits(pos.z),
        ));
        props(
            "Q",
            atom.get_prop_names_with_params(&names).unwrap(),
            atom.get_props_as_dict_with_params(&dict).unwrap(),
            &mut lines,
        );
    }
    for bond in mol.get_bonds() {
        let stereo_atoms: Vec<String> = bond
            .get_stereo_atoms()
            .iter()
            .map(ToString::to_string)
            .collect();
        lines.push(format!(
            "B\t{}\t{}\t{}\t{}\t{}",
            bond.get_begin_atom_idx(),
            bond.get_end_atom_idx(),
            name(&bond.get_bond_type()),
            name(&bond.get_stereo()),
            if stereo_atoms.is_empty() {
                "-".to_owned()
            } else {
                stereo_atoms.join(",")
            },
        ));
    }
    lines
}

#[test]
fn defaults() {
    assert_eq!(MaeMolSupplierParams::default(), params(true, true));
}

#[test]
fn matches_python() {
    let mut actual = Vec::new();
    let mut structures = 0;
    for name in FILES {
        for (sanitize, remove_hs) in [(true, true), (true, false), (false, false)] {
            let mut supplier =
                MaeMolSupplier::new_with_params(path(name), &params(sanitize, remove_hs)).unwrap();
            for (index, mol) in supplier.mols().enumerate() {
                let place = format!(
                    "M\t{name}\t{}\t{}\t{index}",
                    u8::from(sanitize),
                    u8::from(remove_hs)
                );
                match mol {
                    Ok(mol) => {
                        let mut lines = dump(&mol);
                        lines[0] = format!("{place}\t{}", lines[0]);
                        actual.append(&mut lines);
                        structures += 1;
                    }
                    Err(Error::Runtime { .. }) => actual.push(format!("{place}\terror")),
                    Err(err) => panic!("{place}: {err}"),
                }
            }
        }
        match MaeMolSupplier::new(path(name)).unwrap().len() {
            Ok(length) => actual.push(format!("L\t{name}\t{length}")),
            // Python's len() does not return here.
            Err(err) => assert!(matches!(err, Error::Runtime { .. }), "{name}: {err}"),
        }
    }
    let expected: Vec<&str> = EXPECTED.lines().collect();
    for (line, (a, e)) in actual.iter().zip(&expected).enumerate() {
        assert_eq!(a, e, "line {}", line + 1);
    }
    assert_eq!(actual.len(), expected.len());
    assert_eq!(structures, 75);
}

const METHANOL: &str = r#"{ s_m_m2io_version ::: 2.0.0 }
f_m_ct {
 s_m_title
 r_user_score
 :::
 "methanol"
 -1.5
 m_atom[2] {
  i_m_atomic_number r_m_x_coord r_m_y_coord r_m_z_coord i_m_formal_charge
  :::
  1 6 0.0 0.0 0.0 0
  2 8 1.4 0.0 0.0 <>
  :::
 }
 m_bond[1] {
  i_m_from i_m_to i_m_order
  :::
  1 1 2 1
  :::
 }
}
"#;

fn read(text: &str) -> Vec<rdkit_cxx::Result<Mol>> {
    let mut supplier = MaeMolSupplier::default();
    match supplier.set_data(text) {
        Ok(()) => supplier.mols().collect(),
        Err(err) => vec![Err(err)],
    }
}

fn one(text: &str) -> rdkit_cxx::Result<Mol> {
    let mut mols = read(text);
    assert_eq!(mols.len(), 1, "{text}");
    mols.remove(0)
}

fn runtime<T>(result: &rdkit_cxx::Result<T>) -> bool {
    matches!(result, Err(Error::Runtime { .. }))
}

#[test]
fn reads_text() {
    let mol = one(METHANOL).unwrap();
    assert_eq!(mol_to_smiles(&mol).unwrap(), "CO");
    assert_eq!(mol.get_prop("_Name").unwrap(), "methanol");
    assert_eq!(mol.get_double_prop("r_user_score").unwrap(), -1.5);
    // A comment, a quoted name with an escaped quote, and a property of
    // the rdk author, which loses its prefix.
    let text = METHANOL
        .replace(" s_m_title\n", " # a comment #\n s_m_title\n i_rdk_count\n")
        .replace(" \"methanol\"\n", " \"meth\\\"anol\"\n 7\n");
    let mol = one(&text).unwrap();
    assert_eq!(mol.get_prop("_Name").unwrap(), "meth\"anol");
    assert_eq!(mol.get_int_prop("count").unwrap(), 7);
}

#[test]
fn positions() {
    let two = format!("{METHANOL}{}", METHANOL.replace("methanol", "second"));
    let mut supplier = MaeMolSupplier::default();
    assert!(supplier.at_end());
    assert!(matches!(
        supplier.get(0),
        Err(Error::Index { index: 0, len: 0 })
    ));
    supplier.set_data(&two).unwrap();
    assert_eq!(supplier.len().unwrap(), 2);
    assert!(!supplier.is_empty().unwrap());
    assert_eq!(
        supplier.get(1).unwrap().get_prop("_Name").unwrap(),
        "second"
    );
    assert!(supplier.at_end());
    assert_eq!(
        supplier.get(0).unwrap().get_prop("_Name").unwrap(),
        "methanol"
    );
    // The iterator goes on from the supplier's place.
    assert_eq!(supplier.mols().count(), 1);
    assert!(matches!(
        supplier.get(2),
        Err(Error::Index { index: 2, len: 2 })
    ));
    supplier.reset().unwrap();
    assert_eq!(supplier.mols().count(), 2);
    assert!(matches!(
        MaeMolSupplier::new(path("missing")),
        Err(Error::Os { .. })
    ));
    let file = std::fs::File::open(path("benzene")).unwrap();
    let mut supplier = MaeMolSupplier::from_fileobj(file).unwrap();
    assert_eq!(supplier.mols().count(), 1);
}

/// Input for which maeparser or RDKit's MaeMolSupplier read memory they do
/// not own, or overflow an integer.
#[test]
fn refuses_what_rdkit_trusts() {
    let bond = |row: &str| METHANOL.replace("  1 1 2 1\n", &format!("  {row}\n"));
    // A bond order outside RDKit's table, whose end iterator it reads.
    assert!(runtime(&one(&bond("1 1 2 9"))));
    // INT_MIN, from which RDKit subtracts one.
    assert!(runtime(&one(&bond("1 -2147483648 2 1"))));
    assert!(runtime(&one(&bond("1 1 3 1"))));
    assert!(runtime(&one(&bond("1 1 <> 1"))));
    // maeparser's integers overflow.
    assert!(runtime(&one(&bond("1 1 99999999999999999999 1"))));
    assert!(runtime(&one(
        &METHANOL.replace("m_atom[2]", "m_atom[99999999999]")
    )));
    // A chirality label without its fields, which RDKit reads anyway.
    let label = |value: &str| {
        METHANOL
            .replace(" s_m_title\n", " s_m_title\n s_st_Chirality_1\n")
            .replace(" \"methanol\"\n", &format!(" \"methanol\"\n {value}\n"))
    };
    assert!(runtime(&one(&label("\"\""))));
    assert!(runtime(&one(&label("1"))));
    // A neighbor named twice, for which RDKit reads past its list.
    let three = label("1_R_2_2")
        .replace("m_atom[2]", "m_atom[3]")
        .replace(
            "  2 8 1.4 0.0 0.0 <>\n",
            "  2 8 1.4 0.0 0.0 <>\n  3 7 0.0 1.4 0.0 0\n",
        )
        .replace("m_bond[1]", "m_bond[2]")
        .replace("  1 1 2 1\n", "  1 1 2 1\n  2 1 3 1\n");
    assert!(runtime(&one(&three)));
    assert!(one(&three.replace("1_R_2_2", "1_R_2_3")).is_ok());
    // Labels RDKit ignores with a warning.
    assert!(one(&label("7_R_1")).is_ok());
    assert!(one(&label("1_X_2")).is_ok());
    // Text that ends where maeparser reads on.
    for end in [
        "f_m_ct { s_m_title ::: ",
        "f_m_ct { b_m_flag ::: ",
        "f_m_ct { ::: m_atom[1] { s_m_name ::: 1 \"",
        "f_m_ct { ::: m_atom[1] { i_m_atomic_number ::: 1 <",
        "f_m_ct {",
        "f",
        "# unterminated",
    ] {
        assert!(read(end).iter().all(runtime), "{end}");
        assert!(!read(end).is_empty(), "{end}");
    }
    assert!(read("").is_empty());
    // After text that cannot be parsed, the error comes once.
    let broken = format!("{METHANOL} f_m_ct ! {METHANOL}");
    let mols = read(&broken);
    assert_eq!(mols.len(), 2);
    assert!(mols[0].is_ok() && runtime(&mols[1]));
}

/// The test files with bytes changed, removed, and repeated: every structure
/// is a molecule or an error.
#[test]
fn mutated_files() {
    let mut state = 0x9e37_79b9_7f4a_7c15_u64;
    let mut next = |below: usize| {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state >> 11) as usize % below
    };
    const BYTES: &[u8] = b"{}[]:\"\\#<>_-.019eE \n\tfpmbirs";
    let (mut molecules, mut errors) = (0, 0);
    for name in FILES {
        let original = std::fs::read(path(name)).unwrap();
        for round in 0..1000 {
            let mut data = original.clone();
            for _ in 0..1 + next(4) {
                let at = next(data.len());
                match next(4) {
                    0 => data[at] = BYTES[next(BYTES.len())],
                    1 => data.truncate(at.max(1)),
                    2 if data.len() > 1 => {
                        data.remove(at);
                    }
                    _ => {
                        let end = (at + next(40)).min(data.len());
                        let copy = data[at..end].to_vec();
                        data.splice(at..at, copy);
                    }
                }
            }
            let sanitize = round % 2 == 0;
            let supplier =
                MaeMolSupplier::from_fileobj_with_params(&data[..], &params(sanitize, sanitize));
            let Ok(mut supplier) = supplier else {
                errors += 1;
                continue;
            };
            for mol in supplier.mols() {
                match mol {
                    Ok(_) => molecules += 1,
                    Err(_) => errors += 1,
                }
            }
            let _ = supplier.len();
        }
    }
    assert!(molecules > 1000 && errors > 100, "{molecules} {errors}");
}

/// A file cut before each of its bytes gives no molecule.
#[test]
fn truncated_file() {
    let data = std::fs::read(path("residue")).unwrap();
    for end in 0..data.len() - 1 {
        if let Ok(mut supplier) = MaeMolSupplier::from_fileobj(&data[..end]) {
            assert!(supplier.mols().all(|mol| mol.is_err()), "{end}");
        }
    }
}
