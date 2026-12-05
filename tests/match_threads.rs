// Copyright (c) 2026 Genesis Molecular AI, Inc.
// All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

//! The calls that hold control_c_mutex shared where RDKit's ControlCHandlers
//! may be constructed at once (wrapper/include/rdkit-cxx/control_c_lock.h),
//! on many threads, beside a call that holds it exclusively: each gives one
//! thread's result, and SIGINT's disposition is left as found, which
//! overlapping handlers alone do not do. In its own test binary, since it
//! sets that disposition.

use rdkit_cxx::chem::qed::qed;
use rdkit_cxx::chem::rd_mol_descriptors::{
    calc_crippen_descriptors, calc_num_amide_bonds, calc_num_heteroatoms,
    get_maccs_keys_fingerprint,
};
use rdkit_cxx::chem::*;

const SIGINT: i32 = 2;
const SIG_IGN: usize = 1;

unsafe extern "C" {
    fn signal(signum: i32, handler: usize) -> usize;
}

const SMILES: [&str; 4] = [
    "CC(=O)Oc1ccccc1C(=O)O",
    "N=C(CCSCc1csc(N=C(N)N)n1)NS(N)(=O)=O",
    "CC(C)Cc1ccc(cc1)C(C)C(=O)NCCO",
    "O=C(NCc1ccccc1)c1ccc2[nH]ccc2c1",
];

fn results(smiles: &str) -> (u64, u64, usize, bool, u32, u32, u32) {
    let mol = mol_from_smiles(smiles).unwrap();
    let query = mol_from_smarts("[$([#6]=O),$(c:n)]~[!#6]").unwrap();
    let matches = mol.get_substruct_matches(&query).unwrap();
    (
        qed(&mol).unwrap().to_bits(),
        calc_crippen_descriptors(&mol).unwrap().0.to_bits(),
        matches.len(),
        mol.has_substruct_match(&query).unwrap(),
        delete_substructs(&mol, &query).unwrap().get_num_atoms(),
        calc_num_heteroatoms(&mol).unwrap(),
        calc_num_amide_bonds(&mol).unwrap(),
    )
}

#[test]
fn shared_matches_on_threads() {
    let expected = SMILES.map(results);
    // SAFETY: SIG_IGN is a valid disposition.
    let found = unsafe { signal(SIGINT, SIG_IGN) };
    std::thread::scope(|scope| {
        for t in 0..8 {
            let expected = &expected;
            scope.spawn(move || {
                for _ in 0..40 {
                    for (smiles, expected) in SMILES.iter().zip(expected) {
                        assert_eq!(results(smiles), *expected);
                    }
                    if t == 0 {
                        let mol = mol_from_smiles(SMILES[0]).unwrap();
                        get_maccs_keys_fingerprint(&mol).unwrap();
                    }
                }
            });
        }
    });
    // SAFETY: `found` is the disposition the process had.
    assert_eq!(unsafe { signal(SIGINT, found) }, SIG_IGN);
}
