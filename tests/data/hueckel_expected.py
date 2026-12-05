# Copyright (c) 2026 Genesis Molecular AI, Inc.
# All rights reserved.
# Use of this source code is governed by a BSD-style
# license that can be found in the LICENSE file.

"""Writes hueckel_expected.txt, which tests/determine_bonds.rs reads: atoms without
bonds and what rdDetermineBonds gives for them with useHueckel.

Each line is a case: its name, the charge passed, its atoms ("atomic number, x, y, z"
joined by ";"), what DetermineConnectivity leaves, and what DetermineBonds leaves,
separated by "|". A result is the bonds ("begin-end:order" joined by " "), the atoms'
formal charges, and their radical electrons, separated by "/"; "raises" where Python
raised an exception; and "fail" where its process exited or crashed before it printed
one. Each call runs in its own process, because Python exits or crashes on some.

Run it with RDKit's Python: python tests/data/hueckel_expected.py > tests/data/hueckel_expected.txt
"""

import os
import subprocess
import sys

from rdkit import Chem, RDConfig
from rdkit.Chem import AllChem, rdDetermineBonds
from rdkit.Geometry import Point3D

# SMILES and the molecule's charge.
EMBEDDED = {
    "methanol": ("CO", 0),
    "water": ("O", 0),
    "benzene": ("c1ccccc1", 0),
    "ethene": ("C=C", 0),
    "acetonitrile": ("CC#N", 0),
    "acetic_acid": ("CC(=O)O", 0),
    "ammonium": ("[NH4+]", 1),
    "acetate": ("CC(=O)[O-]", -1),
    "glycine_zwitterion": ("[NH3+]CC(=O)[O-]", 0),
    "pyridinium": ("c1cc[nH+]cc1", 1),
    "thiophene": ("c1ccsc1", 0),
    "chloroform": ("ClC(Cl)Cl", 0),
    "dmso": ("CS(=O)C", 0),
    "alanine": ("C[C@H](N)C(=O)O", 0),
    "water_and_methane": ("O.C", 0),
}
# The charge and the atoms.
METHYL = [(6, 0.0, 0.0, 0.0), (1, 1.09, 0.0, 0.0), (1, -0.545, 0.944, 0.0), (1, -0.545, -0.944, 0.0)]
BY_HAND = {
    "h2": (0, [(1, 0.0, 0.0, 0.0), (1, 0.74, 0.0, 0.0)]),
    "h2_cation": (1, [(1, 0.0, 0.0, 0.0), (1, 0.74, 0.0, 0.0)]),
    "h2_dianion": (-2, [(1, 0.0, 0.0, 0.0), (1, 0.74, 0.0, 0.0)]),
    "h2_far": (0, [(1, 0.0, 0.0, 0.0), (1, 30.0, 0.0, 0.0)]),
    "h2_no_electrons": (2, [(1, 0.0, 0.0, 0.0), (1, 0.74, 0.0, 0.0)]),
    "h": (0, [(1, 0.0, 0.0, 0.0)]),
    "proton": (1, [(1, 0.0, 0.0, 0.0)]),
    "he2": (0, [(2, 0.0, 0.0, 0.0), (2, 1.0, 0.0, 0.0)]),
    "methyl": (0, METHYL),
    "methyl_full": (-7, METHYL),
    "methyl_one_electron": (6, METHYL),
    "methyl_too_many": (-8, METHYL),
    "fecl2": (0, [(26, 0.0, 0.0, 0.0), (17, 2.1, 0.0, 0.0), (17, -2.1, 0.0, 0.0)]),
    "dummy": (0, [(0, 0.0, 0.0, 0.0), (1, 1.0, 0.0, 0.0)]),
}


def cases():
    for name, (smiles, charge) in EMBEDDED.items():
        mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
        AllChem.EmbedMolecule(mol, randomSeed=42)
        positions = mol.GetConformer().GetPositions()
        yield (
            name,
            charge,
            [(atom.GetAtomicNum(), *(round(float(v), 4) for v in positions[atom.GetIdx()])) for atom in mol.GetAtoms()],
        )
    for name, (charge, atoms) in BY_HAND.items():
        yield name, charge, atoms


def run(function, charge, text):
    atoms = [field.split(",") for field in text.split(";")]
    mol = Chem.RWMol()
    conf = Chem.Conformer(len(atoms))
    for i, (z, x, y, zc) in enumerate(atoms):
        mol.AddAtom(Chem.Atom(int(z)))
        conf.SetAtomPosition(i, Point3D(float(x), float(y), float(zc)))
    mol.AddConformer(conf)
    try:
        getattr(rdDetermineBonds, function)(mol, useHueckel=True, charge=int(charge))
    except Exception:
        print("result raises")
        return
    bonds = " ".join(f"{b.GetBeginAtomIdx()}-{b.GetEndAtomIdx()}:{b.GetBondTypeAsDouble()}" for b in mol.GetBonds())
    charges = " ".join(str(a.GetFormalCharge()) for a in mol.GetAtoms())
    radicals = " ".join(str(a.GetNumRadicalElectrons()) for a in mol.GetAtoms())
    print(f"result {bonds}/{charges}/{radicals}")


def main():
    if len(sys.argv) == 4:
        run(*sys.argv[1:])
        return
    # RunMol reads $RDBASE/Data/eht_parms.dat, and frees memory twice without it.
    env = dict(os.environ, RDBASE=os.path.dirname(RDConfig.RDDataDir))
    for name, charge, atoms in cases():
        text = ";".join(",".join(repr(v) for v in atom) for atom in atoms)
        results = []
        for function in ("DetermineConnectivity", "DetermineBonds"):
            done = subprocess.run(
                [sys.executable, __file__, function, str(charge), text],
                capture_output=True,
                text=True,
                check=False,
                env=env,
            )
            lines = [line[7:] for line in done.stdout.splitlines() if line.startswith("result ")]
            results.append(lines[-1] if lines else "fail")
        print(f"{name}|{charge}|{text}|{results[0]}|{results[1]}")


if __name__ == "__main__":
    main()
