# Copyright (c) 2026 Genesis Molecular AI, Inc.
# All rights reserved.
# Use of this source code is governed by a BSD-style
# license that can be found in the LICENSE file.

"""Writes eht_expected.txt, which tests/rd_eht_tools.rs reads: molecules and what
rdEHTTools.RunMol gives for them.

Each line is a case: its name, its atoms ("atomic number, formal charge, x, y, z"
joined by ";"), the exit status of the Python process that ran it, and RunMol's
results, separated by "|". Each case runs in its own process, because Python exits or
crashes on some: the results are "fail" when it printed none, and the status is not 0
when it crashed after printing them.

Run it with RDKit's Python: python tests/data/eht_expected.py > tests/data/eht_expected.txt
"""

import subprocess
import sys

from rdkit import Chem
from rdkit.Chem import AllChem, rdEHTTools
from rdkit.Geometry import Point3D

EMBEDDED = {
    "methanol": "CO",
    "water": "O",
    "benzene": "c1ccccc1",
    "ammonium": "[NH4+]",
    "acetate": "CC(=O)[O-]",
    "thiophene": "c1ccsc1",
    "chloroform": "ClC(Cl)Cl",
}
BY_HAND = {
    "h2": [(1, 0, 0.0, 0.0, 0.0), (1, 0, 0.74, 0.0, 0.0)],
    "h": [(1, 0, 0.0, 0.0, 0.0)],
    "he": [(2, 0, 0.0, 0.0, 0.0)],
    "hydride": [(1, -1, 0.0, 0.0, 0.0)],
    "proton": [(1, 1, 0.0, 0.0, 0.0)],
    "h2_far": [(1, 0, 0.0, 0.0, 0.0), (1, 0, 30.0, 0.0, 0.0)],
    "fecl2": [(26, 0, 0.0, 0.0, 0.0), (17, 0, 2.1, 0.0, 0.0), (17, 0, -2.1, 0.0, 0.0)],
    "cef3": [
        (58, 0, 0.0, 0.0, 0.0),
        (9, 0, 2.1, 0.0, 0.0),
        (9, 0, -1.05, 1.8187, 0.0),
        (9, 0, -1.05, -1.8187, 0.3),
    ],
}


def cases():
    for name, smiles in EMBEDDED.items():
        mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
        AllChem.EmbedMolecule(mol, randomSeed=42)
        positions = mol.GetConformer().GetPositions()
        yield (
            name,
            [
                (atom.GetAtomicNum(), atom.GetFormalCharge(), *(round(float(v), 4) for v in positions[atom.GetIdx()]))
                for atom in mol.GetAtoms()
            ],
        )
    yield from BY_HAND.items()
    # Every element YAeHMOP's table has, next to a hydrogen.
    for z in range(1, 104):
        yield f"element{z}", [(z, 0, 0.0, 0.0, 0.0), (1, 0, 0.9, 0.7, 0.98)]


def atoms_text(atoms):
    return ";".join(",".join(repr(v) for v in atom) for atom in atoms)


def run(text):
    atoms = [field.split(",") for field in text.split(";")]
    mol = Chem.RWMol()
    conf = Chem.Conformer(len(atoms))
    for i, (z, charge, x, y, zc) in enumerate(atoms):
        atom = Chem.Atom(int(z))
        atom.SetFormalCharge(int(charge))
        mol.AddAtom(atom)
        conf.SetAtomPosition(i, Point3D(float(x), float(y), float(zc)))
    mol.AddConformer(conf)
    ok, res = rdEHTTools.RunMol(mol, keepOverlapAndHamiltonianMatrices=True)
    assert ok
    fields = [
        [res.numOrbitals, res.numElectrons, res.fermiEnergy, res.totalEnergy],
        res.GetAtomicCharges(),
        res.GetOrbitalEnergies(),
        res.GetReducedOverlapPopulationMatrix(),
        res.GetReducedChargeMatrix().flatten(),
        res.GetHamiltonian().flatten(),
        res.GetOverlapMatrix().flatten(),
    ]
    print("|".join(" ".join(repr(v.item() if hasattr(v, "item") else v) for v in field) for field in fields))


def main():
    if len(sys.argv) == 2:
        run(sys.argv[1])
        return
    for name, atoms in cases():
        text = atoms_text(atoms)
        done = subprocess.run([sys.executable, __file__, text], capture_output=True, text=True, check=False)
        lines = [line for line in done.stdout.splitlines() if "|" in line]
        print(f"{name}|{text}|{done.returncode}|{lines[-1] if lines else 'fail'}")


if __name__ == "__main__":
    main()
