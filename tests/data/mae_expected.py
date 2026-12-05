# Copyright (c) 2026 Genesis Molecular AI, Inc.
# All rights reserved.
# Use of this source code is governed by a BSD-style
# license that can be found in the LICENSE file.

"""Writes mae_expected.txt, which tests/mae_mol_supplier.rs reads: what MaeMolSupplier
gives for the Maestro files here, with and without sanitization and hydrogens.

Lines are tab-separated. "M" opens a structure (file, sanitize, removeHs, index, then
"error" or its atom count, whether it is 3D, and its SMILES); "P" is one of its
properties, "A" an atom, "Q" a property of the atom before it, and "B" a bond.
Doubles are written as their bits, and strings in quotes with their backslashes, tabs
and line ends escaped. "L" gives the structure count of a file that can be parsed to its end.

Run it with RDKit's Python from the repository's root:
python tests/data/mae_expected.py > tests/data/mae_expected.txt
"""

import struct

from rdkit import Chem, RDLogger

FILES = ["NCI_aids_few", "bad_ppty", "benzene", "props_test", "residue", "stereochem"]


def bits(x):
    return struct.unpack("<q", struct.pack("<d", x))[0]


def enum(value):
    """The value's name as Rust's Debug gives it, in lower case."""
    return value.name.replace("_", "").lower()


def props(tag, obj):
    values = obj.GetPropsAsDict(includePrivate=True, includeComputed=False, autoConvertStrings=False)
    for name in obj.GetPropNames(includePrivate=True, includeComputed=False):
        value = values[name]
        if isinstance(value, bool):
            kind, value = "b", int(value)
        elif isinstance(value, int):
            kind = "i"
        elif isinstance(value, float):
            kind, value = "d", bits(value)
        else:
            kind = "s"
            value = value.replace("\\", "\\\\").replace("\t", "\\t").replace("\n", "\\n")
            value = f'"{value}"'
        print(tag, name, kind, value, sep="\t")


def dump(mol):
    conf = mol.GetConformer()
    smiles = Chem.MolToSmiles(mol) if not mol.NeedsUpdatePropertyCache() else "-"
    print(mol.GetNumAtoms(), int(conf.Is3D()), smiles, sep="\t")
    props("P", mol)
    for atom in mol.GetAtoms():
        pos = conf.GetAtomPosition(atom.GetIdx())
        info = atom.GetPDBResidueInfo()
        pdb = "-"
        if info is not None:
            pdb = "|".join(
                str(v)
                for v in (
                    info.GetName(),
                    info.GetResidueName(),
                    info.GetChainId(),
                    info.GetInsertionCode(),
                    info.GetResidueNumber(),
                    bits(info.GetOccupancy()),
                    bits(info.GetTempFactor()),
                )
            )
        print(
            "A",
            atom.GetAtomicNum(),
            atom.GetFormalCharge(),
            enum(atom.GetChiralTag()),
            bits(pos.x),
            bits(pos.y),
            bits(pos.z),
            pdb,
            sep="\t",
        )
        props("Q", atom)
    for bond in mol.GetBonds():
        print(
            "B",
            bond.GetBeginAtomIdx(),
            bond.GetEndAtomIdx(),
            enum(bond.GetBondType()),
            enum(bond.GetStereo()),
            ",".join(str(a) for a in bond.GetStereoAtoms()) or "-",
            sep="\t",
        )


def main():
    RDLogger.DisableLog("rdApp.*")
    for name in FILES:
        path = f"tests/data/{name}.mae"
        parsed = True
        for sanitize, remove_hs in ((True, True), (True, False), (False, False)):
            supplier = Chem.MaeMolSupplier(path, sanitize=sanitize, removeHs=remove_hs)
            index = 0
            while not supplier.atEnd():
                print("M", name, int(sanitize), int(remove_hs), index, sep="\t", end="\t")
                try:
                    mol = next(supplier)
                except RuntimeError as error:
                    print("error")
                    # Text that cannot be parsed raises the same error forever.
                    if "Line " in str(error) and "column " in str(error):
                        parsed = False
                        break
                else:
                    dump(mol)
                index += 1
        # len() does not return for text that cannot be parsed.
        if parsed:
            print("L", name, len(Chem.MaeMolSupplier(path)), sep="\t")


if __name__ == "__main__":
    main()
