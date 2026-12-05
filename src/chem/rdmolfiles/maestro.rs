// Copyright (c) 2026 Genesis Molecular AI, Inc.
// All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

//! `MaeMolSupplier`: molecules from Schrödinger Maestro files.
//!
//! RDKit reads these with maeparser, whose parser reads past its buffer and
//! overflows its integers on malformed input, and RDKit's `MaeMolSupplier`
//! trusts what maeparser returns (a bond order outside its table, an atom
//! index of `INT_MIN`, a chirality label without fields). So this module
//! does not call either: it is a Rust port of both, maeparser's grammar and
//! `MaeMolSupplier`'s molecule building, on the crate's own molecule API.
//!
//! Molecules equal Python's for the files Python reads. Where maeparser or
//! RDKit would read memory they do not own, the record is `Error::Runtime`.
//! Real numbers are rounded correctly, which maeparser's reader does not
//! promise, so a coordinate can differ from Python's in its last digit.

use std::collections::BTreeMap;
use std::io::Read;
use std::ops::Range;
use std::path::Path;

use crate::Result;
use crate::chem::rdchem::{
    Atom, AtomPDBResidueInfo, BondStereo, BondType, ChiralType, Conformer, Mol, RWMol,
};
use crate::chem::rdmolops::{
    AssignAtomChiralTagsFromStructureParams, SanitizeFlags, SanitizeMolParams,
    assign_atom_chiral_tags_from_structure_with_params, assign_stereochemistry,
    detect_bond_stereochemistry_with_conf_id, remove_hs, sanitize_mol, sanitize_mol_with_params,
};
use crate::error::Error;
use crate::geometry::Point3D;

fn runtime<T>(message: impl Into<String>) -> Result<T> {
    Err(Error::Runtime {
        message: message.into(),
    })
}

fn text(bytes: &[u8]) -> Result<String> {
    String::from_utf8(bytes.to_vec()).map_err(|_| Error::Value {
        message: "the Maestro file has text that is not UTF-8".to_owned(),
    })
}

/// A value of a block's own property.
enum Value {
    Bool(bool),
    Int(i32),
    Real(f64),
    Str(String),
}

/// An indexed block (`m_atom[3] { ... }`) as read: the property names and
/// the values' places in the text, a row after a row, each row led by its
/// index. As in maeparser, the values are parsed when the block is used.
struct Indexed {
    keys: Vec<String>,
    tokens: Vec<Range<usize>>,
}

struct Block {
    name: String,
    properties: BTreeMap<String, Value>,
    indexed: BTreeMap<String, Indexed>,
}

/// The sub-blocks one block may nest, where maeparser recurses without limit.
const MAX_DEPTH: usize = 100;

fn is_space(c: u8) -> bool {
    matches!(c, b' ' | b'\n' | b'\r' | b'\t')
}

/// maeparser's grammar (MaeParser.cpp), for text that is all in memory.
struct Parser<'a> {
    data: &'a [u8],
    pos: usize,
    line: usize,
}

impl Parser<'_> {
    fn fail<T>(&self, message: &str) -> Result<T> {
        runtime(format!("Line {}: {message}", self.line))
    }

    fn peek(&self) -> Option<u8> {
        self.data.get(self.pos).copied()
    }

    fn character(&mut self, c: u8) -> bool {
        let found = self.peek() == Some(c);
        self.pos += usize::from(found);
        found
    }

    /// Skips spaces and `# ... #` comments.
    fn whitespace(&mut self) -> Result<()> {
        while let Some(c) = self.peek() {
            match c {
                b'\n' => self.line += 1,
                b'\r' | b' ' | b'\t' => {}
                b'#' => loop {
                    self.pos += 1;
                    match self.peek() {
                        Some(b'#') => break,
                        Some(b'\n') => self.line += 1,
                        Some(_) => {}
                        None => return self.fail("Unterminated comment."),
                    }
                },
                _ => break,
            }
            self.pos += 1;
        }
        Ok(())
    }

    /// The text up to the next space.
    fn word(&mut self) -> Range<usize> {
        let start = self.pos;
        while self.peek().is_some_and(|c| !is_space(c)) {
            self.pos += 1;
        }
        start..self.pos
    }

    fn int(&mut self) -> Result<i32> {
        let start = self.pos;
        let mut value = 0_i64;
        let mut negative = false;
        while let Some(c) = self.peek() {
            match c {
                b']' | b' ' | b'\n' | b'\r' | b'\t' => {
                    if start == self.pos {
                        return self.fail("Missing integer.");
                    }
                    break;
                }
                b'0'..=b'9' => {
                    value = value * 10 + i64::from(c - b'0');
                    // maeparser's int overflows here.
                    if value > i64::from(i32::MAX) {
                        return self.fail("Integer out of range.");
                    }
                }
                b'-' if !negative && value == 0 => negative = true,
                b'-' => return self.fail("Unexpected '-'."),
                _ => return self.fail("Unexpected character."),
            }
            self.pos += 1;
        }
        Ok((if negative { -value } else { value }) as i32)
    }

    fn real(&mut self) -> Result<f64> {
        let start = self.pos;
        while let Some(c) = self.peek() {
            match c {
                b'-' | b'.' | b'0'..=b'9' | b'e' | b'E' => self.pos += 1,
                c if is_space(c) => break,
                _ => return self.fail("Unexpected character in real number."),
            }
        }
        if start == self.pos {
            return self.fail("Missing real.");
        }
        match std::str::from_utf8(&self.data[start..self.pos])
            .ok()
            .and_then(|s| s.parse().ok())
        {
            Some(value) => Ok(value),
            None => self.fail("Bad real number."),
        }
    }

    fn string(&mut self) -> Result<String> {
        match self.peek() {
            // maeparser reads the byte past its buffer here.
            None => self.fail("Missing value."),
            Some(b'"') => {
                self.pos += 1;
                let start = self.pos;
                loop {
                    match self.peek() {
                        Some(b'"') => break,
                        Some(b'\\') => self.pos += 2,
                        Some(_) => self.pos += 1,
                        None => return self.fail("Unterminated quoted string at EOF."),
                    }
                }
                self.pos += 1;
                unescape(&self.data[start..self.pos - 1])
            }
            Some(_) => {
                let word = self.word();
                text(&self.data[word])
            }
        }
    }

    fn bool(&mut self) -> Result<bool> {
        let value = match self.peek() {
            Some(b'1') => true,
            Some(b'0') => false,
            _ => return self.fail("Unexpected character for boolean value."),
        };
        self.pos += 1;
        if self.peek().is_some_and(|c| !is_space(c)) {
            return self.fail("Unexpected character for boolean value.");
        }
        Ok(value)
    }

    /// `<author>_<name>`, ending before a space, `{` or `[`.
    fn author_name(&mut self) -> bool {
        loop {
            match self.peek() {
                Some(b'_') => {
                    self.pos += 1;
                    break;
                }
                Some(c) if c.is_ascii_alphanumeric() => self.pos += 1,
                Some(_) => return false,
                None => break,
            }
        }
        let start = self.pos;
        while let Some(c) = self.peek() {
            if is_space(c) || c == b'{' || c == b'[' {
                return self.pos != start;
            }
            self.pos += 1;
        }
        false
    }

    /// A property's name, `(b|i|r|s)_<author>_<name>`, or `None` at the
    /// `:::` that ends the names.
    fn property_key(&mut self) -> Result<Option<String>> {
        const BAD: &str = "Bad format for property; must be (b|i|r|s)_<author>_<name>.";
        let start = self.pos;
        match self.peek() {
            None => return self.fail("Missing property key."),
            Some(b':') => return Ok(None),
            Some(b'b' | b'i' | b'r' | b's') => self.pos += 1,
            Some(_) => return self.fail(BAD),
        }
        if !self.character(b'_') || !self.author_name() {
            return self.fail(BAD);
        }
        text(&self.data[start..self.pos]).map(Some)
    }

    fn property_keys(&mut self) -> Result<Vec<String>> {
        let mut keys = Vec::new();
        while let Some(key) = self.property_key()? {
            keys.push(key);
            self.whitespace()?;
        }
        for _ in 0..3 {
            if !self.character(b':') {
                return self.fail("Bad ':::' token.");
            }
        }
        Ok(keys)
    }

    /// The next outer block, or `None` at the end of the text.
    fn outer_block(&mut self) -> Result<Option<Block>> {
        self.whitespace()?;
        let start = self.pos;
        match self.peek() {
            None => return Ok(None),
            Some(b'{') => {}
            Some(b'f' | b'p') => {
                self.pos += 1;
                if !self.character(b'_') || !self.author_name() {
                    return self
                        .fail("Bad format for outer block name; must be (f|p)_<author>_<name>.");
                }
            }
            Some(_) => {
                return self
                    .fail("Bad format for outer block name; must be (f|p)_<author>_<name>.");
            }
        }
        let name = text(&self.data[start..self.pos])?;
        self.whitespace()?;
        if !self.character(b'{') {
            return self.fail("Missing '{' for outer block.");
        }
        self.block_body(name, 0).map(Some)
    }

    fn block_body(&mut self, name: String, depth: usize) -> Result<Block> {
        if depth > MAX_DEPTH {
            return self.fail("Blocks nested too deep.");
        }
        let mut block = Block {
            name,
            properties: BTreeMap::new(),
            indexed: BTreeMap::new(),
        };
        self.whitespace()?;
        for key in self.property_keys()? {
            self.whitespace()?;
            let value = match key.as_bytes()[0] {
                b'r' => Value::Real(self.real()?),
                b's' => Value::Str(self.string()?),
                b'i' => Value::Int(self.int()?),
                _ => Value::Bool(self.bool()?),
            };
            block.properties.insert(key, value);
        }
        // As in maeparser, a block after an indexed one is read as indexed
        // too, with the same number of rows, whether or not it has "[n]".
        let mut rows = -1;
        loop {
            self.whitespace()?;
            match self.peek() {
                None => return self.fail("Missing '}' for block."),
                Some(b'}') => break,
                Some(_) => {}
            }
            let start = self.pos;
            if !self.author_name() {
                return self.fail("Bad format for block name; must be <author>_<name>.");
            }
            let name = text(&self.data[start..self.pos])?;
            self.whitespace()?;
            if self.character(b'[') {
                self.whitespace()?;
                rows = self.int()?;
                self.whitespace()?;
                if !self.character(b']') {
                    return self.fail("Bad block index; missing ']'.");
                }
                self.whitespace()?;
            }
            if !self.character(b'{') {
                return self.fail("Missing '{' for block.");
            }
            match usize::try_from(rows) {
                Ok(rows) => {
                    let indexed = self.indexed_block(rows)?;
                    block.indexed.insert(name, indexed);
                }
                Err(_) => {
                    self.block_body(name, depth + 1)?;
                }
            }
        }
        self.pos += 1;
        Ok(block)
    }

    fn indexed_block(&mut self, rows: usize) -> Result<Indexed> {
        self.whitespace()?;
        let keys = self.property_keys()?;
        let mut tokens = Vec::new();
        for _ in 0..rows {
            for _ in 0..=keys.len() {
                self.whitespace()?;
                let start = self.pos;
                match self.peek() {
                    None => return self.fail("Unexpected EOF in indexed block values."),
                    Some(b'"') => loop {
                        self.pos += 1;
                        match self.peek() {
                            Some(b'"') if self.data[self.pos - 1] != b'\\' => break,
                            Some(_) => {}
                            None => return self.fail("Unterminated quoted string at EOF."),
                        }
                    },
                    Some(_) => {
                        self.word();
                        tokens.push(start..self.pos);
                        continue;
                    }
                }
                self.pos += 1;
                tokens.push(start..self.pos);
            }
        }
        self.whitespace()?;
        if !(0..3).all(|_| self.character(b':')) {
            return self.fail("Bad ':::' token.");
        }
        self.whitespace()?;
        if !self.character(b'}') {
            return self.fail("Missing closing '}' for indexed block.");
        }
        Ok(Indexed { keys, tokens })
    }
}

/// Drops each backslash and keeps the character after it.
fn unescape(bytes: &[u8]) -> Result<String> {
    let mut out = Vec::with_capacity(bytes.len());
    let mut i = 0;
    while i < bytes.len() {
        if bytes[i] == b'\\' {
            i += 1;
        }
        if let Some(&c) = bytes.get(i) {
            out.push(c);
        }
        i += 1;
    }
    text(&out)
}

/// An indexed block's columns by type, each value `None` where the file has
/// `<>`. maeparser's `IndexedBlockBuffer::getIndexedBlock`.
#[derive(Default)]
struct Columns {
    rows: usize,
    bools: BTreeMap<String, Vec<Option<bool>>>,
    ints: BTreeMap<String, Vec<Option<i32>>>,
    reals: BTreeMap<String, Vec<Option<f64>>>,
    strings: BTreeMap<String, Vec<Option<String>>>,
}

fn column<T>(
    data: &[u8],
    indexed: &Indexed,
    index: usize,
    parse: impl Fn(&[u8]) -> Result<T>,
) -> Result<Vec<Option<T>>> {
    indexed
        .tokens
        .iter()
        .skip(index + 1)
        .step_by(indexed.keys.len() + 1)
        .map(|token| {
            let token = &data[token.clone()];
            if token.starts_with(b"<>") {
                Ok(None)
            } else {
                parse(token).map(Some)
            }
        })
        .collect()
}

fn columns(data: &[u8], indexed: &Indexed) -> Result<Columns> {
    let mut columns = Columns {
        rows: indexed.tokens.len() / (indexed.keys.len() + 1),
        ..Default::default()
    };
    for (index, key) in indexed.keys.iter().enumerate() {
        let key = key.clone();
        match key.as_bytes()[0] {
            b'b' => {
                let values = column(data, indexed, index, |token| match token[0] {
                    b'1' => Ok(true),
                    b'0' => Ok(false),
                    _ => runtime("Bogus bool."),
                })?;
                columns.bools.insert(key, values);
            }
            b'i' => {
                let values = column(data, indexed, index, |token| {
                    let mut value = 0_i64;
                    let mut negative = false;
                    for &c in token {
                        match c {
                            b'0'..=b'9' => {
                                // maeparser's long overflows here.
                                value = value
                                    .checked_mul(10)
                                    .and_then(|v| v.checked_add(i64::from(c - b'0')))
                                    .ok_or(())
                                    .or_else(|()| runtime("Integer out of range."))?;
                            }
                            b'-' if !negative && value == 0 => negative = true,
                            b'-' => return runtime("Unexpected '-' in integer."),
                            _ => return runtime("Unexpected character in integer."),
                        }
                    }
                    // maeparser stores the long in an int.
                    Ok((if negative { -value } else { value }) as i32)
                })?;
                columns.ints.insert(key, values);
            }
            b'r' => {
                let values = column(data, indexed, index, |token| {
                    match std::str::from_utf8(token).ok().and_then(|s| s.parse().ok()) {
                        Some(value) => Ok(value),
                        None => runtime("Bad floating point representation."),
                    }
                })?;
                columns.reals.insert(key, values);
            }
            _ => {
                let values = column(data, indexed, index, |token| {
                    if token[0] == b'"' {
                        unescape(&token[1..token.len() - 1])
                    } else {
                        text(token)
                    }
                })?;
                columns.strings.insert(key, values);
            }
        }
    }
    Ok(columns)
}

fn required<'c, T>(
    map: &'c BTreeMap<String, Vec<Option<T>>>,
    key: &str,
) -> Result<&'c [Option<T>]> {
    match map.get(key) {
        Some(values) => Ok(values),
        None => runtime(format!("Key not found: {key}")),
    }
}

fn defined<T: Copy>(values: &[Option<T>], row: usize) -> Result<T> {
    match values[row] {
        Some(value) => Ok(value),
        None => runtime("Indexed property value undefined."),
    }
}

/// RDKit's name for a Maestro property: without its type and an `rdk` or
/// `rdkit` author.
fn strip_prefix(name: &str) -> &str {
    if name.starts_with(['b', 'i', 'r', 's']) {
        if name[1..].starts_with("_rdk_") {
            return &name[6..];
        } else if name[1..].starts_with("_rdkit_") {
            return &name[8..];
        }
    }
    name
}

/// RDKit's `FileParserUtils::toInt`, less one: an atom's index from its
/// number.
fn index(token: &str) -> Result<i64> {
    if !token
        .bytes()
        .all(|c| c.is_ascii_digit() || c == b'+' || c == b'-')
    {
        return runtime("bad lexical cast: source type value could not be interpreted as target");
    }
    let digits = token
        .bytes()
        .skip(usize::from(token.starts_with('-')))
        .take_while(u8::is_ascii_digit)
        .count();
    let end = digits + usize::from(token.starts_with('-'));
    // toInt gives 0 for text that is not a number or does not fit an int.
    let value: i32 = if digits == 0 {
        0
    } else {
        token[..end].parse().unwrap_or(0)
    };
    Ok(i64::from(value) - 1)
}

fn atom_index(mol: &Mol, index: i64) -> Result<u32> {
    match u32::try_from(index) {
        Ok(index) if index < mol.get_num_atoms() => Ok(index),
        _ => Err(Error::Runtime {
            message: format!("atom number {} is not in the structure", index + 1),
        }),
    }
}

/// `s_st_Chirality_1` is `<atom>_<R|S|ANR|ANS|?>_<neighbors...>`. RDKit warns
/// about a label it cannot use and goes on; so does this, without the
/// warning.
fn chirality_label(mol: &mut Mol, label: &str) -> Result<()> {
    let mut tokens = label.split('_').filter(|t| !t.is_empty());
    // RDKit reads both fields without checking that the label has them.
    let short = || {
        runtime(format!(
            "chirality label '{label}' has fewer than two fields"
        ))
    };
    let Some(center) = tokens.next() else {
        return short();
    };
    let Ok(center) = atom_index(mol, index(center)?) else {
        return Ok(());
    };
    let Some(direction) = tokens.next() else {
        return short();
    };
    let mut swaps = match direction.as_bytes()[direction.len() - 1] {
        b'R' => 0,
        b'S' => 1,
        _ => return Ok(()),
    };
    let mut probe = Vec::new();
    for token in tokens {
        let neighbor = atom_index(mol, index(token)?)?;
        match mol.get_bond_between_atoms(center, neighbor)? {
            Some(bond) => probe.push(bond.get_idx()),
            None => return Ok(()),
        }
    }
    let atom = mol.get_atom_with_idx(center)?;
    let mut bonds: Vec<u32> = atom.get_bonds().iter().map(|bond| bond.get_idx()).collect();
    if probe.len() != bonds.len() {
        return Ok(());
    }
    // Atom::getPerturbationOrder: the swaps that turn one order into the
    // other. RDKit reads past its list for a neighbor named twice.
    for i in 0..probe.len() {
        if bonds[i] != probe[i] {
            let Some(j) = (i..bonds.len()).find(|&j| bonds[j] == probe[i]) else {
                return runtime(format!("chirality label '{label}' names a neighbor twice"));
            };
            bonds.swap(i, j);
            swaps += 1;
        }
    }
    mol.get_atom_with_idx_mut(center)?
        .set_chiral_tag(if swaps % 2 == 0 {
            ChiralType::ChiTetrahedralCw
        } else {
            ChiralType::ChiTetrahedralCcw
        });
    Ok(())
}

/// `s_st_EZ_1` is `<atom>_<atom>_<atom>_<atom>_<E|Z>`.
fn stereo_bond_label(mol: &mut Mol, label: &str) -> Result<()> {
    let mut stereo = None;
    let mut atoms = Vec::new();
    for token in label.split('_').filter(|t| !t.is_empty()) {
        match token {
            "E" => stereo = Some(BondStereo::Stereotrans),
            "Z" => stereo = Some(BondStereo::Stereocis),
            _ => atoms.push(index(token)?),
        }
    }
    let Some(stereo) = stereo else {
        return runtime("bad prop value");
    };
    if atoms.len() != 4 {
        return Ok(());
    }
    let (begin, end) = (atom_index(mol, atoms[1])?, atom_index(mol, atoms[2])?);
    let bond = match mol.get_bond_between_atoms(begin, end)? {
        Some(bond) if bond.get_bond_type() == BondType::Double => bond.get_idx(),
        _ => return runtime("bad stereo bond"),
    };
    let (first, last) = (atom_index(mol, atoms[0])?, atom_index(mol, atoms[3])?);
    let mut bond = mol.get_bond_with_idx_mut(bond)?;
    bond.set_stereo_atoms(first, last)?;
    bond.set_stereo(stereo);
    Ok(())
}

const PDB_ATOM_NAME: &str = "s_m_pdb_atom_name";
const PDB_RESIDUE_NAME: &str = "s_m_pdb_residue_name";
const PDB_CHAIN_NAME: &str = "s_m_chain_name";
const PDB_INSERTION_CODE: &str = "s_m_insertion_code";
const PDB_RESIDUE_NUMBER: &str = "i_m_residue_number";
const PDB_OCCUPANCY: &str = "r_m_pdb_occupancy";
const PDB_TFACTOR: &str = "r_m_pdb_tfactor";

fn at<T: Clone>(map: &BTreeMap<String, Vec<Option<T>>>, key: &str, row: usize) -> Option<T> {
    map.get(key).and_then(|values| values[row].clone())
}

/// `MaeMolSupplier.cpp`'s `addAtoms`. Returns the atoms to remove once the
/// molecule is built: those with the atomic numbers Maestro reserves.
fn add_atoms(mol: &mut RWMol, columns: &Columns) -> Result<Vec<u32>> {
    let atomic_numbers = required(&columns.ints, "i_m_atomic_number")?;
    let xs = required(&columns.reals, "r_m_x_coord")?;
    let ys = required(&columns.reals, "r_m_y_coord")?;
    let zs = required(&columns.reals, "r_m_z_coord")?;
    let Ok(rows) = u32::try_from(columns.rows) else {
        return runtime("too many atoms");
    };
    let mut conf = Conformer::new(rows);
    let mut remove = Vec::new();
    let mut is_3d = false;
    for row in 0..columns.rows {
        let (atomic_number, removed) = match defined(atomic_numbers, row)? {
            0 | -1 | -3 => (0, true),
            -2 => (0, false),
            n @ 1..=118 => (n as u32, false),
            // RDKit keeps the number's low bits.
            n => return runtime(format!("atomic number {n} is not an element's")),
        };
        let mut atom = Atom::from_num(atomic_number);
        let z = defined(zs, row)?;
        let position = Point3D::new(defined(xs, row)?, defined(ys, row)?, z);
        if removed {
            remove.push(row as u32);
        } else {
            if let Some(name) = at(&columns.strings, PDB_ATOM_NAME, row) {
                let mut info = AtomPDBResidueInfo::new(&name);
                if let Some(value) = at(&columns.strings, PDB_RESIDUE_NAME, row) {
                    info.set_residue_name(&value);
                }
                if let Some(value) = at(&columns.strings, PDB_CHAIN_NAME, row) {
                    info.set_chain_id(&value);
                }
                if let Some(value) = at(&columns.strings, PDB_INSERTION_CODE, row) {
                    info.set_insertion_code(&value);
                }
                if let Some(value) = at(&columns.ints, PDB_RESIDUE_NUMBER, row) {
                    info.set_residue_number(value);
                }
                if let Some(value) = at(&columns.reals, PDB_OCCUPANCY, row) {
                    info.set_occupancy(value);
                }
                if let Some(value) = at(&columns.reals, PDB_TFACTOR, row) {
                    info.set_temp_factor(value);
                }
                atom.set_pdb_residue_info(&info);
            }
            for (key, values) in &columns.strings {
                let pdb = [
                    PDB_ATOM_NAME,
                    PDB_RESIDUE_NAME,
                    PDB_CHAIN_NAME,
                    PDB_INSERTION_CODE,
                ];
                if let (false, Some(value)) = (pdb.contains(&key.as_str()), &values[row]) {
                    atom.set_prop(strip_prefix(key), value);
                }
            }
            for (key, values) in &columns.reals {
                let skipped = [
                    "r_m_x_coord",
                    "r_m_y_coord",
                    "r_m_z_coord",
                    PDB_OCCUPANCY,
                    PDB_TFACTOR,
                ];
                if let (false, Some(value)) = (skipped.contains(&key.as_str()), values[row]) {
                    atom.set_double_prop(strip_prefix(key), value);
                }
            }
            for (key, values) in &columns.ints {
                let Some(value) = values[row] else {
                    continue;
                };
                match key.as_str() {
                    "i_m_atomic_number" | PDB_RESIDUE_NUMBER => {}
                    "i_m_formal_charge" => atom.set_formal_charge(value),
                    "i_sd__MolFileRLabel" => atom.set_int_prop("_MolFileRLabel", value),
                    _ => atom.set_int_prop(strip_prefix(key), value),
                }
            }
            for (key, values) in &columns.bools {
                if let Some(value) = values[row] {
                    atom.set_bool_prop(strip_prefix(key), value);
                }
            }
            is_3d |= z.abs() > 1.0e-4;
        }
        mol.add_atom(&atom);
        conf.set_atom_position(row as u32, position)?;
    }
    conf.set_3d(is_3d);
    mol.add_conformer_with_assign_id(&conf, false)?;
    Ok(remove)
}

/// `MaeMolSupplier.cpp`'s `addBonds`.
fn add_bonds(mol: &mut RWMol, columns: &Columns) -> Result<()> {
    let from = required(&columns.ints, "i_m_from")?;
    let to = required(&columns.ints, "i_m_to")?;
    let orders = required(&columns.ints, "i_m_order")?;
    for row in 0..columns.rows {
        let begin = i64::from(defined(from, row)?) - 1;
        let end = i64::from(defined(to, row)?) - 1;
        let order = match defined(orders, row)? {
            0 => BondType::Zero,
            1 => BondType::Single,
            2 => BondType::Double,
            3 => BondType::Triple,
            4 => BondType::Quadruple,
            17 => BondType::Dative,
            // RDKit reads past its table of orders.
            order => return runtime(format!("bond order {order} is not one Maestro has")),
        };
        let (begin, end) = (atom_index(mol, begin)?, atom_index(mol, end)?);
        // Maestro files list some bonds twice; the first one counts.
        if mol.get_bond_between_atoms(begin, end)?.is_none() {
            mol.add_bond_with_order(begin, end, order)?;
        }
    }
    Ok(())
}

/// `MaeMolSupplier.cpp`'s `set_mol_properties`.
fn set_mol_properties(mol: &mut Mol, block: &Block) -> Result<()> {
    const IGNORED: [&str; 2] = ["i_m_ct_enhanced_stereo_status", "i_m_ct_stereo_status"];
    let properties = || {
        block
            .properties
            .iter()
            .filter(|(key, _)| !IGNORED.contains(&key.as_str()))
    };
    for (key, value) in properties() {
        let Value::Str(value) = value else {
            continue;
        };
        if key == "s_m_title" {
            mol.set_prop("_Name", value);
        } else if key.starts_with("s_st_Chirality_") || key.starts_with("s_st_AtomNumChirality_") {
            chirality_label(mol, value)?;
        } else if key.starts_with("s_st_EZ_") {
            stereo_bond_label(mol, value)?;
        } else {
            mol.set_prop(strip_prefix(key), value);
        }
    }
    for (key, value) in properties() {
        if let Value::Real(value) = value {
            mol.set_double_prop(strip_prefix(key), *value);
        }
    }
    for (key, value) in properties() {
        if let Value::Int(value) = value {
            mol.set_int_prop(strip_prefix(key), *value);
        }
    }
    for (key, value) in properties() {
        if let Value::Bool(value) = value {
            mol.set_bool_prop(strip_prefix(key), *value);
        }
    }
    Ok(())
}

/// `MaeMolSupplier.cpp`'s `build_mol`.
fn build_mol(data: &[u8], block: &Block, params: &MaeMolSupplierParams) -> Result<Mol> {
    let mut mol = RWMol::default();
    let Some(atoms) = block.indexed.get("m_atom") else {
        return runtime("Indexed block not found: m_atom");
    };
    let remove = add_atoms(&mut mol, &columns(data, atoms)?)?;
    if let Some(bonds) = block.indexed.get("m_bond") {
        add_bonds(&mut mol, &columns(data, bonds)?)?;
    }
    set_mol_properties(&mut mol, block)?;
    let mut mol = Mol::from(mol);
    if params.sanitize && params.remove_hs {
        let cleanup = SanitizeMolParams {
            sanitize_ops: SanitizeFlags::SANITIZE_CLEANUP,
            ..Default::default()
        };
        sanitize_mol_with_params(&mut mol, &cleanup)?;
        detect_bond_stereochemistry_with_conf_id(&mut mol, -1)?;
        mol = remove_hs(&mol)?;
    } else {
        if params.sanitize {
            sanitize_mol(&mut mol)?;
        } else {
            mol.update_property_cache_with_strict(false)?;
        }
        detect_bond_stereochemistry_with_conf_id(&mut mol, 0)?;
    }
    if mol.get_conformer()?.is_3d() {
        let keep = AssignAtomChiralTagsFromStructureParams {
            conf_id: -1,
            replace_existing_tags: false,
        };
        assign_atom_chiral_tags_from_structure_with_params(&mut mol, &keep)?;
    }
    assign_stereochemistry(&mut mol)?;
    if !remove.is_empty() {
        let mut editable = RWMol::from(mol);
        editable.begin_batch_edit()?;
        for index in remove {
            editable.remove_atom(index)?;
        }
        editable.commit_batch_edit()?;
        mol = Mol::from(editable);
    }
    Ok(mol)
}

/// Parameters for [`MaeMolSupplier`]'s constructors and `set_data`, with
/// Python's defaults (A2).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct MaeMolSupplierParams {
    /// Sanitizes each molecule.
    pub sanitize: bool,
    /// Removes each molecule's hydrogens; only with `sanitize`.
    pub remove_hs: bool,
}

impl Default for MaeMolSupplierParams {
    fn default() -> MaeMolSupplierParams {
        MaeMolSupplierParams {
            sanitize: true,
            remove_hs: true,
        }
    }
}

/// Supplies the molecules of a Maestro file: its `f_m_ct` blocks. Mirrors
/// `rdmolfiles.MaeMolSupplier`.
///
/// A structure that cannot be built is `Error::Runtime`, and reading goes on
/// with the next. Text that cannot be parsed is `Error::Runtime` from then
/// on, as in Python.
///
/// ```no_run
/// use rdkit_cxx::chem::rdmolfiles::MaeMolSupplier;
///
/// let mut supplier = MaeMolSupplier::new("ligands.mae")?;
/// for mol in supplier.mols() {
///     println!("{}", mol?.get_num_atoms());
/// }
/// # Ok::<(), rdkit_cxx::Error>(())
/// ```
#[derive(Default)]
pub struct MaeMolSupplier {
    data: Vec<u8>,
    params: MaeMolSupplierParams,
    /// Where the parser is: after `next`.
    pos: usize,
    line: usize,
    next: Option<Block>,
    /// The parser's error, which every later read returns.
    failed: Option<String>,
    position: u32,
    length: u32,
}

impl MaeMolSupplier {
    /// Mirrors `MaeMolSupplier(filename)`. A file that cannot be read is
    /// `Error::Os`.
    pub fn new<P: AsRef<Path>>(file_name: P) -> Result<MaeMolSupplier> {
        MaeMolSupplier::new_with_params(file_name, &MaeMolSupplierParams::default())
    }

    /// Mirrors `MaeMolSupplier(filename, sanitize, removeHs)`.
    pub fn new_with_params<P: AsRef<Path>>(
        file_name: P,
        params: &MaeMolSupplierParams,
    ) -> Result<MaeMolSupplier> {
        let data = std::fs::read(&file_name).map_err(|err| Error::Os {
            message: format!("Bad input file {}: {err}", file_name.as_ref().display()),
        })?;
        MaeMolSupplier::from_bytes(data, params)
    }

    /// Mirrors `MaeMolSupplier(fileobj)`, reading `fileobj` to its end, so a
    /// reader that decompresses reads a `.maegz` file.
    pub fn from_fileobj<R: Read>(fileobj: R) -> Result<MaeMolSupplier> {
        MaeMolSupplier::from_fileobj_with_params(fileobj, &MaeMolSupplierParams::default())
    }

    /// Mirrors `MaeMolSupplier(fileobj, sanitize, removeHs)`.
    pub fn from_fileobj_with_params<R: Read>(
        mut fileobj: R,
        params: &MaeMolSupplierParams,
    ) -> Result<MaeMolSupplier> {
        let mut data = Vec::new();
        fileobj.read_to_end(&mut data).map_err(|err| Error::Os {
            message: format!("the Maestro input could not be read: {err}"),
        })?;
        MaeMolSupplier::from_bytes(data, params)
    }

    fn from_bytes(data: Vec<u8>, params: &MaeMolSupplierParams) -> Result<MaeMolSupplier> {
        let mut supplier = MaeMolSupplier {
            data,
            params: params.clone(),
            ..Default::default()
        };
        supplier.init()?;
        Ok(supplier)
    }

    /// Reads from `data` instead. Mirrors `MaeMolSupplier.SetData(data)`.
    pub fn set_data(&mut self, data: &str) -> Result<()> {
        self.set_data_with_params(data, &MaeMolSupplierParams::default())
    }

    /// Mirrors `MaeMolSupplier.SetData(data, sanitize, removeHs)`.
    pub fn set_data_with_params(
        &mut self,
        data: &str,
        params: &MaeMolSupplierParams,
    ) -> Result<()> {
        *self = MaeMolSupplier::from_bytes(data.as_bytes().to_vec(), params)?;
        Ok(())
    }

    /// The next `f_m_ct` block after the parser's place.
    fn read_block(&mut self) -> Result<Option<Block>> {
        let mut parser = Parser {
            data: &self.data,
            pos: self.pos,
            line: self.line,
        };
        let block = loop {
            match parser.outer_block() {
                Ok(Some(block)) if block.name != "f_m_ct" => {}
                block => break block,
            }
        };
        (self.pos, self.line) = (parser.pos, parser.line);
        block
    }

    fn init(&mut self) -> Result<()> {
        (self.pos, self.line, self.position) = (0, 1, 0);
        self.failed = None;
        self.next = self.read_block()?;
        Ok(())
    }

    fn advance(&mut self) {
        match self.read_block() {
            Ok(block) => self.next = block,
            // RDKit keeps the block it has, so it is never at the end.
            Err(err) => self.failed = Some(err.to_string()),
        }
        self.position += 1;
    }

    fn read(&mut self) -> Result<Mol> {
        if let Some(message) = &self.failed {
            return runtime(message.clone());
        }
        let Some(block) = &self.next else {
            return runtime("All structures read from Maestro file");
        };
        let mol = build_mol(&self.data, block, &self.params);
        self.advance();
        mol.map_err(|err| Error::Runtime {
            message: err.to_string(),
        })
    }

    /// Whether every structure has been read. Mirrors
    /// `MaeMolSupplier.atEnd`.
    pub fn at_end(&mut self) -> bool {
        if self.next.is_none() {
            self.length = self.position;
        }
        self.next.is_none()
    }

    /// Returns to the first structure. Mirrors `MaeMolSupplier.reset`.
    pub fn reset(&mut self) -> Result<()> {
        self.init()
    }

    /// The number of structures. Text that cannot be parsed is
    /// `Error::Runtime`, where Python can loop forever. Mirrors
    /// `len(MaeMolSupplier)`.
    pub fn len(&mut self) -> Result<u32> {
        if self.length == 0 && !self.at_end() {
            let mut parser = Parser {
                data: &self.data,
                pos: 0,
                line: 1,
            };
            let mut length = 0;
            while let Some(block) = parser.outer_block()? {
                length += u32::from(block.name == "f_m_ct");
            }
            self.length = length;
        }
        Ok(self.length)
    }

    /// Whether the file has no structures.
    pub fn is_empty(&mut self) -> Result<bool> {
        Ok(self.len()? == 0)
    }

    /// Structure `idx`; reading continues after it. `Error::Index` past the
    /// last one. A structure that cannot be built is `Error::Runtime`, where
    /// Python returns `None`. Mirrors `MaeMolSupplier[idx]`.
    pub fn get(&mut self, idx: u32) -> Result<Mol> {
        if idx < self.position {
            self.reset()?;
        }
        while idx > self.position && self.next.is_some() && self.failed.is_none() {
            self.advance();
        }
        if self.at_end() {
            return Err(Error::Index {
                index: i64::from(idx),
                len: self.length as usize,
            });
        }
        self.read()
    }

    /// The structures from the current one on. Mirrors
    /// `iter(MaeMolSupplier)`, which does not return to the first.
    pub fn mols(&mut self) -> MaeMols<'_> {
        MaeMols { suppl: self }
    }
}

impl std::fmt::Debug for MaeMolSupplier {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("MaeMolSupplier")
            .field("position", &self.position)
            .finish_non_exhaustive()
    }
}

/// The structures of a [`MaeMolSupplier`], from [`MaeMolSupplier::mols`].
#[derive(Debug)]
pub struct MaeMols<'s> {
    suppl: &'s mut MaeMolSupplier,
}

/// The next molecule. Mirrors `next(MaeMolSupplier)`. After text that cannot
/// be parsed, the error comes once and the iterator ends, where Python
/// raises it on every call.
impl Iterator for MaeMols<'_> {
    type Item = Result<Mol>;

    fn next(&mut self) -> Option<Result<Mol>> {
        if self.suppl.at_end() {
            return None;
        }
        let failed = self.suppl.failed.is_some();
        let mol = self.suppl.read();
        if failed {
            self.suppl.next = None;
        }
        Some(mol)
    }
}
