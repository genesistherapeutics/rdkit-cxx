# Changelog

## Unreleased

### Changes

- The crate builds with RDKit 2026.09.3 as well as 2026.09.1
  (`wrapper/vendor/2026.09.3/`), and `environment.yml` pins 2026.09.3. The
  tests, the ports of Python modules, and their defaults now follow
  2026.09.3. With 2026.09.1 the crate still builds, and 14 of its tests
  fail: they expect what RDKit 2026.09.3 gives. RDKit 2026.09.2 is not
  accepted. What RDKit added in these releases (the enumerator's
  `useRingSystemFilter` and the rest) waits for the next series
  (CONVENTIONS.md A7).
- With RDKit 2026.09.3 the bindings give what RDKit now gives:
  - `Bond::get_bond_type_as_double` is 0.0 for a bond type without an
    order, which was `Error::Runtime`.
  - `RingInfo::num_relevant_cycles` is 0 without the ring families, which
    was `Error::Runtime`. Rings come in another order for some molecules:
    `torsion_fingerprints` lists a test ligand's ring torsions in another
    order, and Pharm3D's downsampled bounds matrices are smaller for two of
    the CDK2 test molecules.
  - `StereoEnumerationOptions::default()` has `max_isomers` 16384 and
    `random_seed` 0xC0FFEE, and `StereoisomerEnumerator` leaves out isomers
    whose ring systems cannot exist in 3D, seeds its embedding, and with
    `try_embedding` embeds a molecule without stereo elements too.
  - MHFP shinglings come from a canonically renumbered molecule, and the
    double cubic lattice volume and the Gaussian shape overlays return
    other values for some inputs.
  - `from_base64` of a bit vector is `Error::Value` for text that is not
    padded. The wrapper now checks the text as the generalized substructure
    reader does and passes it unchanged; the padding it appended to keep
    2026.09.1's decoder inside its buffer is text 2026.09.3 refuses.
- Ports changed as their Python modules did in RDKit 2026.09.2 and
  2026.09.3, under either release:
  - `rd_mhfp_fingerprint::EncodeParams::default()` no longer kekulizes.
  - `fold_to_target_density` folds while the density is below the target,
    where Python's condition used to be the reverse.
  - `calc_enrichment` counts the actives among the first
    `max(1, ceil(fraction * n))` samples for each fraction, in any order of
    the fractions; it walked ascending fractions and gave no value for one
    that reached the last sample.
  - The similarity maps' count weights take an atom once for each
    occurrence of a bit; an atom a cyclic torsion visits twice counted
    twice.
  - `sps`, the four EState index extremes, and `balaban_j` are 0.0 for a
    molecule without (heavy) atoms, which were `Error::Value`, so
    `calc_mol_descriptors` has values there.
  - `qed` adds its terms in the order of RDKit's `calcQED`, and `ipc` and
    `avg_ipc` call RDKit's `calcIpc` where the release has it (2026.09.3);
    both move by a few last bits.
  - `Data/BaseFeatures.fdef`, which `pharm_2d` embeds, is 2026.09.3's.
  - `graphs::characteristic_polynomial` is not changed: it is still the Le
    Verrier recursion, which Python 2026.09.3 replaced with an expansion
    from NumPy's eigenvalues because the recursion has no significant
    digits left beyond roughly 80 atoms. Below that the two agree to
    rounding.

### Fixes

- `rd_determine_bonds`: the Hückel option (`use_hueckel`) of
  `determine_connectivity_with_params` and `determine_bonds_with_params` no
  longer runs RDKit's `EHTTools::runMol`, whose YAeHMOP driver read outside
  the orbital energies for any molecule with one or two electrons or with
  every orbital full (H2 already) and used its temporary files after closing
  them; the checks in front of it could not exclude either. The wrapper takes
  the reduced overlap populations from `rd_eht_tools::run_mol` and bonds the
  atoms RDKit's `connectivityHueckel` bonds. The bonds, bond orders, and
  charges equal Python's for the 29 reference cases
  (`tests/data/hueckel_expected.py`), and the option now has `run_mol`'s
  limits: it is `Error::Value`, with the molecule left as it was, for the
  elements `run_mol` refuses, and it reads YAeHMOP's built-in parameters, so
  it works without `RDBASE` and ignores `BIND_PARM_FILE`.
- `rd_chem_reactions`: `reactions_from_cdxml_block`,
  `reactions_from_cdxml_file`, their `_with_params` forms, and their
  parameter types are removed. RDKit reads CDXML through the ChemDraw SDK,
  which reads memory it has freed for malformed documents (mutated copies of
  RDKit's own CDXML test files, in `parseBond`; Python's
  `ReactionsFromCDXMLFile` does the same), besides overflowing signed
  integers and allocating without bound, and the wrapper's checks of the
  text could not exclude that. The manifest lists `ReactionsFromCDXMLBlock`
  and `ReactionsFromCDXMLFile` as not bound, with `MolsFromCDXML`.
- A CXSMILES data substance group whose fields end early, as in
  `CCO |SgD:2:pKa|`, is `Error::Parse` with RDKit's message, not
  `Error::Runtime`: RDKit refuses it with a precondition
  (`parse_data_sgroup_attr`) where other bad extensions are a parse error,
  and Python's `MolFromSmiles` and `MolFromSmarts` return `None` for both.
  This holds for `mol_from_smiles`, `mol_from_smarts`, their `_with_params`
  forms, `mol_from_png_string` and `mol_from_png_file`,
  `reaction_from_smarts`, `reaction_from_smiles`, and the PNG readers of
  reactions.

### Bindings

- `chem::rd_eht_tools`: `run_mol`, `run_mol_with_params`, and `EHTResults`,
  the extended Hückel calculations of `rdkit.Chem.rdEHTTools`, which were
  unbound because RDKit's `runMol` reads files it has closed and YAeHMOP's
  driver exits the process or reads outside its buffers (for hydrogen
  already). The wrapper calls YAeHMOP's routines for the overlap matrix, the
  Hamiltonian, and the population analyses on its own buffers, and does the
  driver's other steps itself with every index checked. Results equal
  Python's for the 80 reference molecules Python finishes
  (`tests/rd_eht_tools.rs`); molecules Python exits on are `Error::Value`,
  and so are 16 elements (gadolinium, hafnium, francium, and the actinides
  from actinium except thorium and uranium) whose parameters have an orbital
  YAeHMOP's routines cannot take. `wrapper/third_party/yaehmop` holds the three
  YAeHMOP headers the conda packages leave out.
- `chem::rdmolfiles::MaeMolSupplier`, the reader of Schrödinger Maestro
  files, which was unbound because maeparser, which RDKit reads them with,
  reads past its buffer and overflows its integers on malformed text, and
  RDKit's supplier trusts what it returns (a bond order outside its table, an
  atom number of `INT_MIN`, a chirality label without its fields). The
  supplier is a Rust port of both, with no C++ of its own: the molecules,
  properties, and errors equal Python's for RDKit's Maestro test files and
  one written for the columns they lack (`tests/mae_mol_supplier.rs`), and
  malformed text is `Error::Runtime`.

### Performance

- With RDKit 2026.09.3, substructure matches run in parallel across
  threads: `Mol`'s and
  `MolBundle`'s `has_substruct_match`, `get_substruct_match`, and
  `get_substruct_matches`, `delete_substructs`, the Crippen descriptors, and
  the counts RDKit makes from SMARTS (`calc_num_hbd`, `calc_num_hba`,
  `calc_num_heteroatoms`, `calc_num_amide_bonds`,
  `calc_num_rotatable_bonds`), so `qed` too. The build reads from RDKit's
  `ControlCHandler.h` whether its Ctrl-C handlers may be constructed at
  once: the handler's variables are atomic (rdkit/rdkit#9826, in RDKit from
  2026.09.3) or RDKit counts its handlers (rdkit/rdkit#9947, in no release
  yet). With RDKit 2026.09.1 nothing changes: its handlers race, so these
  calls still take turns. While such calls overlap, Ctrl-C may not stop the
  program (README, Known limitations).
- With RDKit 2026.09.3, `embed_multiple_confs` embeds on `num_threads` of
  RDKit's threads, as Python does, and a seeded embedding gives the same
  conformers on any number of them. It ran on the calling thread whatever
  `num_threads` asked for, and still does with RDKit 2026.09.1, whose
  embedder threads race (fixed by rdkit/rdkit#9820, #9821, and #9822).
- `chem::qed`, `chem::fragments`, and `chem::brics` parse their SMARTS
  patterns and reactions once per thread, not on every call: `qed`, the
  `fr_*` counts (85 of `calc_mol_descriptors`' 217 descriptors),
  `find_brics_bonds`, and the `brics_decompose` functions. Results are
  unchanged. The functions that return patterns (`qed::acceptors`,
  `brics::reactions`, and the rest) still return new ones.
- `calc_mol_descriptors` computes once per molecule the vectors several of
  its descriptors are entries or functions of, as Python does by caching
  them on the molecule: the BCUT2D, SlogP_VSA, SMR_VSA, PEOE_VSA, EState_VSA,
  and VSA_EState vectors, the Crippen logP and MR, the EState indices, the
  Gasteiger charges, and, with RDKit 2026.09.1, the coefficients `Ipc` and
  `AvgIpc` share. Results are unchanged, and each descriptor's own function
  still computes afresh (CONVENTIONS.md U8).
- The `brics_decompose` functions run each reaction on the fragment itself,
  as Python does, not on a copy made for every reaction. The fragments'
  SMILES are unchanged. The leaf fragments `brics_decompose_return_mols`
  returns no longer carry the atom bookmarks a reaction leaves on its
  products: RDKit clears a reactant's, as it does Python's.
- The EState `type_atoms` and `fingerprint_mol`, the SATIS types,
  `assign_patty_types` with the Sheridan BP and BT fingerprints, and the
  torsion lists of `chem::torsion_fingerprints` parse their SMARTS patterns
  once per thread, not on every call. Results are unchanged. The functions
  that return patterns (`es_patterns`, `satis::special_cases`, and the rest)
  still return new ones.
- `recap_decompose` and `enumerate_heterocycles` parse their reactions once
  per thread, not on every call, and they, `brics_build`, and
  `enumerate_library_from_reaction` run each reaction without copying
  molecules they already own, as Python does: the hierarchy's nodes, the
  enumeration's molecules, and one copy of each fragment or sidechain, not
  two for every reaction run. The products are unchanged; RDKit clears those
  reactants' atom bookmarks, as it does Python's. `enumerate_heterocycles`
  with a depth no longer copies the molecules of the last level.
  `recap::reactions` and `get_heterocycle_reactions` still return new
  reactions.
- `MolecularDescriptorCalculator::calc_descriptors` computes the vectors
  several descriptors share once per molecule, as `calc_mol_descriptors`
  does. Results are unchanged.
- `fraggle_sim` parses its patterns once per thread, and
  `get_fraggle_similarity` computes the two molecules' fingerprints and
  per-atom bits once, not for every fragmentation of the query, and each
  fragmentation's fingerprint once, not twice. Results are unchanged.
- `run_reactants`, `run_reactant`, and the ports that run reactions no
  longer copy each product on its way from RDKit: a product nothing else
  holds is moved. Products are unchanged.
- `delete_substructs`, `replace_sidechains`, `replace_core`,
  `murcko_decompose`, `combine_mols`, `fragment_on_bonds`,
  `fragment_on_brics_bonds`, and the `molzip` functions return the molecule
  RDKit makes, not a copy of it, which halves the copies `SaltRemover` makes
  for each salt it tries. Results are unchanged.
- The other functions that return a molecule RDKit has just made no longer
  copy it either. `get_mol_frags_as_mols`, `renumber_atoms`,
  `path_to_submol`, `generate_mol_extended_reduced_graph`, the isomers of
  `StereoisomerEnumerator`, and the hits a synthon search passes to its
  callback are the molecules RDKit makes. Where RDKit makes an `ROMol`, or
  returns the molecule in a shared pointer that nothing else holds, its
  atoms, bonds, conformers, and properties move into the Rust molecule:
  `split_mol_by_pdb_residues`, `split_mol_by_pdb_chain_id`,
  `replace_substructs`, `fragment_on_some_bonds`, the
  `parse_mol_query_def_file` functions, the normalizer and the canonical
  tautomer of `rd_mol_standardize` (and its `Pipeline`), the structures of
  `ResonanceMolSupplier`, `rd_mol_enumerator::enumerate`,
  `rd_mmpa::fragment_mol`, `json_to_mols`, a `MolBundle` read from a pickle,
  the query molecules of an MCS result, and `get_mol` of the substructure
  library's cached holders. `deprotect` makes one copy of the molecule where
  it made three, `canonicalize_stereo_groups` one where it made two, and the
  MHFP functions that take SMILES none. Results are unchanged.
- The `similarity_maps` Morgan fingerprint functions keep a probe's
  fingerprint and its atoms' bits while
  `get_atomic_weights_for_fingerprint` or `get_atomic_weights_for_model`
  weighs its atoms, as the RDKit and atom-pair ones do, where they computed
  both again for every atom. Results are unchanged.
- `bertz_ct` writes each distinct entry of the distance matrix once when it
  compares atoms' rows, not every entry of every row. Results are unchanged.
- `Mol::to_binary` and `ChemicalReaction::to_binary`, with or without
  property flags, build the messages of their checks only when a check
  fails and copy the pickle in one call, where they built every message and
  copied the pickle a byte at a time: a pickle of a ChEMBL molecule takes
  about a quarter less time. The pickles are unchanged.
- `ChemicalReaction::run_reactants` and its other forms copy only the
  reactants that have atom bookmarks, which RDKit clears on the molecules it
  runs, where they copied every reactant. The caller's molecules stay
  untouched and the products are unchanged.
- Drawing with FreeType measures each of RDKit's built-in fonts once per
  font size, where the check of the font measured it at every drawing; a
  font file is still measured at each. The drawings are unchanged.
- The check of mol-block and SD text before RDKit reads it takes a line
  that is not a V3000 one in one step, where it took it a byte at a time:
  `mol_from_mol_block` on ChEMBL molecules takes about 3% less time. What it
  refuses is unchanged.

## 2026.9.2

### Fixes

- Every other wrapper that can reach RDKit's symmetrized SSSR is now
  `Error::Value` for a molecule with more than `i32::MAX` relevant cycles,
  as sanitization, `get_symm_sssr`, and the depictor have been since
  2026.9.1. RDKit reserves room for them all, converting RingDecomposerLib's
  `double` count to `size_t` unchecked, which is undefined from 2^64 (a ring
  of 64 diamonds, 192 atoms). The checks cover the mol block, SD, Mol2, PDB,
  TPL, Marvin, SVG, SCSR, CDXML, InChI, SLN, sequence, rxn, and PNG readers;
  the SD, SMILES, and TDT suppliers, plain, forward, and multithreaded,
  which hold back only a record that could have more than 31 independent
  cycles until its count is known; reactions and library enumeration;
  stereo and aromaticity perception; the SMILES, SMARTS, mol block, and JSON
  writers; fingerprints, hashes, molzip, MMPA, MCS, RASCAL, R-group
  decomposition, scaffold networks, synthon spaces, substructure libraries,
  the standardizer, and the rest. A molecule with at most 31 independent
  cycles is never counted; some calls that build molecules they cannot
  predict refuse inputs past that bound (README, "Known limitations").
  Molecule pickles older than format 4.0, which RDKit gives stereochemistry
  as it reads them, are `Error::Value` wherever RDKit would read one, on its
  own or inside a reaction, bundle, query, catalog, library, PNG, or
  synthon-space pickle.
- A normalizations file (`CleanupParameters::normalizations_file`,
  `Normalizer::new`) is read once and given to RDKit as data or a stream,
  so RDKit never reopens a file the wrapper read. A cleanup normalizations
  file with no transformations is `Error::Value`: RDKit takes empty data
  to mean the file, and would open it again. `Normalizer::new` reads its
  file on every call, where RDKit kept its first reading of each file name
  for the process.
- `Normalizer::new`, `normalizer_from_data`, and `Pipeline::new` (its
  `normalizer_data`) are `Error::Value` for a transformation line without
  both a name and a reaction SMARTS. RDKit's transformation reader takes
  a line's second field without checking that it has one, reading past
  the end of its fields.

## 2026.9.1

### Changes

- The copyright holder is now Genesis Molecular AI, Inc., in `LICENSE` and
  in every source file's header. The license is still BSD-3-Clause.

### Fixes

- `RingInfo.num_relevant_cycles` is `Error::Value` for more relevant cycles
  than `u32` holds. RDKit converts RingDecomposerLib's count, a `double`, to
  `unsigned int` without a check, which is undefined out of range; Python
  returns 33 for a ring of 33 diamonds, which has 2^33 + 33.
- Sanitization (`sanitize_mol`, `mol_from_smiles` and the other SMILES
  parsers, `sanitize_rxn`, `sanitize_rxn_as_mols`, `validate_smiles`),
  `get_symm_sssr`, 2D depiction with RDKit's depictor, and the wrappers that
  symmetrize a molecule's rings themselves (drawing, abbreviations, tautomer
  scores) are `Error::Value` for a molecule with more than `i32::MAX`
  relevant cycles. RDKit's symmetrized SSSR reserves room for them all,
  converting RingDecomposerLib's `double` count to `size_t` unchecked, which
  is undefined from 2^64 (a ring of 64 diamonds, 192 atoms); Python runs out
  of memory sanitizing a ring of 33. Molecules with at most 31 independent
  cycles skip the count, so sanitization costs about 1-4% more. Other paths
  to the conversion remain; see the README's "Known limitations".
- Molecules RDKit's pickler would write but could not read back are
  refused wherever a molecule is pickled: `Error::Value`, or a panic from
  `Mol::to_binary` and `ChemicalReaction::to_binary`, which stay
  infallible since Python's `ToBinary` raises for none of them. MolPickler
  writes some counts in one byte and truncates larger ones: each query
  node's number of children, and, in a molecule of at most 255 atoms and
  255 bonds, each substance group's numbers of atoms, parent atoms, bonds,
  brackets, CStates, and attachment points, and the number of stereo
  groups. The reader then takes the rest of the list (bracket coordinates,
  say) for the pickle's next fields and parses them unchecked, which safe
  Rust reached through `CachedMolHolder`, whose getters read back the
  pickles its `add_mol` writes. In Python, 256 brackets on a substance
  group make `Chem.Mol(m.ToBinary())` fail with "ENDMOL tag not found". The
  check covers molecule, reaction, bundle, tautomer-query, and extended-query
  pickles (and extended-query JSON), the substructure library's holders and
  archives, the molecule and filter catalogs, the fragment catalog's
  generator (whose fragments are pickled with one-byte counts whatever the
  molecule's size), `EnumerateLibrary` archives, synthon-space database
  files, and PNG metadata, from the metadata functions and from Cairo
  drawers with `include_metadata`.
- V3000 mol blocks, and the SD, mol-file, and rxn readers that read them,
  are `Error::Value` for an SGroup line (or its `DEFAULT` line) that ends
  after `COMPNO=` or a bare `COMPNO` label, and for an enhanced-stereo
  collection that lists no atoms for a nonzero count (`ATOMS=(1 )`). RDKit
  reads both values with extractions that write nothing there and then
  uses the unset variable; Valgrind reports a conditional jump on an
  uninitialized value in Python. Since RDKit parses a line cut off by a
  refusal or the end of the input as a whole one, a checked stream now
  holds back a COMPNO field or an enhanced-stereo line until it has read
  past it, reading ahead without seeking, and refuses one that spans more
  than 1 MiB.
- `json_to_mols` reads an attachment point without `lvIdx` as -1, the value
  RDKit's JSON writer leaves out. RDKit's reader left the point's
  `lvIdx` uninitialized, so a molecule written by `mol_to_json` read back
  an indeterminate leaving atom.
- `mol_from_smiles_with_params`, `mol_from_smarts_with_params`, and the PNG
  metadata readers are `Error::Value`, with `strict_cxsmiles` off, for a
  CXSMILES data substance group (`SgD:`) whose field has no `:` after it or
  whose coordinates have no `)`, and for a polymer group (`Sg:`) whose type
  has no `:` after it. RDKit's CXSMILES parser stops past the end of the
  extension there, and the non-strict parse then copies the text up to
  that point, up to 2 bytes past its end. Strict parsing, the default,
  rethrows RDKit's own parse error instead and is unchanged.
- Molecules with more than 65535 properties on the molecule, a conformer,
  an atom, a bond, or a substance group are refused wherever a molecule is
  pickled, as the one-byte counts above are (a panic from
  `Mol::to_binary` and `ChemicalReaction::to_binary`). MolPickler counts
  properties in a `u16`, which wraps, and its reader then takes the
  remaining property bytes for the pickle's next fields: in Python, 65536
  properties make every read fail ("Bond index out of range"), and 65535
  user properties beside the computed ones are silently dropped. Every
  property counts, whether or not the property flags write it; substance
  groups' properties are always pickled.
- `FragCatGenerator::add_frags_from_mol` counts every stereo group of the
  molecule against the one-byte limit, not only those a fragment can hold
  whole: from RDKit 2025.09 on, a fragment keeps each stereo group that
  shares an atom with it. With 256 three-atom groups and fragments of one
  bond, RDKit wrote a catalog it could not read ("ENDMOL tag not found").
- `expand_query` is `Error::Value` for a query atom or bond that has no
  query of its own: RDKit's `QueryBond::expandQuery` dereferences the null
  query, and `QueryAtom`'s fails an invariant. No safe Rust path makes such
  an atom or bond, so this only guards a path RDKit might add.
- `SynthonSpace::build_synthon_fingerprints` clears RDKit's Ctrl-C flag
  before and after the build, and the fingerprint searches and the
  database writers are `Error::Value` for a space whose fingerprints are
  incomplete. RDKit leaves its `SIGINT` handler installed after a
  substructure match, so a Ctrl-C afterwards sets its flag with nothing to
  clear it; the build then returned before fingerprinting anything, with
  the space's fingerprint type set, and the next fingerprint search
  dereferenced the missing fingerprints (a segfault, as in Python after a
  substructure search, a SIGINT, and `BuildSynthonFingerprints`).
- `DoubleCubicLatticeVolume::get_polar_surface_area_with_params` and
  `get_polar_volume_with_params` panic, with `include_hs`, for a molecule
  with a bond between two hydrogens, instead of overflowing the stack:
  RDKit 2026.09.1 recurses through the hydrogens forever (rdkit/rdkit#9687,
  fixed after that release; Python segfaults on H2). They stay infallible,
  as Python's raise for nothing else.

## 2026.9.0

The first release. It supports RDKit 2026.09.1 from conda-forge on Linux
(x86-64 and arm64) and macOS (arm64), and builds with Rust 1.88 or newer. The
build refuses other RDKit releases: the wrapper compiles against copies of
headers RDKit does not install, whose layouts can change between patch
releases (`wrapper/vendor/`). A program built against one release stops
when it loads with another.

### Bindings

- Binds RDKit's C++ API with the coverage of its Python wrappers, as
  conda-forge builds them with Boost.Python: 3,467 of the 4,039 names they
  expose. Each of the other 572 has a reason in `inventory/manifest.toml`:
  Python protocol methods and Boost.Python's container types, 52 names left
  unbound because RDKit's code cannot be made safe from outside, and
  deprecated names.
- Module paths follow Python's in Rust spelling:
  `rdkit.Chem.rdmolfiles.MolFromSmiles` is
  `rdkit_cxx::chem::rdmolfiles::mol_from_smiles`.
- `rdkit.Chem.rdtrajectory`, which only the Boost.Python wrappers build:
  `Trajectory` and `Snapshot` are Rust values (`ForceField`'s
  `minimize_trajectory` returns these snapshots), and
  `read_amber_trajectory` and `read_gromos_trajectory` bind RDKit's readers.
  Snapshots with fewer coordinates than their trajectory's points, which
  Python reads past, are refused, as are point counts that hang RDKit's
  AMBER reader or overflow its array sizes.
- Safe Rust cannot reach undefined behavior in the wrappers. Inputs RDKit
  trusts are checked before RDKit sees them, and process-wide state RDKit
  writes without a lock is locked. Readers of molecule pickles, of the
  formats that carry them (reaction, bundle, catalog, and query pickles, and
  PNG metadata), and of Boost.Serialization archives are `unsafe fn`s whose
  contract is bytes RDKit wrote. One gap remains in RDKit itself; see the
  README's "Known limitations".

### Where the bindings differ from Python

- The reference is conda-forge's build, with Boost.Python wrappers. RDKit's
  nanobind wrappers, which no package ships yet, differ from it in places;
  the crate follows Boost.Python's.
- Boost.Python takes an empty list as `None` for some arguments (`AddHs`'
  `onlyOnAtoms`, `MolFragmentToSmiles`' and `MolFragmentToSmarts`'
  `bondsToUse`, `FragmentOnBonds`' `bondTypes`, the fingerprint
  generators' `countBounds`, `AssignCIPLabels`' atoms and bonds,
  `AlignPoints`' weights). The crate keeps `None` and an empty list apart:
  an empty list of atoms or bonds is none of them.
- `CanonicalRankAtomsInFragment`'s Python binding passes
  `includeChiralPresence` where RDKit takes `includeAtomMaps`, so Python
  ranks by atom maps only with `includeChiralPresence` and never by chiral
  presence. The crate passes each option where RDKit takes it.
- `rdGaussianShape.ShapeInput` takes the C++ constructor's defaults; Python's
  binding requires all four arguments.
- `PointND.Distance`, which Python binds to `Point3D`'s function so that it
  always raises, is not bound.

### Ports of Python-only functionality

Much of what RDKit offers only in Python is ported to Rust on top of the
bindings and computes what Python computes: 1,016 of the 2,607 names RDKit's
Python modules define. The ported modules' Python tests are ported with them,
with expected values from RDKit 2026.09.1.

- **Descriptors:** `Descriptors` (`desc_list` in Python's order,
  `calc_mol_descriptors`), `Descriptors3D`, `Crippen`, `MolSurf`,
  `GraphDescriptors`, `EState`, `Fragments`, `Lipinski`, `QED`,
  `ReducedGraphs`, `SpacialScore`, `ChemUtils.DescriptorUtilities`, and
  `ML.Descriptors.MoleculeDescriptors`. `calc_mol_descriptors` matches
  Python's 217 descriptors on a set of 40 molecules to 1e-12.
- **Fragments and enumeration:** `BRICS` (with a lazy `brics_build` in
  Python's seeded order), `Recap`, `Fraggle`, `Scaffolds.MurckoScaffold`,
  `SaltRemover`, `FunctionalGroups`, `FragmentMatcher`, `FragmentCatalog`,
  `BuildFragmentCatalog`, `EnumerateHeterocycles`, `EnumerateStereoisomers`,
  and `SimpleEnum`.
- **Fingerprints and pharmacophores:** `AtomPairs`, `MACCSkeys`,
  `TorsionFingerprints`, `Pharm2D`, `Pharm3D`, `FeatMaps`, `Features`,
  `FeatFinderCLI`, and `Subshape`.
- **Drawing:** `Draw` (images as PNG bytes, grids, reactions, files) and
  `Draw.SimilarityMaps`.
- **Molecule helpers:** the helpers of `rdkit.Chem` and `AllChem`
  (`canon_smiles`, `constrained_embed`, `enumerate_library_from_reaction`,
  and others), `RegistrationHash`, `MolKey` (except its Avalon-checker
  functions), `Randomize`, `TemplateAlign`, `SATIS`, `ChemicalFeatures`,
  `Graphs`, and `ChemUtils`' `AlignDepict`, `SDFToCSV`, and `TemplateExpand`.
- **Machine learning and data structures:** `ML.Cluster` (Butina
  clustering, cluster trees, resemblance metrics), `ML.Data`, `ML.InfoTheory`,
  `ML.Scoring`, `ML.SLT`, `DataStructs`' Python modules (`TopNContainer`,
  `VectCollection`, `BitEnsemble`, and others), `SimDivFilters`, `RDLogger`,
  `RDPaths`, and `RDRandom` (Python's Mersenne Twister, draw for draw).
- The data files the ports read (`FragmentDescriptors.csv`, `Salts.txt`,
  the functional-group hierarchies, `BaseFeatures.fdef`, and others) are
  vendored, so the defaults need no RDKit data directory.

Not ported, each with a recorded reason: Python-ecosystem glue (`PandasTools`,
`IPythonConsole`, `PyMol`, Windows COM), legacy code whose replacement is
bound (`sping`, `MolDrawing`, the MCS search in `fmcs`), deprecated code
(`Chem.Fingerprints`, `PropertyMol`, `FastSDMolSupplier`), command-line
plumbing, and Python protocol hooks.

### Where the ports differ from Python

- Arguments that only steer RDKit's descriptor caches (`force`) are not
  ported, and results are `f64`.
- Functions returning PIL images return PNG bytes, Python callables are Rust
  closures, and generators are iterators or lists.
- Some Python functions are broken in RDKit 2026.09.1; the ports implement
  what they intend:
  - Under NumPy 2 or Python 3.12: `ML.InfoTheory` `BitRank`,
    `ML.Data.Stats.StandardizeMatrix` on 2-D input,
    `ML.Cluster.Resemblance.EuclideanDistance` and `CalcMetricMatrix`,
    `ML.files.ReadDataFile`, and `RDRandom.shuffle` without `random`.
  - `ML.Data.Stats.PrincipalComponents` returns rows of LAPACK's matrix
    rather than eigenvectors; the port returns eigenvectors.
  - `SupplierFromFilename` fails on `.tdt` files.
- `AUTOCORR2D` refuses molecules with dummy atoms, for which RDKit's C++
  reads past the end of its property tables, so the descriptor calculators
  give NaN for it there.
- Where Python's results depend on the platform, as `InfoBitRanker`'s order
  of tied gains does, the tests accept any of them.
- `ML.Cluster.Clusters.Cluster` caches its points when it first gains
  children and never updates the cache, so after `AddChild`, `AddChildren`,
  or `RemoveChild` on a tree built by hand, Python's `GetPoints` can return
  stale points; the port recomputes them. Trees Murtagh's clustering builds
  agree.
- `GraphDescriptors.Ipc` and `AvgIpc` (and `Graphs.CharacteristicPolynomial`)
  lose precision above about 80 heavy atoms, in Python and Rust alike, and
  there the two differ by up to about 1%, since NumPy's BLAS sums in another
  order.
- `Quantize.FindVarMultQuantBounds` refuses NaN values, whose places in
  Python's sort decide its result.
- `Randomize.RandomizeMol` returns the empty molecule as it is, where
  Python's binding refuses its empty atom order.
