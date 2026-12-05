# YAeHMOP headers

Three headers of YAeHMOP v2025.03.2
(<https://github.com/greglandrum/yaehmop>, tag `v2025.03.2`,
`tightbind/bind.h`, `prototypes.h`, and `symmetry.h`), unmodified, under its
BSD 2-Clause license (`LICENSE`, the release's `tightbind/license.txt`).

RDKit builds this version into `libyaehmop_eht`, which `libRDKitEHTLib`
(`RDKit::EHTLib`) contains (see `External/YAeHMOP/CMakeLists.txt` in RDKit's
sources), but RDKit's packages do not install its headers.
`wrapper/src/eht.cpp` calls YAeHMOP's overlap, Hamiltonian, and population
routines directly, and needs the structures they take. RDKit builds the
library with its defaults (`real` is `double`, no netCDF), which the
structures' layout depends on, so `eht.cpp` defines nothing before including
them. The pre-commit hooks skip this directory.
