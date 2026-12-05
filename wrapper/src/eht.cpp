// Copyright (c) 2026 Genesis Molecular AI, Inc.
// All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include "rdkit-cxx/eht.h"

#include <cfloat>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <memory>
#include <mutex>
#include <string>
#include <utility>
#include <vector>

#include <GraphMol/Atom.h>
#include <GraphMol/Conformer.h>
#include <GraphMol/MolOps.h>
#include <GraphMol/PeriodicTable.h>
#include <RDGeneral/Exceptions.h>
#include <RDGeneral/RDConfig.h>

#include "rdkit-cxx/errors.h"
#include "rdkit-cxx/ffi/eht.rs.h"
#include "rdkit-cxx/mol_checks.h"
#include "rdkit-cxx/util.h"

#ifdef RDK_BUILD_YAEHMOP_SUPPORT

namespace RDKit::EHTTools {
// EHTTools.cpp defines it and locks it around runMol; EHTTools.h does not
// declare it.
extern std::mutex yaehmop_mutex;
}  // namespace RDKit::EHTTools

// Included last: bind.h defines macros with common names (real, ERROR, PI).
extern "C" {
#include <yaehmop/tightbind/bind.h>

// tightbind/eht_parms.h and tightbind/diag.c, which no header declares.
extern const char *defaultParms[];
void cchol(int *n, int *nd, double *a, int *fail);
void ctred2(int *n, int *nd, double *a, double *b, double *d, double *e,
            double *f);
}

#endif

namespace rdkit_cxx {

#ifdef RDK_BUILD_YAEHMOP_SUPPORT

// EHTTools::runMol cannot be called safely: it closes its two temporary
// FILEs and then reads them again, and YAeHMOP's run_eht, which it calls,
// exits the process for an element without parameters or an electron count
// its orbitals cannot hold, copies each atom's symbol into ten bytes, reads a
// parameter file an environment variable names into fixed buffers, reads
// before and past the orbital energies when it fills the orbitals
// (calc_occupations, calc_avg_occups), and writes past its matrices in the
// eigensolver once a value is not finite (ctql2).
//
// So this file runs the calculation itself, on its own buffers and with no
// FILE: it takes the parameters from YAeHMOP's built-in table, calls
// YAeHMOP's routines for the overlap matrix, the Hamiltonian, and the
// population analyses, whose loops index only by the orbital counts checked
// here, and repeats run_eht's steps between them (the generalized
// eigenproblem's reduction, the QL iteration, the occupations, the Fermi and
// total energies, and the net charges), each as YAeHMOP computes it but with
// every index bounded.

namespace {

// YAeHMOP computes orbitals * orbitals in int.
constexpr std::int64_t kMaxOrbitals = 46340;

// An element's parameters as fill_atomic_parms (tightbind/fileio.c) reads
// them from the built-in table, for the upper-case symbol RDKit gives the
// element: the first run of lines whose symbol starts with the same two
// characters. $RDBASE/Data/eht_parms.dat, which Python's RunMol reads, holds
// the same values. at_number stays 0 without such lines.
atom_type read_element(const std::string &symbol) {
  atom_type atom = {};
  char name[10] = "";
  char ang[2] = "";
  int at_number = 0;
  int valence = 0;
  int zetas = 0;
  int n = 0;
  double coul = 0.0;
  double exp1 = 0.0;
  double exp2 = 0.0;
  double c1 = 0.0;
  double c2 = 0.0;
  // The contraction coefficients of a double-zeta d or f shell, normalized.
  auto contract = [&](int &quantum, double &exponent, double &coulomb,
                      double &exponent2, double &coeff1, double &coeff2) {
    quantum = coul != 0.0 ? n : 0;
    exponent = exp1;
    coulomb = coul;
    coeff1 = c1;
    if (zetas == 2) {
      exponent2 = exp2;
      coeff2 = c2;
      double norm = 4.0 * (exp1 * exp2 / std::pow(exp1 + exp2, 2.0));
      norm = std::pow(norm, static_cast<double>(n) + .5);
      norm = std::sqrt(c1 * c1 + c2 * c2 + 2 * norm * c1 * c2);
      norm = 1.0 / norm;
      coeff1 *= norm;
      coeff2 *= norm;
    }
  };
  bool found = false;
  for (const char **line = defaultParms; std::strcmp(*line, "END") != 0;
       ++line) {
    std::sscanf(*line, "%9s", name);
    for (char *c = name; *c; ++c) {
      if (*c >= 'a' && *c <= 'z') {
        *c = static_cast<char>(*c + ('A' - 'a'));
      }
    }
    if (std::strncmp(symbol.c_str(), name, 2) != 0) {
      if (found) {
        break;
      }
      continue;
    }
    found = true;
    // A line short of fields leaves the rest as the line before set them,
    // as it does in fill_atomic_parms.
    std::sscanf(*line, "%9s %d %d %d %d %1s %lf %lf %lf %lf %lf", name,
                &at_number, &valence, &zetas, &n, ang, &coul, &exp1, &exp2, &c1,
                &c2);
    atom.at_number = at_number;
    atom.num_valence = valence;
    switch (ang[0]) {
      case 's':
      case 'S':
        atom.ns = coul != 0.0 ? n : 0;
        atom.exp_s = exp1;
        atom.coul_s = coul;
        break;
      case 'p':
      case 'P':
        atom.np = coul != 0.0 ? n : 0;
        atom.exp_p = exp1;
        atom.coul_p = coul;
        break;
      case 'd':
      case 'D':
        contract(atom.nd, atom.exp_d, atom.coul_d, atom.exp_d2, atom.coeff_d1,
                 atom.coeff_d2);
        break;
      case 'f':
      case 'F':
        contract(atom.nf, atom.exp_f, atom.coul_f, atom.exp_f2, atom.coeff_f1,
                 atom.coeff_f2);
        break;
    }
  }
  return atom;
}

// Whether YAeHMOP's routines can take the element's parameters.
bool usable(const atom_type &atom, int atomic_num) {
  const int quantum[4] = {atom.ns, atom.np, atom.nd, atom.nf};
  const double exponent[4] = {atom.exp_s, atom.exp_p, atom.exp_d, atom.exp_f};
  const double coulomb[4] = {atom.coul_s, atom.coul_p, atom.coul_d,
                             atom.coul_f};
  if (atom.at_number != atomic_num || atom.num_valence < 0 || !atom.ns) {
    return false;
  }
  for (int l = 0; l < 4; ++l) {
    if (!quantum[l]) {
      continue;
    }
    // calc_R_overlap and full_R_space_Hamiltonian put an atom's p, d, and f
    // orbitals 1, 4, and 9 after its first, while the atom has only as many
    // orbitals as the shells it has: a d shell without a p shell would be
    // written past them. lovlap indexes its factorial and binomial tables,
    // and mov's 30-value buffers, by the quantum numbers, which stay inside
    // for l < n <= 7. abfns converts a product of the exponents to int after
    // a test of its size that NaN passes.
    if ((l > 0 && !quantum[l - 1]) || quantum[l] <= l || quantum[l] > 7 ||
        !std::isfinite(exponent[l]) || exponent[l] <= 0.0 ||
        !std::isfinite(coulomb[l])) {
      return false;
    }
  }
  // mov uses a second exponent wherever the second coefficient is not zero.
  auto contraction = [](int n, double coeff1, double coeff2, double exponent2) {
    return !n ||
           (std::isfinite(coeff1) && std::isfinite(coeff2) &&
            (coeff2 == 0.0 || (std::isfinite(exponent2) && exponent2 > 0.0)));
  };
  return contraction(atom.nd, atom.coeff_d1, atom.coeff_d2, atom.exp_d2) &&
         contraction(atom.nf, atom.coeff_f1, atom.coeff_f2, atom.exp_f2);
}

// The parameters by atomic number; at_number is 0 for an element this file
// refuses.
const std::vector<atom_type> &element_parameters() {
  static const std::vector<atom_type> table = [] {
    std::vector<atom_type> elements(104);
    const auto *periodic = RDKit::PeriodicTable::getTable();
    for (int z = 1; z < 104; ++z) {
      std::string symbol = periodic->getElementSymbol(z);
      for (auto &c : symbol) {
        if (c >= 'a' && c <= 'z') {
          c = static_cast<char>(c + ('A' - 'a'));
        }
      }
      auto atom = read_element(symbol);
      if (usable(atom, z)) {
        elements[z] = atom;
      }
    }
    return elements;
  }();
  return table;
}

// YAeHMOP's ctql2 (tightbind/diag.c): the eigenvalues, ascending, and the
// eigenvectors of the tridiagonal matrix ctred2 leaves in d, e, and f, with
// ctred2's transform in a and b. Unlike ctql2, the search for a negligible
// off-diagonal element stops at the last one: ctql2 relies on e[n - 1] being
// zero, runs on to e[n] once a value that is not finite has reached it, and
// then writes d[n], e[n], and a column past both matrices. False when an
// eigenvalue takes more than 30 iterations.
bool tridiagonal_ql(int n, std::vector<double> &d, std::vector<double> &e,
                    std::vector<double> &f, std::vector<double> &a,
                    std::vector<double> &b) {
  const auto dim = static_cast<std::size_t>(n);
  auto at = [dim](std::vector<double> &m, int row, int col) -> double & {
    return m[static_cast<std::size_t>(row) +
             static_cast<std::size_t>(col) * dim];
  };
  const double chep = std::pow(2.0, -56.0);
  for (int k = 1; k < n; ++k) {
    double r = std::sqrt(e[k] * e[k] + f[k] * f[k]);
    if (std::fabs(r) < 1.e-50) {
      r = 0.0;
    }
    if (r != 0.0) {
      const double c = e[k] / r;
      const double s = f[k] / r;
      for (int i = 0; i < n; ++i) {
        const double p = at(a, i, k) * c - at(b, i, k) * s;
        at(b, i, k) = at(a, i, k) * s + at(b, i, k) * c;
        at(a, i, k) = p;
      }
      if (k != n - 1) {
        const double p = e[k + 1] * c - f[k + 1] * s;
        f[k + 1] = e[k + 1] * s + f[k + 1] * c;
        e[k + 1] = p;
      }
    }
    e[k - 1] = r;
  }
  e[n - 1] = 0.0;
  double bb = 0.0;
  double ff = 0.0;
  for (int l = 0; l < n; ++l) {
    double h = chep * (std::fabs(d[l]) + std::fabs(e[l]));
    if (bb < h) {
      bb = h;
    }
    int m = l;
    while (m < n - 1 && !(std::fabs(e[m]) <= bb)) {
      ++m;
    }
    if (m != l) {
      int iterations = 0;
      do {
        if (iterations++ == 30) {
          return false;
        }
        // l < m <= n - 1, so d[l + 1] exists.
        double p = (d[l + 1] - d[l]) / (2.0 * e[l]);
        double r = std::sqrt(1.0 + p * p);
        h = d[l] - e[l] / (p + (p < 0 ? -r : r));
        for (int i = l; i < n; ++i) {
          d[i] = d[i] - h;
        }
        ff = ff + h;
        p = d[m];
        double c = 1.0;
        double s = 0.0;
        for (int i = m - 1; i >= l; --i) {
          const double g = c * e[i];
          h = c * p;
          if (std::fabs(p) < std::fabs(e[i])) {
            c = p / e[i];
            r = std::sqrt(c * c + 1.0);
            e[i + 1] = s * e[i] * r;
            s = 1.0 / r;
            c = c / r;
          } else {
            c = e[i] / p;
            r = std::sqrt(c * c + 1.0);
            e[i + 1] = s * p * r;
            s = c / r;
            c = 1.0 / r;
          }
          p = c * d[i] - s * g;
          d[i + 1] = h + s * (c * g + s * d[i]);
          for (int k = 0; k < n; ++k) {
            const double hr = at(a, k, i + 1);
            const double hi = at(b, k, i + 1);
            at(a, k, i + 1) = s * at(a, k, i) + c * hr;
            at(b, k, i + 1) = s * at(b, k, i) + c * hi;
            at(a, k, i) = c * at(a, k, i) - s * hr;
            at(b, k, i) = c * at(b, k, i) - s * hi;
          }
        }
        e[l] = s * p;
        d[l] = c * p;
      } while (std::fabs(e[l]) > bb);
    }
    d[l] = d[l] + ff;
  }
  for (int i = 0; i < n; ++i) {
    int k = i;
    for (int j = i; j < n; ++j) {
      if (d[j] < d[k]) {
        k = j;
      }
    }
    if (k != i) {
      std::swap(d[i], d[k]);
      for (int j = 0; j < n; ++j) {
        std::swap(at(a, j, i), at(a, j, k));
        std::swap(at(b, j, i), at(b, j, k));
      }
    }
  }
  return true;
}

// YAeHMOP's cboris (tightbind/cboris.c), with tridiagonal_ql for ctql2: the
// eigenvalues (d) and eigenvectors of the generalized problem a x = d b x.
// On entry a is the Hamiltonian and b the overlap matrix, as YAeHMOP stores
// them; on return a holds the vectors' real parts, one vector a row, and c
// their imaginary parts. cchol and ctred2 index only by n. YAeHMOP itself
// goes on with whatever its buffers hold when cchol or ctql2 fails; this
// throws.
void solve(int n, std::vector<double> &a, std::vector<double> &b,
           std::vector<double> &c, std::vector<double> &d) {
  const auto dim = static_cast<std::size_t>(n);
  auto at = [dim](std::vector<double> &m, int row, int col) -> double & {
    return m[static_cast<std::size_t>(row) +
             static_cast<std::size_t>(col) * dim];
  };
  std::vector<double> e(dim);
  std::vector<double> f(dim);
  int failed = 0;
  cchol(&n, &n, b.data(), &failed);
  if (failed) {
    throw ValueErrorException(
        "the overlap matrix is not positive definite; atoms may be too close");
  }
  for (int i = 0; i < n; ++i) {
    at(c, i, i) = 0.0;
    for (int j = 0; j < i; ++j) {
      at(c, i, j) = at(a, j, i);
      at(c, j, i) = -at(a, j, i);
      at(a, j, i) = at(a, i, j);
    }
  }
  for (int j = 0; j < n; ++j) {
    for (int i = 0; i < n; ++i) {
      for (int k = 0; k < i; ++k) {
        at(a, i, j) =
            at(a, i, j) - at(a, k, j) * at(b, i, k) + at(c, k, j) * at(b, k, i);
        at(c, i, j) =
            at(c, i, j) - at(a, k, j) * at(b, k, i) - at(c, k, j) * at(b, i, k);
      }
      at(a, i, j) = at(a, i, j) / at(b, i, i);
      at(c, i, j) = at(c, i, j) / at(b, i, i);
    }
  }
  for (int i = 0; i < n; ++i) {
    for (int j = 0; j <= i; ++j) {
      for (int k = 0; k < j; ++k) {
        at(a, i, j) =
            at(a, i, j) - at(a, i, k) * at(b, j, k) - at(c, i, k) * at(b, k, j);
        at(c, i, j) =
            at(c, i, j) + at(a, i, k) * at(b, k, j) - at(c, i, k) * at(b, j, k);
      }
      at(a, i, j) = at(a, i, j) / at(b, j, j);
      at(c, i, j) = at(c, i, j) / at(b, j, j);
    }
  }
  for (int i = 0; i < n; ++i) {
    for (int j = i + 1; j < n; ++j) {
      at(a, i, j) = at(c, j, i);
    }
  }
  ctred2(&n, &n, a.data(), c.data(), d.data(), e.data(), f.data());
  if (!tridiagonal_ql(n, d, e, f, a, c)) {
    throw ValueErrorException("the diagonalization did not converge");
  }
  for (int j = 0; j < n; ++j) {
    for (int i = n - 1; i >= 0; --i) {
      for (int k = i + 1; k < n; ++k) {
        at(a, i, j) =
            at(a, i, j) - at(a, k, j) * at(b, k, i) - at(c, k, j) * at(b, i, k);
        at(c, i, j) =
            at(c, i, j) + at(a, k, j) * at(b, i, k) - at(c, k, j) * at(b, k, i);
      }
      at(a, i, j) = at(a, i, j) / at(b, i, i);
      at(c, i, j) = at(c, i, j) / at(b, i, i);
    }
  }
}

// The orbitals' occupations for ascending energies, and the highest
// occupied orbital, as YAeHMOP's calc_occupations (tightbind/mulliken.c) and
// find_crystal_occupations (avg_props.c) fill them: two electrons an orbital
// from the lowest, then the same number in every orbital within 1e-6 eV of
// the highest occupied one. calc_occupations compares energies before it
// checks their indices, and so reads the one before the first for a
// molecule with one or two electrons and the one past the last when every
// orbital is occupied. The caller has 0 < electrons <= 2 * orbitals.
std::pair<std::vector<double>, int> occupy(const std::vector<double> &energies,
                                           double electrons) {
  const int n = static_cast<int>(energies.size());
  std::vector<double> occupations(energies.size(), 0.0);
  int i = 0;
  for (; i < n && electrons > 0.0; ++i) {
    occupations[i] = electrons >= 2.0 ? 2.0 : electrons;
    electrons -= occupations[i];
  }
  const int last = i - 1;
  int end = i;
  while (end < n && std::fabs(energies[last] - energies[end]) < 1e-6) {
    ++end;
  }
  int begin = last - 1;
  while (begin > -1 && std::fabs(energies[last] - energies[begin]) < 1e-6) {
    --begin;
  }
  ++begin;
  if (end - begin > 1) {
    double degenerate = 0.0;
    for (int j = begin; j < end; ++j) {
      degenerate += occupations[j];
    }
    const double each = degenerate / static_cast<double>(end - begin);
    for (int j = begin; j < end; ++j) {
      occupations[j] = each;
    }
  }
  return {std::move(occupations), last};
}

// Throws unless every value fits in a float: YAeHMOP stores the energies and
// the charge matrix as floats, and the conversion is undefined for a larger
// value.
void check_float_range(const std::vector<double> &values) {
  for (double value : values) {
    if (!(std::fabs(value) <= FLT_MAX)) {
      throw ValueErrorException(
          "the calculation gave values that are not finite");
    }
  }
}

}  // namespace

EHTResultsData run_mol(const RWMol &mol, std::int32_t conf_id,
                       bool keep_matrices) {
  // ConformerException for an id the molecule lacks, as from runMol.
  const auto &positions = mol.getConformer(conf_id).getPositions();
  const auto num_atoms = mol.getNumAtoms();
  if (positions.size() != num_atoms) {
    throw ValueErrorException(
        "the conformer does not have the molecule's atoms");
  }
  // getFormalCharge sums the charges in int.
  check_formal_charge_sum(mol);
  // run_eht exits the process unless the molecule has an electron and at
  // most two an orbital (check_for_errors), and for an element without
  // parameters; a dummy atom makes it read parameters from a null file.
  std::int64_t electrons =
      -static_cast<std::int64_t>(RDKit::MolOps::getFormalCharge(mol));
  std::int64_t orbitals = 0;
  const auto &elements = element_parameters();
  std::vector<atom_type> atoms;
  std::vector<int> lookup;
  atoms.reserve(num_atoms);
  lookup.reserve(num_atoms);
  for (const auto atom : mol.atoms()) {
    const int z = atom->getAtomicNum();
    if (z < 1 || z > 103 || !elements[z].at_number) {
      throw ValueErrorException(
          "YAeHMOP has no usable parameters for atomic number " +
          std::to_string(z));
    }
    atoms.push_back(elements[z]);
    const auto &position = positions[atom->getIdx()];
    atoms.back().loc = {position.x, position.y, position.z};
    lookup.push_back(static_cast<int>(orbitals));
    orbitals += 1 + (atoms.back().np ? 3 : 0) + (atoms.back().nd ? 5 : 0) +
                (atoms.back().nf ? 7 : 0);
    electrons += atoms.back().num_valence;
    if (orbitals > kMaxOrbitals) {
      throw ValueErrorException(
          "YAeHMOP sizes its matrices in int, which overflows above 46340 "
          "orbitals");
    }
  }
  if (electrons < 1 || electrons > 2 * orbitals) {
    throw ValueErrorException(
        "YAeHMOP needs at least one electron and at most two per orbital; "
        "the molecule has " +
        std::to_string(electrons) + " for " + std::to_string(orbitals) +
        " orbitals");
  }
  int n = static_cast<int>(orbitals);
  const auto dim = static_cast<std::size_t>(n);
  const int atom_count = static_cast<int>(num_atoms);

  cell_type cell = {};
  cell.num_atoms = atom_count;
  cell.num_raw_atoms = atom_count;
  cell.atoms = atoms.data();
  cell.num_electrons = static_cast<double>(electrons);
  auto settings = std::make_unique<detail_type>();
  std::vector<double> overlap(dim * dim);
  std::vector<double> hamiltonian(dim * dim);
  std::vector<double> vectors;
  std::vector<double> imaginary(dim * dim);
  std::vector<double> energies(dim);
  std::vector<double> population(dim * dim);
  std::vector<double> charge_matrix(dim * dim);
  std::vector<double> work(dim);
  std::vector<double> mulliken_charges(num_atoms);
  std::vector<double> reduced_population(static_cast<std::size_t>(num_atoms) *
                                         (num_atoms + 1) / 2);
  std::vector<double> reduced_charges(num_atoms * dim);
  {
    // YAeHMOP's routines keep their loop variables, and one buffer, in
    // statics; runMol holds this mutex around them too.
    std::lock_guard<std::mutex> lock(RDKit::EHTTools::yaehmop_mutex);
    // full_R_space_Hamiltonian reports a failed allocation through fatal(),
    // which writes to these when they are set, and runMol leaves them
    // pointing at FILEs it has closed.
    status_file = nullptr;
    output_file = nullptr;
    set_details_defaults(settings.get());
    settings->Execution_Mode = MOLECULAR;
    hermetian_matrix_type s = {n, overlap.data()};
    hermetian_matrix_type h = {n, hamiltonian.data()};
    R_space_overlap_matrix(&cell, settings.get(), s, n, 1, lookup.data(), 0);
    full_R_space_Hamiltonian(&cell, settings.get(), s, h, n, lookup.data(), 0);
    vectors = hamiltonian;
    auto factor = overlap;
    solve(n, vectors, factor, imaginary, energies);
    check_float_range(energies);
    // Ascending, as tridiagonal_ql sorts them, so the order
    // sort_avg_prop_info gives the orbitals is the one they have.
    eigenset_type eigen = {n, vectors.data(), imaginary.data(),
                           energies.data()};
    auto occupations = occupy(energies, cell.num_electrons).first;
    eval_mulliken(&cell, eigen, s, n, occupations.data(), lookup.data(),
                  population.data(), mulliken_charges.data(), work.data());
    reduced_mulliken(atom_count, n, lookup.data(), population.data(),
                     reduced_population.data());
    eval_charge_matrix(&cell, eigen, s, n, lookup.data(), charge_matrix.data(),
                       work.data());
    reduced_charge_mat(atom_count, n, lookup.data(), charge_matrix.data(),
                       reduced_charges.data());
  }
  check_float_range(charge_matrix);

  // The Fermi energy, the total energy, and the charges RunMol reports come
  // from run_eht's average-properties step (find_crystal_occupations,
  // calc_avg_occups, and print_avg_occups in tightbind/avg_props.c), which
  // works on the energies and the charge matrix rounded to float.
  // calc_avg_occups reads past the orbitals when every one is occupied.
  std::vector<double> rounded(dim);
  for (std::size_t i = 0; i < dim; ++i) {
    rounded[i] = static_cast<float>(energies[i]);
  }
  auto [filled, highest] = occupy(rounded, cell.num_electrons);
  double bands = 0.0;
  for (int i = 0; i <= highest; ++i) {
    bands += filled[i] / 2.0;
  }
  double total_energy = 0.0;
  std::vector<double> orbital_occupations(dim, 0.0);
  for (std::size_t i = 0; i < dim && filled[i] > .0001; ++i) {
    total_energy += rounded[i] * filled[i];
    for (std::size_t j = 0; j < dim; ++j) {
      orbital_occupations[j] +=
          static_cast<double>(static_cast<float>(charge_matrix[i * dim + j])) *
          filled[i];
    }
  }
  rust::Vec<double> charges;
  charges.reserve(num_atoms);
  for (unsigned atom = 0; atom < num_atoms; ++atom) {
    double charge = atoms[atom].num_valence;
    const int end = atom + 1 < num_atoms ? lookup[atom + 1] : n;
    for (int j = lookup[atom]; j < end; ++j) {
      // calc_avg_occups scales by the filled bands over themselves, for
      // its one k point.
      charge -= orbital_occupations[j] * bands / bands;
    }
    charges.push_back(charge);
  }

  EHTResultsData result;
  result.num_orbitals = static_cast<std::uint32_t>(n);
  result.num_electrons = static_cast<std::uint32_t>(electrons);
  result.fermi_energy = rounded[highest];
  result.total_energy = total_energy;
  result.atomic_charges = std::move(charges);
  result.reduced_charge_matrix = to_vec(reduced_charges);
  result.reduced_overlap_population_matrix = to_vec(reduced_population);
  result.orbital_energies = to_vec(energies);
  if (keep_matrices) {
    result.hamiltonian = to_vec(hamiltonian);
    result.overlap_matrix = to_vec(overlap);
  }
  return result;
}

#else

EHTResultsData run_mol(const RWMol &, std::int32_t, bool) {
  throw ValueErrorException("RDKit was built without YAeHMOP");
}

#endif

}  // namespace rdkit_cxx
