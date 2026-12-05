// Copyright (c) 2026 Genesis Molecular AI, Inc.
// All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

//! Ports `rdkit.ML.Scoring.Scoring`, a Python module: rank statistics
//! for virtual screening (ROC curves and their area, BEDROC, RIE, and
//! enrichment factors).
//!
//! `scores` lists the samples best first; column `col` of each row is
//! nonzero for an active, as Python tests the column's truth. The
//! arithmetic follows Python's, operation by operation, so the results
//! match Python's to the last bit.
//!
//! ```no_run
//! use rdkit_cxx::ml::scoring::scoring::calc_bedroc;
//!
//! let scores = vec![vec![1.0], vec![0.0], vec![1.0], vec![0.0]];
//! let bedroc = calc_bedroc(&scores, 0, 20.0).unwrap();
//! ```

use crate::py::{py_div, py_exp};
use crate::{Error, Result};

/// A ROC curve: the false- and true-positive rates after each sample.
/// Mirrors the `RocCurve` named tuple `Scoring.CalcROC` returns.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct RocCurve {
    /// False-positive rates, `FP / (TN + FP)`.
    pub fpr: Vec<f64>,
    /// True-positive rates, `TP / (TP + FN)`.
    pub tpr: Vec<f64>,
}

fn value_error(message: &str) -> Error {
    Error::Value {
        message: message.to_owned(),
    }
}

/// Whether row `i` is an active: its column `col` is nonzero (Python's truth
/// test, so NaN counts as active). `Error::Index` for a short row.
fn is_active<S: AsRef<[f64]>>(scores: &[S], i: usize, col: usize) -> Result<bool> {
    let row = scores[i].as_ref();
    match row.get(col) {
        Some(&value) => Ok(value != 0.0),
        None => Err(Error::index(col, row.len())),
    }
}

/// The ROC curve of the ranked samples. Mirrors `Scoring.CalcROC`.
///
/// `Error::Value` for no samples, as Python raises; `Error::Index` for a row
/// without column `col`.
pub fn calc_roc<S: AsRef<[f64]>>(scores: &[S], col: usize) -> Result<RocCurve> {
    let num_mol = scores.len();
    if num_mol == 0 {
        return Err(value_error("score list is empty"));
    }
    let mut tp = Vec::with_capacity(num_mol);
    let mut fp = Vec::with_capacity(num_mol);
    let (mut num_actives, mut num_inactives) = (0u64, 0u64);
    for i in 0..num_mol {
        if is_active(scores, i, col)? {
            num_actives += 1;
        } else {
            num_inactives += 1;
        }
        tp.push(num_actives);
        fp.push(num_inactives);
    }
    // Python divides only when the denominator is positive; the counts are
    // then all zero, which as floats are the rates.
    let rates = |counts: Vec<u64>, total: u64| -> Vec<f64> {
        if total > 0 {
            counts
                .into_iter()
                .map(|n| 1.0 * n as f64 / total as f64)
                .collect()
        } else {
            counts.into_iter().map(|n| n as f64).collect()
        }
    };
    Ok(RocCurve {
        fpr: rates(fp, num_inactives),
        tpr: rates(tp, num_actives),
    })
}

/// The area under the ROC curve, by the trapezoidal rule. Mirrors
/// `Scoring.CalcAUC`.
///
/// Errors as [`calc_roc`].
pub fn calc_auc<S: AsRef<[f64]>>(scores: &[S], col: usize) -> Result<f64> {
    let roc = calc_roc(scores, col)?;
    let mut auc = 0.0;
    for i in 0..scores.len() - 1 {
        auc += (roc.fpr[i + 1] - roc.fpr[i]) * (roc.tpr[i + 1] + roc.tpr[i]);
    }
    Ok(0.5 * auc)
}

/// RIE and the number of actives. Python's `_RIEHelper`.
fn rie_helper<S: AsRef<[f64]>>(scores: &[S], col: usize, alpha: f64) -> Result<(f64, u64)> {
    let num_mol = scores.len();
    if num_mol == 0 {
        return Err(value_error("score list is empty"));
    }
    if alpha <= 0.0 {
        return Err(value_error("alpha must be greater than zero"));
    }
    let n = num_mol as f64;
    let denom = 1.0 / n * py_div(1.0 - py_exp(-alpha)?, py_exp(alpha / n)? - 1.0)?;
    let mut num_actives = 0u64;
    let mut sum_exp = 0.0;
    for i in 0..num_mol {
        if is_active(scores, i, col)? {
            num_actives += 1;
            sum_exp += py_exp(-(alpha * (i + 1) as f64) / n)?;
        }
    }
    let rie = if num_actives > 0 {
        py_div(sum_exp, num_actives as f64 * denom)?
    } else {
        0.0
    };
    Ok((rie, num_actives))
}

/// The robust initial enhancement of the ranked samples, with exponential
/// weight `alpha` (Sheridan et al., J. Chem. Inf. Comput. Sci. 41,
/// 1395-1406, 2001). Mirrors `Scoring.CalcRIE`.
///
/// `Error::Value` for no samples, an `alpha` that is not positive, or one
/// so large (about 710 times the samples) or small (about 1e-16) that
/// Python's `math.exp` overflows or it divides by zero, as Python raises;
/// `Error::Index` for a row without column `col`.
pub fn calc_rie<S: AsRef<[f64]>>(scores: &[S], col: usize, alpha: f64) -> Result<f64> {
    Ok(rie_helper(scores, col, alpha)?.0)
}

/// The Boltzmann-enhanced discrimination of the ROC curve, with exponential
/// weight `alpha` (Truchon and Bayly, J. Chem. Inf. Model. 47, 488-508,
/// 2007). Mirrors `Scoring.CalcBEDROC`.
///
/// Errors as [`calc_rie`], and also for an `alpha` above about 710, where
/// Python's `math.exp(alpha)` overflows.
pub fn calc_bedroc<S: AsRef<[f64]>>(scores: &[S], col: usize, alpha: f64) -> Result<f64> {
    let (rie, num_actives) = rie_helper(scores, col, alpha)?;
    if num_actives == 0 {
        return Ok(0.0);
    }
    let ratio = 1.0 * num_actives as f64 / scores.len() as f64;
    let rie_max = py_div(
        1.0 - py_exp(-alpha * ratio)?,
        ratio * (1.0 - py_exp(-alpha)?),
    )?;
    let rie_min = py_div(1.0 - py_exp(alpha * ratio)?, ratio * (1.0 - py_exp(alpha)?))?;
    Ok(if rie_max != rie_min {
        py_div(rie - rie_min, rie_max - rie_min)?
    } else {
        // Every sample is active.
        1.0
    })
}

/// The enrichment factor at each fraction of the ranked samples. Mirrors
/// `Scoring.CalcEnrichment`.
///
/// As in Python, each fraction's value is for the first `ceil(n * fraction)`
/// samples, at least one, and every value is zero when no sample is active.
/// `Error::Value` for no samples, no fractions, or a fraction outside 0 to
/// 1, as Python raises; `Error::Index` for a row without column `col`.
pub fn calc_enrichment<S: AsRef<[f64]>>(
    scores: &[S],
    col: usize,
    fractions: &[f64],
) -> Result<Vec<f64>> {
    let num_mol = scores.len();
    if num_mol == 0 {
        return Err(value_error("score list is empty"));
    }
    if fractions.is_empty() {
        return Err(value_error("fraction list is empty"));
    }
    if fractions
        .iter()
        .any(|f| !f.is_nan() && !(0.0..=1.0).contains(f))
    {
        return Err(value_error("fractions must be between [0,1]"));
    }
    let mut num_actives = 0u64;
    let mut num_actives_at = Vec::with_capacity(num_mol);
    for i in 0..num_mol {
        if is_active(scores, i, col)? {
            num_actives += 1;
        }
        num_actives_at.push(num_actives);
    }
    if num_actives == 0 {
        return Ok(vec![0.0; fractions.len()]);
    }
    fractions
        .iter()
        .map(|&f| {
            // Python's range check passes NaN, for which its `math.ceil`
            // raises here.
            if f.is_nan() {
                return Err(value_error("cannot convert float NaN to integer"));
            }
            let num_top = ((num_mol as f64 * f).ceil() as usize).max(1);
            Ok(1.0 * num_actives_at[num_top - 1] as f64 * num_mol as f64
                / (num_top as u64 * num_actives) as f64)
        })
        .collect()
}
