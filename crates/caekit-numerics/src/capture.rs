//! Test support, behind the off-by-default feature `system-capture`: records the systems that
//! [`SparseAssembly::solve`](crate::SparseAssembly::solve), the conjugate gradient, solves.
//!
//! It lets a test compare another solver with the conjugate gradient on the exact systems that
//! a physics kind assembles, without changing the physics code. Recording happens only inside
//! [`capture`], on the calling thread; outside it, and without the feature, every solve runs
//! as before, and the answers are bitwise the same either way. The state is thread-local so
//! that tests running in parallel do not see each other's systems.

use std::cell::RefCell;
use std::collections::BTreeMap;

use crate::{Convergence, StopReason};

/// One call of the conjugate gradient, as it received and returned it.
#[derive(Debug, Clone, PartialEq)]
pub struct CapturedSystem {
    /// The stage name the caller gave.
    pub stage: String,
    /// The number of unknowns: the free unknowns of a constrained system, after the
    /// elimination of its prescribed values.
    pub size: usize,
    /// Every stored entry `(row, column, value)`, entries that accumulated to 0.0 included,
    /// rows ascending and within a row columns ascending.
    pub entries: Vec<(usize, usize, f64)>,
    /// The right-hand side.
    pub rhs: Vec<f64>,
    /// The iterate the conjugate gradient returned.
    pub solution: Vec<f64>,
    /// The stop reason of the conjugate gradient.
    pub stop_reason: StopReason,
}

thread_local! {
    static CAPTURED: RefCell<Option<Vec<CapturedSystem>>> = const { RefCell::new(None) };
}

/// Runs `run` and returns its result with every system that the conjugate gradient solved
/// during it on this thread, in call order. A system whose assembly or settings were invalid is
/// not solved and not recorded. Calls nest: an inner `capture` takes the systems of its own
/// `run`, and the outer one resumes afterwards.
pub fn capture<R>(run: impl FnOnce() -> R) -> (R, Vec<CapturedSystem>) {
    let outer = CAPTURED.with(|cell| cell.borrow_mut().replace(Vec::new()));
    let result = run();
    let systems = CAPTURED.with(|cell| std::mem::replace(&mut *cell.borrow_mut(), outer));
    (result, systems.unwrap_or_default())
}

pub(crate) fn is_active() -> bool {
    CAPTURED.with(|cell| cell.borrow().is_some())
}

pub(crate) fn record(rows: &[BTreeMap<usize, f64>], rhs: &[f64], x: &[f64], record: &Convergence) {
    CAPTURED.with(|cell| {
        if let Some(systems) = cell.borrow_mut().as_mut() {
            systems.push(CapturedSystem {
                stage: record.stage.clone(),
                size: rows.len(),
                entries: rows
                    .iter()
                    .enumerate()
                    .flat_map(|(row, entries)| {
                        entries
                            .iter()
                            .map(move |(&column, &value)| (row, column, value))
                    })
                    .collect(),
                rhs: rhs.to_vec(),
                solution: x.to_vec(),
                stop_reason: record.stop_reason,
            });
        }
    });
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{LinearSettings, SparseAssembly};

    fn solve_once(value: f64) {
        let mut a = SparseAssembly::new(1);
        a.add(0, 0, value);
        a.solve(&[value], LinearSettings::default(), "s", "1");
    }

    #[test]
    fn only_solves_inside_a_capture_are_recorded_and_captures_nest() {
        solve_once(1.0);
        let ((), outer) = capture(|| {
            solve_once(2.0);
            let ((), inner) = capture(|| solve_once(3.0));
            assert_eq!(inner.len(), 1);
            assert_eq!(inner[0].entries, [(0, 0, 3.0)]);
            solve_once(4.0);
        });
        let values: Vec<f64> = outer.iter().map(|s| s.entries[0].2).collect();
        assert_eq!(values, [2.0, 4.0]);
        assert_eq!(outer[0].solution, [1.0]);
        assert!(!is_active());
    }
}
