//! ROADMAP item 2.2: the direct solver agrees with the conjugate gradient on every system that
//! the reference models solve with the conjugate gradient.
//!
//! `capture` (feature `system-capture` of caekit-numerics, enabled for these tests only)
//! records each system `A x = b` that a stage hands to the conjugate gradient, with the iterate
//! it returned. The test solves the same system with `SparseAssembly::solve_direct` and checks
//!
//! `‖x_cg − x_direct‖∞ ≤ ‖A⁻¹‖∞ (‖b − A x_cg‖∞ + ‖b − A x_direct‖∞)`,
//!
//! which holds exactly because `A (x_cg − x_direct)` is the difference of the two residuals.
//! The residuals are bounded with their rounding (`SparseMatrix::residual_norm_inf_bound`),
//! and `‖A⁻¹‖∞` from above by refined LDLᵀ solves of the unit vectors
//! (`SparseMatrix::inverse_norm_inf_upper_bound`), so the check is rigorous, not a tolerance.
//! The products and the quotient of the bound round by a few ε, covered by the margin 1 + 4ε.
//! docs/conformance.md, section 3c, lists the measured figures.

use caekit::{Model, solve};
use caekit_conformance::digest::RunDigest;
use caekit_conformance::matrix::{SparseMatrix, vector_norm_inf};
use caekit_numerics::capture::{CapturedSystem, capture};
use caekit_numerics::{LdltFactorization, SparseAssembly, StopReason, approximate_minimum_degree};

const CONJUGATE_GRADIENT: &str = "jacobi_preconditioned_conjugate_gradient";

/// Every reference model; `scripts/check-docs.mjs` requires each example here.
const MODELS: [(&str, &[u8]); 7] = [
    (
        "axial_bar",
        include_bytes!("../../../examples/axial_bar.json"),
    ),
    (
        "cooling_channel",
        include_bytes!("../../../examples/cooling_channel.json"),
    ),
    (
        "elastic_solid",
        include_bytes!("../../../examples/elastic_solid.json"),
    ),
    (
        "heat_conduction",
        include_bytes!("../../../examples/heat_conduction.json"),
    ),
    (
        "laminar_channel",
        include_bytes!("../../../examples/laminar_channel.json"),
    ),
    (
        "multimaterial_heat_conduction",
        include_bytes!("../../../examples/multimaterial_heat_conduction.json"),
    ),
    (
        "thermoelastic_solid",
        include_bytes!("../../../examples/thermoelastic_solid.json"),
    ),
];

fn assembly(system: &CapturedSystem) -> SparseAssembly {
    let mut a = SparseAssembly::new(system.size);
    for &(row, column, value) in &system.entries {
        a.add(row, column, value);
    }
    a
}

/// An upper bound on `‖A⁻¹‖∞` from refined LDLᵀ solves of the unit vectors.
fn inverse_norm_bound(system: &CapturedSystem, a: &SparseMatrix) -> f64 {
    let assembled = assembly(system);
    let pattern = assembled.pattern().expect("the captured system is valid");
    let factors = LdltFactorization::factor(&assembled, approximate_minimum_degree(&pattern))
        .expect("the conjugate gradient converged, so the matrix is definite");
    a.inverse_norm_inf_upper_bound(|j| {
        let mut unit = vec![0.0; system.size];
        unit[j] = 1.0;
        factors.solve_refined(&assembled, &unit).map(|run| run.x)
    })
    .unwrap_or_else(|| panic!("{}: no bound on ‖A⁻¹‖∞", system.stage))
}

#[test]
fn the_direct_solver_agrees_with_the_conjugate_gradient_on_the_reference_models() {
    let mut digest = RunDigest::new("caekit/direct-agreement/v1");
    let mut compared = Vec::new();
    for (name, document) in MODELS {
        let model = Model::from_json(document).expect("reference model");
        let (report, systems) = capture(|| solve(&model));
        let report = report.expect("reference model solves");
        // Each stage that reports the conjugate gradient is one captured system, in order.
        let reported: Vec<&str> = report
            .convergence
            .iter()
            .filter(|record| record.algorithm == CONJUGATE_GRADIENT)
            .map(|record| record.stage.as_str())
            .collect();
        let captured: Vec<&str> = systems.iter().map(|s| s.stage.as_str()).collect();
        assert_eq!(captured, reported, "{name}");
        for system in &systems {
            assert_eq!(system.stop_reason, StopReason::Converged, "{name}");
            let a = SparseMatrix::from_triplets(system.size, system.entries.iter().copied())
                .expect("captured indices are in range");
            let (direct, record) = assembly(system).solve_direct(&system.rhs, &system.stage, "1");
            assert_eq!(record.stop_reason, StopReason::Converged, "{name}");
            let inverse = inverse_norm_bound(system, &a);
            let bound = inverse
                * (a.residual_norm_inf_bound(&system.solution, &system.rhs)
                    + a.residual_norm_inf_bound(&direct, &system.rhs))
                * (1.0 + 4.0 * f64::EPSILON);
            let difference: Vec<f64> = system
                .solution
                .iter()
                .zip(&direct)
                .map(|(cg, direct)| cg - direct)
                .collect();
            let difference = vector_norm_inf(&difference);
            println!(
                "{name} / {}: n = {}, ‖x‖∞ = {:.3e}, ‖Δx‖∞ = {difference:.3e}, bound = {bound:.3e}, \
                 ‖A⁻¹‖∞ ≤ {inverse:.3e}",
                system.stage,
                system.size,
                vector_norm_inf(&direct),
            );
            assert!(
                difference <= bound,
                "{name} / {}: ‖x_cg − x_direct‖∞ = {difference:e} > {bound:e}",
                system.stage
            );
            digest.text(&system.stage).values(&direct);
            compared.push(format!("{name} / {}", system.stage));
        }
    }
    // Three systems are trivial: two of one unknown, and one whose right-hand side is zero.
    assert_eq!(
        compared,
        [
            "axial_bar / elastic_equilibrium",
            "cooling_channel / unit_gradient_axial_momentum",
            "elastic_solid / solid_elastic_equilibrium",
            "heat_conduction / solid_heat_conduction",
            "laminar_channel / unit_gradient_axial_momentum",
            "multimaterial_heat_conduction / solid_heat_conduction",
            "multimaterial_heat_conduction / solid_interface_equilibration",
            "thermoelastic_solid / solid_heat_conduction",
            "thermoelastic_solid / solid_elastic_equilibrium",
        ]
    );
    // The direct answers bitwise, natively and in WebAssembly alike.
    assert_eq!(
        digest.finish(),
        "fc6735b700fb59a9ffb925211848a31c99a179d361465eb7053557fbd11dd9ce"
    );
}
