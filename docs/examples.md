# Worked examples

These examples solve engineering questions with the capabilities CAEKit has today, either
directly or embedded in an application. The Rust, Python and JavaScript examples check
their result against an independent closed-form value, so they also show how to tell a
trustworthy result from an untrustworthy one; the shell example shows how to act on exit
codes. [What CAEKit solves today](CAPABILITIES.md)

| Example | Surface | Shows |
| --- | --- | --- |
| [Size a tie rod for an extension limit](#size-a-tie-rod-for-an-extension-limit) | Rust | Embedding the solver behind a typed function of an application |
| [Heat loss through a wall with surface convection](#heat-loss-through-a-wall-with-surface-convection) | Python | A parameter study built on a saved model |
| [A pressure-loss service for a narrow channel](#a-pressure-loss-service-for-a-narrow-channel) | JavaScript | A request handler for Node.js or a browser that returns a refusal instead of throwing a CAEKit error |
| [Batch runs from the command line](#batch-runs-from-the-command-line) | CLI | Exit codes in a shell script |

The examples run from the repository root and are executed by the test suite: the Rust
example as a doctest of `docs/doctests.rs`, the Python example by the tests of the Python
package and the JavaScript example by the tests of the WebAssembly package. The shell
example is not executed; the command-line tests in `crates/caekit-cli/tests` cover the exit
codes it relies on. [Python](python.md) · [WebAssembly](wasm.md) · [Model and result documents](model.md)

## The pattern every integration follows

1. **Build or load a model document.** It is plain JSON with SI units in every key name.
2. **Validate.** `check` and `solve` reject an invalid model with an error. A value that
   fails validation is named by its JSON path and the requirement it violates; a
   structural error, such as an unknown field or a wrong type, is reported by the JSON
   parser, usually without a path ([errors](model.md#errors)). Show that message to the person or
   program that wrote the model.
3. **Solve and read `stop_reason`.** A run that stops without convergence is returned, not
   raised. It keeps the convergence traces and withholds every physical field and balance,
   so there is nothing to misread.
4. **Check the evidence.** Each entry of `convergence` reports `final_true_residual_l2`,
   recomputed from the solved system, next to its `residual_threshold`. Each entry of
   `balances` reports signed terms and their `imbalance`.
5. **Read quantities with their units.** Every quantity carries a `unit` string, and fields
   carry the positions of their samples.

## Size a tie rod for an extension limit

**Problem.** A steel tie rod 1.5 m long carries 25 kN. Its extension must not exceed 1 mm.
Which of the stock cross sections of 100, 150, 200, 250 and 300 mm² is the smallest that
meets the limit? The modulus of 200 GPa is a synthetic input.

**Independent check.** The extension of a uniform bar is `δ = F L/(E A)`, which gives
1.875 mm at 100 mm², 1.25 mm at 150 mm² and 0.9375 mm at 200 mm². The answer is 200 mm².
The exact displacement is linear, so linear elements reproduce it on any mesh, and only
the iterative solve and rounding separate the result from `δ`.
[Axial bar](physics/axial-bar.md)

An application wraps the solver in a function with its own types and its own error enum.
The model document is written with `format!`; Rust prints an `f64` as a decimal that reads
back to the same value.

```rust
use caekit::{Model, Output, Quantity, StopReason, solve};

/// Why the application could not compute an extension.
#[derive(Debug)]
enum SizingError {
    /// The model was rejected; the message locates the problem in the document.
    Invalid(caekit::Error),
    /// The solver stopped without convergence, so the report carries no fields.
    NotConverged(StopReason),
}

impl From<caekit::Error> for SizingError {
    fn from(error: caekit::Error) -> Self {
        Self::Invalid(error)
    }
}

/// Extension in m of a bar clamped at one end and pulled by `force_n` at the other.
fn bar_extension(length_m: f64, area_m2: f64, modulus_pa: f64, force_n: f64) -> Result<f64, SizingError> {
    // Four elements; multiplying and dividing by four keeps the end vertex exactly at length_m.
    let vertices = (0_u32..=4)
        .map(|i| (length_m * f64::from(i) / 4.0).to_string())
        .collect::<Vec<_>>()
        .join(", ");
    let document = format!(
        r#"{{
          "schema_version": 1,
          "name": "Tie rod extension",
          "units": "si",
          "physics": {{
            "kind": "axial_bar",
            "geometry": {{
              "identity": {{ "id": "tie-rod", "revision": "1" }},
              "frame": {{ "origin_m": [0, 0, 0], "direction": [1, 0, 0] }},
              "length_m": {length_m},
              "cross_section_area_m2": {area_m2}
            }},
            "mesh": {{ "vertices_m": [{vertices}], "start_region": "clamp", "end_region": "tip" }},
            "material": {{
              "id": "synthetic-steel",
              "young_modulus_pa": {modulus_pa},
              "source": {{ "citation": "Synthetic constant modulus", "usage_terms": "Example input" }}
            }},
            "boundary_conditions": [
              {{ "kind": "displacement", "region": "clamp", "value_m": 0 }},
              {{ "kind": "force", "region": "tip", "value_n": {force_n} }}
            ]
          }},
          "outputs": ["end_displacement"]
        }}"#
    );
    let report = solve(&Model::from_json(document.as_bytes())?)?;
    if report.stop_reason != StopReason::Converged {
        return Err(SizingError::NotConverged(report.stop_reason));
    }
    let Quantity::ByRegion { unit, values } = &report.quantities[&Output::EndDisplacement] else {
        unreachable!("end_displacement is reported by region");
    };
    assert_eq!(unit, "m");
    Ok(values["tip"])
}

fn main() -> Result<(), SizingError> {
    let (length_m, modulus_pa, force_n, limit_m) = (1.5, 200e9, 25e3, 1e-3);

    let mut chosen_mm2 = None;
    for area_mm2 in [100.0, 150.0, 200.0, 250.0, 300.0] {
        let area_m2 = area_mm2 * 1e-6;
        let extension_m = bar_extension(length_m, area_m2, modulus_pa, force_n)?;
        // F L / (E A); linear elements are exact here, so 1e-9 only covers the iterative solve.
        let expected_m = force_n * length_m / (modulus_pa * area_m2);
        assert!((extension_m - expected_m).abs() <= 1e-9 * expected_m);
        println!("{area_mm2:>5} mm²: extension {:.4} mm", extension_m * 1e3);
        if extension_m <= limit_m {
            chosen_mm2 = Some(area_mm2);
            break;
        }
    }
    assert_eq!(chosen_mm2, Some(200.0));

    // A value that fails validation never reaches the solver: the error names its path.
    match bar_extension(length_m, -1e-4, modulus_pa, force_n) {
        Err(SizingError::Invalid(caekit::Error::InvalidModel { path, .. })) => {
            assert_eq!(path, "physics.geometry.cross_section_area_m2");
        }
        other => panic!("a negative area must be rejected, got {other:?}"),
    }
    Ok(())
}
```

## Heat loss through a wall with surface convection

**Problem.** How much heat crosses a conductive block when one face is held at 400 K and
the opposite face loses heat by convection to 300 K air, for film coefficients of 10, 100
and 1,000 W/(m²·K)? The study reuses the saved model `examples/heat_conduction.json`, a
0.1 m long block of 0.01 m² cross section with `k = 20 W/(m·K)` and insulated sides, and
replaces the condition on its cold face.

**Independent check.** Conduction and convection act in series, so the heat rate is
`Q = (T_hot − T_air)/(L/(k A) + 1/(h A))`: about 9.524 W, 66.667 W and 166.667 W. The
temperature varies linearly along the block, which linear tetrahedra represent exactly,
so only the iterative solve and rounding separate the result from `Q`. The example
requires agreement to a relative 1e-9. [Heat conduction](physics/heat-conduction.md)

```python
import copy
import json
import pathlib

import caekit

base = json.loads(pathlib.Path("examples/heat_conduction.json").read_text(encoding="utf-8"))
length_m, area_m2, conductivity_w_m_k = 0.1, 0.01, 20.0


def with_convection(film_coefficient_w_m2_k):
    """The saved block with its cold face x1 cooled by 300 K air instead of held at 300 K."""
    model = copy.deepcopy(base)
    conditions = model["physics"]["thermal"]["boundary_conditions"]
    for index, condition in enumerate(conditions):
        if condition["region"] == "x1":
            conditions[index] = {
                "kind": "convection",
                "region": "x1",
                "ambient_temperature_k": 300.0,
                "film_coefficient_w_m2_k": film_coefficient_w_m2_k,
            }
    return model


def require_trustworthy(report):
    """Raise unless every stage converged with a verified residual and every balance closes."""
    if report["stop_reason"] != "converged":
        raise RuntimeError(f"solver stopped with {report['stop_reason']}")
    for stage in report["convergence"]:
        assert stage["final_true_residual_l2"] <= stage["residual_threshold"], stage["stage"]
    for balance in report["balances"]:
        scale = max(abs(term) for term in balance["terms"].values())
        # The terms are summed in binary64; 1e-9 of the largest term leaves wide margin.
        assert abs(balance["imbalance"]) <= 1e-9 * scale, balance["name"]


print("h [W/(m^2 K)]   heat rate [W]   closed-form rate [W]")
for film in (10.0, 100.0, 1000.0):
    report = caekit.solve(with_convection(film))
    require_trustworthy(report)
    heat = report["quantities"]["boundary_heat_rate"]
    assert heat["unit"] == "W"
    entering = heat["values"]["x0"]  # positive: heat enters the solid through the hot face
    expected = (400.0 - 300.0) / (length_m / (conductivity_w_m_k * area_m2) + 1.0 / (film * area_m2))
    assert abs(entering - expected) <= 1e-9 * expected
    assert abs(heat["values"]["x1"] + entering) <= 1e-9 * entering  # and leaves through x1
    print(f"{film:13.0f}   {entering:13.4f}   {expected:20.4f}")

# Validation rejects a physically impossible input before any solve and names the field.
try:
    caekit.check(with_convection(-5.0))
except caekit.InvalidModelError as error:
    assert "film_coefficient_w_m2_k" in str(error)
    print("rejected:", error)
else:
    raise AssertionError("a negative film coefficient must be rejected")
```

## A pressure-loss service for a narrow channel

**Problem.** A web page or a Node.js service answers "what pressure does it take to push
this flow through a gap of this height?" for a 2 m long, 0.1 m wide parallel-plate channel
carrying a liquid of 1,000 kg/m³ and 1 mPa·s, the synthetic fluid of the saved model
`examples/laminar_channel.json`. The handler turns every CAEKit error into a result object
instead of throwing it, so its caller can show the reason for a refusal; other exceptions,
which would be bugs, still propagate.

**Independent check.** Fully developed laminar flow between parallel plates gives
`Δp = 12 μ L Q/(W H³)`, and the Reynolds number based on the hydraulic diameter `2H` is
`Re = 2 ρ Q/(μ W)`, which does not depend on the gap. The finite-volume discretization is
second order: printing `result.pressureLossPa / poiseuille - 1` in the loop below gave
−4.88e-4 with the default 64 uniform cells for each of the three gaps, and −1.95e-3 with
`cells: 32`. The solver does not check whether the flow is laminar; the caller compares
`reynolds` with a limit suited to its application. [Laminar channel](physics/laminar-channel.md)

```js
import { readFileSync } from "node:fs";
import init, { solve } from "caekit-wasm";

await init(); // does nothing under Node.js; loads the module in a browser
const template = JSON.parse(readFileSync("examples/laminar_channel.json", "utf8"));

/** Pressure loss in Pa for a volume flow in m³/s through a gap of the given height in m. */
function channelPressureLoss({ gapM, flowM3s, cells = 64 }) {
  const model = structuredClone(template);
  model.name = `Channel of ${gapM} m at ${flowM3s} m^3/s`;
  model.physics.geometry.gap_m = gapM;
  // Uniform cells across the gap. The validator requires the last vertex to equal gap_m
  // exactly, which (cells * gapM) / cells does not guarantee, so it is set explicitly.
  model.physics.mesh.vertices_m = Array.from({ length: cells + 1 }, (_, i) => (i === cells ? gapM : (i * gapM) / cells));
  model.physics.drive.rate_m3_s = flowM3s;
  model.outputs = ["pressure_loss", "channel_reynolds"];

  let report;
  try {
    report = solve(model);
  } catch (error) {
    if (error.name !== "CaekitError") throw error;
    return { ok: false, reason: `${error.kind}: ${error.message}` };
  }
  if (report.stop_reason !== "converged") {
    return { ok: false, reason: `solver stopped with ${report.stop_reason}` };
  }
  const { pressure_loss: loss, channel_reynolds: reynolds } = report.quantities;
  return { ok: true, pressureLossPa: loss.value, unit: loss.unit, reynolds: reynolds.value, modelSha256: report.model_sha256 };
}

const { density_kg_m3: density, dynamic_viscosity_pa_s: viscosity } = template.physics.material;
const { length_m: length, width_m: width } = template.physics.geometry;
const flow = 1e-5;

for (const gap of [0.01, 0.0075, 0.005]) {
  const result = channelPressureLoss({ gapM: gap, flowM3s: flow });
  console.assert(result.ok && result.unit === "Pa", result.reason);
  const poiseuille = (12 * viscosity * length * flow) / (width * gap ** 3);
  // Second order: 4.88e-4 was measured with 64 cells, so 1e-3 still catches a lost order.
  console.assert(Math.abs(result.pressureLossPa - poiseuille) <= 1e-3 * poiseuille, gap);
  // Re follows from the inputs alone, with no discretization error; 1e-9 covers rounding.
  console.assert(Math.abs(result.reynolds - (2 * density * flow) / (viscosity * width)) <= 1e-9 * result.reynolds);
  console.log(`gap ${gap * 1e3} mm: ${result.pressureLossPa.toFixed(3)} Pa (Poiseuille ${poiseuille.toFixed(3)} Pa), Re ${result.reynolds.toFixed(0)}`);
}

const refused = channelPressureLoss({ gapM: -0.01, flowM3s: flow });
console.assert(!refused.ok && refused.reason.includes("physics.geometry.gap_m"), refused.reason);
console.log("refused:", refused.reason);
```

## Batch runs from the command line

**Problem.** Solve a directory of models, keep every report and sort the runs into
converged, stopped without convergence and rejected. The `caekit` executable writes the
report to standard output and signals the outcome in its exit code: 0 for a converged
run, 2 for a run that stopped without convergence, whose report keeps the convergence
traces, and 1 for an invalid model or another error.
[caekit-cli](../crates/caekit-cli/README.md)

```sh
cargo build --release --locked -p caekit-cli
reports=$(mktemp -d)
for model in examples/*.json; do
  name=$(basename "$model" .json)
  target/release/caekit run "$model" > "$reports/$name.json"
  case $? in
    0) echo "$name: converged" ;;
    2) echo "$name: stopped without convergence; traces in $reports/$name.json" ;;
    *) echo "$name: rejected or failed; see the message above" ;;
  esac
done
```

A report is plain JSON, so any language can read it. Its `model_sha256` identifies the
typed model that produced it: keep the model next to the report to reproduce the run.
