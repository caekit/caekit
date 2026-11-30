# caekit-conformance

The conformance suite of the core layer of [CAEKit](https://github.com/caekit/caekit): the
sparse linear solvers, the finite element discretization and the mesh checks. Every solver
run on a suite problem must return a verified answer or an honest refusal, never a wrong
one.

The crate holds the acceptance criteria C1 to C12, the generated problem families G1 to G9
with their derived reference answers, and the harness that judges a run against the
original matrix. Its tests run in CI natively and under WASI. It is a test suite and is not
published.

```sh
cargo test --locked -p caekit-conformance
```

[docs/conformance.md](https://github.com/caekit/caekit/blob/master/docs/conformance.md)
describes the criteria, the problem classes, the decisions behind them and the measured
figures.

## License

MIT or Apache-2.0, at your option.
