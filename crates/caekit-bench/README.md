# caekit-bench

The benchmark harness of [CAEKit](https://github.com/caekit/caekit). It measures the wall
time of parsing and validating, of solving and of writing the run report for each model
file. It also records the iterations of each numerical stage and the peak memory, together
with the environment that the times depend on.

It is a development tool and is not published. Run it from the repository root:

```sh
cargo run --release --locked -p caekit-bench
cargo run --release --locked -p caekit-bench -- --direct
```

With `--direct` it measures the stages of the sparse direct solver (pattern, fill-reducing
ordering, symbolic analysis, LDLᵀ factorization, refined solve) on generated matrices of the
conformance suite.

[docs/benchmarks.md](https://github.com/caekit/caekit/blob/master/docs/benchmarks.md)
describes the options, the method and the recorded results.

## License

MIT or Apache-2.0, at your option.
