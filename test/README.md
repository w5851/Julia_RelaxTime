# Test Entrypoints

`test/` is the unified test entry layer for this repository.

- `test/runtests.jl`: TestItems launcher. After instantiating the root and `test/` environments, run `julia --project=test test/runtests.jl`.
- `test/unit.jl`: thin wrapper for `tests/unit/runtests.jl`.
- `test/integration.jl`: thin wrapper for `tests/integration/runtests.jl`.
- `test/regression.jl`: thin wrapper for `tests/regression/runtests.jl`.
- `test/validation.jl`: thin wrapper for `tests/validation/runtests.jl`.

The `tests/` tree remains the implementation layer that stores the actual test
families, fixtures, and data. Run the individual wrappers with `--project=.`.
