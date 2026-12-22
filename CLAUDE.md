# Repository Guidelines

BackgroundCosmology.jl: FLRW background cosmology (ΛCDM, wCDM, w0waCDM; flat or curved) with a
[Cosmology.jl](https://github.com/JuliaAstro/Cosmology.jl)-style API. Plain numbers by default
(`H₀` in km/s/Mpc, distances in Mpc, times in Gyr); a DynamicQuantities `H₀` gives quantities.

## Layout

- `src/`: the package; `src/BackgroundCosmology.jl` is the entry point.
- `ext/`: DataInterpolations and Reactant extensions.
- `test/`: main suite; `test/reactant` is opt-in and has its own environment.
- `docs/`: documentation site.

## Commands

- `just test`: test suite on Julia 1.12 (includes Aqua, and JET where available).
- `just test-reactant`: Reactant tests.
- `just fmt` / `just fmt-check`: format with Fatou, or check formatting (CI checks it).
- `just lint` / `just lint-fix`: lint with Fatou.
- `julia --project=docs docs/make.jl`: build the docs.

## Conventions

- Write idiomatic Julia: multiple dispatch over type branches, type-stable code, and generic
  signatures that let ForwardDiff duals through.
- Add tests for new behavior and keep docstrings and docs in step with the API.
- Use [Conventional Commits](https://www.conventionalcommits.org/).
