# Format everything in place with Fatou (CI enforces it).
fmt:
    fatou format .

# Fail if any file is not Fatou-formatted (what CI runs).
fmt-check:
    fatou format --check .

# Lint every Julia file with Fatou.
lint:
    fatou lint .

# Apply safe Fatou lint fixes in place (run `just fmt` afterward).
lint-fix:
    fatou lint --fix .

# Run the test suite on Julia 1.12 (the supported version).
test:
    julia +1.12 --startup-file=no --project -e 'using Pkg; Pkg.test()'

# Opt-in Reactant CPU tests in their own environment.
test-reactant:
    julia +1.12 --startup-file=no --project=test/reactant -e 'using Pkg; Pkg.resolve(); Pkg.instantiate(); include("test/reactant/runtests.jl")'

# Opt-in Mooncake and Enzyme tests in their own environment.
test-ad:
    julia +1.12 --startup-file=no --project=test/ad -e 'using Pkg; Pkg.resolve(); Pkg.instantiate(); include("test/ad/runtests.jl")'
