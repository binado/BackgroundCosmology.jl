module Hubble

using BracketingNonlinearSolve: ITP
using CommonSolve: CommonSolve, solve
using DynamicQuantities:
    @u_str,
    @us_str,
    AbstractQuantity,
    AbstractRealQuantity,
    AbstractSymbolicDimensions,
    Constants,
    dimension,
    uconvert,
    uexpand
import DynamicQuantities: ustrip
using FastGaussQuadrature: gausslegendre
using Integrals: ChangeOfVariables, GaussLegendre, IntegralFunction, IntegralProblem
using Integrals.SciMLBase:
    AbstractIntegralAlgorithm,
    FullSpecialize,
    IntervalNonlinearProblem,
    successful_retcode

export AbstractCosmology,
    LCDM,
    WCDM,
    W0WaCDM,
    FlatLCDM,
    FlatWCDM,
    FlatW0WaCDM,
    BackgroundSolver,
    CosmologySolution,
    solve,
    cosmology,
    H₀,
    Ωₘ,
    Ωₖ,
    E,
    hubble_parameter,
    w,
    hubble_distance,
    hubble_time,
    comoving_radial_distance,
    comoving_transverse_distance,
    angular_diameter_distance,
    luminosity_distance,
    distmod,
    comoving_volume,
    comoving_volume_element,
    age,
    lookback_time,
    redshift_at_lookback_time,
    @us_str

public AbstractCurvature, Flat, Curved, interpolant

include("conversion.jl")
include("model.jl")
include("quadrature.jl")
include("distance.jl")
include("time.jl")
include("units.jl")
include("solution.jl")

end # module
