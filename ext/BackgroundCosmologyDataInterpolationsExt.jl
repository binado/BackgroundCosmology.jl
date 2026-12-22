module BackgroundCosmologyDataInterpolationsExt

# Methods of BackgroundCosmology's own `interpolant` for DataInterpolations constructors,
# so `BackgroundSolver(interpolator = CubicHermiteSpline)` works. BackgroundCosmology checks
# the query range itself, so the interpolants keep DataInterpolations' default (no
# extrapolation).

import BackgroundCosmology as BC
using DataInterpolations:
    CubicHermiteSpline,
    CubicSpline,
    LinearInterpolation,
    PCHIPInterpolation,
    QuadraticSpline

BC.interpolant(::Type{<:CubicHermiteSpline}, z, y, dydx) = CubicHermiteSpline(dydx, y, z)

# Slope-free interpolants ignore the exact derivatives. `PCHIPInterpolation` is a function
# (it returns a `CubicHermiteSpline` with PCHIP slopes), so dispatch on its singleton type.
BC.interpolant(::typeof(PCHIPInterpolation), z, y, _) = PCHIPInterpolation(y, z)
BC.interpolant(::Type{<:CubicSpline}, z, y, _) = CubicSpline(y, z)
BC.interpolant(::Type{<:QuadraticSpline}, z, y, _) = QuadraticSpline(y, z)
BC.interpolant(::Type{<:LinearInterpolation}, z, y, _) = LinearInterpolation(y, z)

end # module
