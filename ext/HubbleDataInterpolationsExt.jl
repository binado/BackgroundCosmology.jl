module HubbleDataInterpolationsExt

# Methods of Hubble's own `interpolant` for DataInterpolations constructors,
# so `BackgroundSolver(interpolator = CubicHermiteSpline)` works. Hubble checks
# the query range itself, so the interpolants keep DataInterpolations' default (no
# extrapolation).

import Hubble
using DataInterpolations:
    CubicHermiteSpline,
    CubicSpline,
    LinearInterpolation,
    PCHIPInterpolation,
    QuadraticSpline

Hubble.interpolant(::Type{<:CubicHermiteSpline}, z, y, dydx) = CubicHermiteSpline(
    dydx,
    y,
    z,
)

# Slope-free interpolants ignore the exact derivatives. `PCHIPInterpolation` is a function
# (it returns a `CubicHermiteSpline` with PCHIP slopes), so dispatch on its singleton type.
Hubble.interpolant(::typeof(PCHIPInterpolation), z, y, _) = PCHIPInterpolation(y, z)
Hubble.interpolant(::Type{<:CubicSpline}, z, y, _) = CubicSpline(y, z)
Hubble.interpolant(::Type{<:QuadraticSpline}, z, y, _) = QuadraticSpline(y, z)
Hubble.interpolant(::Type{<:LinearInterpolation}, z, y, _) = LinearInterpolation(y, z)

end # module
