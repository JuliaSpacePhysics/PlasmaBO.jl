module PlasmaBO

using QuadGK: quadgk, quadgk!
using StaticArrays: SVector
using Bumper: Bumper, @no_escape
using LinearAlgebra
using Statistics: mean
using PlasmaPopulations
using PlasmaPopulations: si_velocity, kappa_widths
import PlasmaPopulations: pdf, isgyrotropic
using Reexport: @reexport
@reexport using PlasmaDispersionBase
using PlasmaDispersionBase: normalized, realtype
import PlasmaDispersionBase: pointsolver, seedsolver

export dispersion_matrix
export BOPBK, BOHH, BOFluid
export HermiteVDF
export polarization_ratio, handedness

function dispersion_matrix end
function dispersion_matrix! end
function matrix_size end
function prepare end

include("utils.jl")
include("vdfs.jl")
include("Jpole.jl")
include("special.jl")
include("integral.jl")
include("hermite_expansion.jl")
include("solve.jl")
include("deprecated.jl")
include("precompile.jl")

end
