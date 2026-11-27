# Keywords kept through 0.3

_coefficients(::Nothing, ::Nothing) = throw(UndefKeywordError(:coefficients))
_coefficients(c::AbstractMatrix, ::Nothing) = c
_coefficients(::AbstractMatrix, ::AbstractMatrix) = throw(ArgumentError("give `coefficients` or `alm`, not both"))
function _coefficients(::Nothing, alm::AbstractMatrix)
    Base.depwarn("`HermiteVDF(; alm)` is deprecated, give `coefficients` of normalized Hermite polynomials", :HermiteVDF)
    return _from_power_coefficients(alm)
end

# The inverse of `_power_coefficients`
function _from_power_coefficients(alm)
    T = float(eltype(alm))
    Mpara, Mperp = (LowerTriangular(_power_basis(T, n - 1)) for n in size(alm))
    return (transpose(Mpara) \ Matrix{T}(alm)) / Mperp
end

function _threshold(c, atol)
    Base.depwarn("`HermiteVDF(model; atol)` is deprecated: BOHH drops the roundoff-sized high orders it was for", :HermiteVDF)
    atol > 0 || return c
    return map(x -> abs(x) < atol ? zero(x) : x, c)
end
