"""
    CircularPupilOTF(λ_vac, NA, curvature)
    CircularPupilOTF(; λ_vac, NA, curvature)
    CircularPupilOTF(; λ_med, n, NA, curvature)

Ideal (aberration free) OTF of a diffraction limited imaging system with incoherent light and a circular pupil.

# Parameters

- `NA`: the numerical aperture ``\\mathrm{NA} = n \\sin\\theta`` of the objective as it is labelled on the objective. It
  already contains the refractive index of the immersion medium, so the medium is **not** multiplied into it again.
- `λ_vac`: the vacuum wavelength of the emitted light.
- `λ_med`: the wavelength of the emitted light in the immersion medium, `λ_med = λ_vac / n`.
- `n`: the refractive index of the immersion medium. It is only accepted together with `λ_med`, to convert it to the
  vacuum wavelength, and it must satisfy `NA ≤ n`.
- `curvature`: the roll-off curvature of the attenuation in `(0, 1]`.

Give either `λ_vac` alone or `λ_med` together with `n`; every other combination throws an `ArgumentError`, in particular
`n` together with `λ_vac`, which is redundant because the cutoff does not depend on `n` once the vacuum wavelength is
known. The positional form takes the vacuum wavelength. The model stores the vacuum wavelength; the cutoff frequency is

```math
k_c = \\frac{2\\,\\mathrm{NA}}{\\lambda_{\\mathrm{vac}}} = \\frac{2\\,\\mathrm{NA}}{n\\,\\lambda_{\\mathrm{med}}},
```

[`cutoff`](@ref) returns this value for the default attenuation threshold `0`.

# Examples
```jldoctest
julia> a = CircularPupilOTF(; λ_vac=525u"nm", NA=1.4, curvature=0.3);

julia> b = CircularPupilOTF(; λ_med=525u"nm" / 1.518, n=1.518, NA=1.4, curvature=0.3);

julia> cutoff(a) ≈ cutoff(b) ≈ 2 * 1.4 / 525u"nm"
true
```
"""
struct CircularPupilOTF{T<:Real} <: RadialOTF{2}
    λ_vac::Length{T}
    NA::T
    curvature::T
    function CircularPupilOTF(λ_vac::Length{A}, NA::B, curvature::D) where {A<:Real,B<:Real,D<:Real}
        oneunit(curvature) >= curvature > zero(curvature) || throw(DomainError(curvature, "Valid domain for curvature is (0,1]"))
        check_emission_wavelength(λ_vac)
        check_numerical_aperture(NA)
        T = promote_type(A, B, D)
        return new{T}(convert(T, ustrip(λ_vac)) * unit(λ_vac), NA, curvature)
    end
end

function CircularPupilOTF(; NA, curvature, λ_vac=nothing, λ_med=nothing, n=nothing)
    if !isnothing(λ_vac)
        isnothing(λ_med) || throw(ArgumentError("Give either `λ_vac` or `λ_med` with `n`, not both `λ_vac` and `λ_med`."))
        isnothing(n) || throw(ArgumentError("`n` is redundant with `λ_vac`: the cutoff does not depend on it. Give `λ_vac` alone, or `λ_med` together with `n`."))
        return CircularPupilOTF(λ_vac, NA, curvature)
    end
    isnothing(λ_med) && throw(ArgumentError("Give either `λ_vac` (vacuum wavelength) or `λ_med` together with `n` (wavelength in the medium)."))
    isnothing(n) && throw(ArgumentError("`λ_med` requires the refractive index `n` of the medium."))
    check_refractive_index(n)
    check_numerical_aperture(NA)
    NA <= n || throw(DomainError(NA, "The numerical aperture `NA = n sin θ` cannot exceed the refractive index of the immersion medium. Got `NA = $NA` and `n = $n`."))
    return CircularPupilOTF(n * λ_med, NA, curvature)
end

attenuation_normalized(tf::CircularPupilOTF{T}, ν::Number) where {T} = ν >= oneunit(ν) ? zero(T) : (2 / π) * (acos(ν) - ν * sqrt(1 - ν * ν)) * tf.curvature^ν
attenuation(tf::CircularPupilOTF, f_r::Frequency) = attenuation_normalized(tf, (f_r * tf.λ_vac) / (2 * tf.NA))

function cutoff(tf::CircularPupilOTF{T}, a::Real)::Frequency where {T}
    if iszero(a)
        return (2 * tf.NA) / tf.λ_vac
    else
        0 <= a <= 1 || throw(DomainError(a, "OTF can only attenuate with a coefficient between 0 and 1"))
        z = find_zero(ν -> attenuation_normalized(tf, ν) - a, (0, 1), Bisection())
        return (2z * tf.NA) / tf.λ_vac
    end
end

export CircularPupilOTF
