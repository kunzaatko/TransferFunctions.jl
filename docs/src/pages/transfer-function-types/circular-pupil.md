## Circular Pupil Model

The OTF is derived from the diffraction caused by the exit pupil of the system and disregards the effect of the entrance
pupil... thus assumes no reshaping of the wavefronts in the optical system. The exit pupil, being located in the optical
system just before the light reaches the image plane, has a greater effect on the optical system OTF.

The OTF can be written in as a function of the cutoff frequency ``ρ₀`` [goodman2005a](@cite)

```math
    ℋ(ρ) = 
    \begin{cases}
    (2/π) \left\{
        \arccos(ρ/2ρ₀) - (ρ/2ρ₀)\sqrt{1 - (ρ/2ρ₀)²}
    \right\} & \text{ for } ρ ≤ 2ρ₀ \\
        0 & \text{ otherwise}.
    \end{cases}

```

The cutoff frequency can be written in terms of the wavelength ``λ``, distance between entrance pupil and the image plane ``f₂`` and the circular pupil radius ``w`` as

```math
    ρ_0 = w/(λ f₂).
```

## Numerical aperture and refractive index

The model separates the three quantities that are easily confused. The physical definition is ``\mathrm{NA} = n \sin\theta``,
the refractive index ``n`` of the immersion medium times the sine of the half-aperture angle ``\theta``; this is the number
that is labelled on an immersion objective, so it **already contains the medium**. The incoherent cutoff frequency in the
specimen is

```math
    k_c = \frac{2\,\mathrm{NA}}{\lambda_{\mathrm{vac}}} = \frac{2\,n\sin\theta}{\lambda_{\mathrm{vac}}}
        = \frac{2\sin\theta}{\lambda_{\mathrm{med}}}, \qquad \lambda_{\mathrm{med}} = \lambda_{\mathrm{vac}}/n,
```

where ``\lambda_{\mathrm{vac}}`` is the vacuum wavelength and ``\lambda_{\mathrm{med}}`` the wavelength in the medium
[goodman2005a](@cite). Multiplying the labelled `NA` by ``n`` again would count the medium twice and inflate the cutoff by the
factor ``n``, so `CircularPupilOTF` does not do it. The constructor accepts the wavelength in either of the two
equivalent forms: the vacuum wavelength alone, or the wavelength in the medium together with the refractive index `n`,
which converts it to the vacuum wavelength and validates the aperture (`NA ≤ n`). Giving `n` together with the vacuum
wavelength is rejected, because it is redundant:

```@example circular_pupil
using TransferFunctions, Unitful

λ_emission = 525u"nm"          # vacuum wavelength of the emission
oil_immersion = CircularPupilOTF(; λ_vac=λ_emission, NA=1.4, curvature=0.3)
same_in_medium = CircularPupilOTF(; λ_med=λ_emission / 1.518, n=1.518, NA=1.4, curvature=0.3)
(cutoff(oil_immersion), cutoff(same_in_medium))
```

The positional form `CircularPupilOTF(λ_vac, NA, curvature)` takes the vacuum wavelength. For a dry objective
(``n = 1``) the cutoff is the textbook ``2\,\mathrm{NA}/\lambda``.

```@docs
CircularPupilOTF
```
