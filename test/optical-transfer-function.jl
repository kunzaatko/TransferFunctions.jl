using FFTViews, TransferFunctions

A = ones(1024, 1024)

@testset "OTFArray" begin
    # FIX: @test_throws DomainError OTFArray(ones(3, 3, 3), 32u"nm", (4, 1, 1))
    # FIX: @test OTFArray(ones(3, 3), 32u"nm") isa OTFArray{<:Real}
    # FIX: @test OTFArray(ones(3, 3, 3), 32u"nm") isa OTFArray{<:Real,3}

    # FIX: tf = CircularPupilOTF(488u"nm", 1.4, 0.3)
    # FIX: otf_array = otf(tf, 64u"nm", (512, 512))
    # FIX: tf_1 = OTFArray(otf_array, 64u"nm", (2, 3))

    # FIX: @test otf_array == otf(tf_1, 64u"nm", (512, 512))
    # FIX: @test argmax(FFTView(otf(tf_1, (512, 512)))) == CartesianIndex(1, 2)
    # FIX: @test argmax(FFTView(otf(tf_1, (511, 511)))) == CartesianIndex(1, 2)
    # FIX: @test otf(s_tf_1, (512, 512)) ≈ FourierTools.shift(otf(s_tf, (512, 512)), (1, 2))
    # FIX: @test otf(s_tf_1, (511, 511)) ≈ FourierTools.shift(otf(s_tf, (511, 511)), (1, 2))

    # TODO: When there is a model that returns Complex, i.e. the model with a phase shift <26-08-24> 
    # FIX: @test_skip otf(s_tf_1, (512, 512)) ≈ FourierTools.shift(otf(ComplexF32, s_tf, (512, 512)), (1, 2))
    # FIX: @test_skip otf(s_tf_1, (511, 511)) ≈ FourierTools.shift(otf(ComplexF32, s_tf, (511, 511)), (1, 2))

    # FIX: s_tf_2 = SampledOTF(tf, 64u"nm", (1.5, -2.5))
    # FIX: @test otf(s_tf_2, (512, 512)) ≈ real(FourierTools.shift(otf(ComplexF32, s_tf, (512, 512)), (0.5, -3.5)))
    # FIX: @test otf(s_tf_2, (511, 511)) ≈ real(FourierTools.shift(otf(ComplexF32, s_tf, (511, 511)), (0.5, -3.5)))

    # FIX: Probably a numerical error of FFT in the FourierTools package, but not sure <26-08-24> 
    # FIX: @test_broken otf(s_tf_2, (512, 512)) ≈ real(FourierTools.shift(otf(s_tf, (512, 512)), (0.5, -3.5)))
    # FIX: @test_broken otf(s_tf_2, (511, 511)) ≈ real(FourierTools.shift(otf(s_tf, (511, 511)), (0.5, -3.5)))
end

@testset "OTF models" begin
    @testset "$tf" for tf in [CircularPupilOTF(488u"nm", 1.4, 0.3)]
        @testset "`OpticalTransferFunction` interface" begin
            @test attenuation(tf, 1 // 250u"nm", 1 // 200u"nm") isa AbstractFloat
            @test attenuation(tf, 250.0u"nm^-1", 200.0u"nm^-1") isa AbstractFloat

            if tf isa TF.RadialOTF
                @testset "`symmetry(otf)=Radial` interface" begin
                    @test attenuation(tf, 1 // 250u"nm") isa Number

                    c = 1 / 200u"nm"
                    @test attenuation(tf, c, 0u"nm^-1") == attenuation(tf, c) ≈
                          attenuation(tf, c / sqrt(10), 3c / sqrt(10)) ≈ attenuation(tf, c / sqrt(2), c / sqrt(2))

                    @test cutoff(tf) isa Frequency
                    @test cutoff(tf, 0.15) isa Frequency

                    ρ_max = cutoff(tf)
                    @test TF.insupport(tf, ρ_max / sqrt(2) / 2) == true
                    @test TF.insupport(tf, ρ_max / 2sqrt(2), ρ_max / 2sqrt(2)) == true
                    @test TF.insupport(tf, ρ_max / sqrt(10), 3ρ_max / 2sqrt(10)) == true
                end
            end
        end
        @testset "`LinearShiftInvariantTransferFunction` interface" begin
            A = SpatialArray(rand(Float64, 10, 10), 60u"nm")

            @test_broken conv(A, tf) isa SpatialArray
            @test_broken deconv(conv(tf, A), tf) isa SpatialArray
            # FIX: @test attenuation(Float32, tf, 1 // 250u"nm") isa Float32
            # FIX: @test attenuation(ComplexF32, tf, 1 // 250u"nm") isa ComplexF32
        end
    end
end

@testset "Sampled OTF" begin
    tf = CircularPupilOTF(488u"nm", 1.4, 0.3)
    s_img = SpatialArray(A, 32u"nm")

    ## Methods - Array generation
    @test otf(tf, 60u"nm", (512, 512)) isa Matrix
    @test otf(tf, s_img) isa Matrix
    # FIX: @test otf(ComplexF32, s_tf, (512, 512)) isa Matrix{ComplexF32}

    # NOTE: zeroth frequency is the greatest <26-08-24> 
    @test argmax(FFTView(otf(tf, 60u"nm", (512, 512)))) == CartesianIndex(0, 0)
    @test FFTView(otf(tf, 60u"nm", (512, 512)))[0, 0] == 1

    # FIX: using TransferFunctions: support
    # NOTE: The support calculation should match the generation of the array <26-08-24>
    # FIX: @test support(s_tf, img) isa BitArray
    # FIX: @test (otf(s_tf, (512, 512)) .> 0) == support(s_tf, (512, 512))
    # FIX: @test (otf(s_tf, (512, 512)) .>= 0.15) == support(s_tf, (512, 512), a=0.15)
    # FIX: @test (otf(s_tf_1, (512, 512)) .> 0) == support(s_tf_1, (512, 512))
    # FIX: @test (otf(s_tf_1, (512, 512)) .>= 0.15) == support(s_tf_1, (512, 512), a=0.15)
    # FIX: @test (otf(s_tf_2, (512, 512)) .> 0) == support(s_tf_2, (512, 512))
    # FIX: @test (otf(s_tf_2, (512, 512)) .>= 0.15) == support(s_tf_2, (512, 512), a=0.15)
    # FIX: @test count(support(s_tf, (512, 512), a=0.15)) < count(support(s_tf, (512, 512)))
    # FIX: @test all(otf(s_tf, (512, 512))[support(s_tf, (512, 512)).==false] .== 0)

    # FIX: using TransferFunctions: overlap
    # FIX: @test overlap(s_tf, s_tf, img) isa BitArray
    # FIX: @test overlap(s_tf, s_tf, (512, 512)) == support(s_tf, (512, 512))
    # FIX: @test overlap(s_tf, s_tf, (512, 512); a_1=0.15) == support(s_tf, (512, 512), a=0.15)
    # FIX: @test count(overlap(s_tf_1, s_tf, (512, 512))) < count(support(s_tf, (512, 512)))

    ## Non-methods - Array generation
    @test_throws MethodError otf(tf, 64u"nm", (512.1, 512.4))
end

@testset "CircularPupilOTF refractive index convention" begin
    λ, NA, n = 525u"nm", 1.4, 1.518
    vac = CircularPupilOTF(; λ_vac=λ, NA, curvature=0.3)
    med = CircularPupilOTF(; λ_med=λ / n, n, NA, curvature=0.3)

    # The labelled NA already contains the medium: kc = 2 NA / λ_vac = 2 NA / (n λ_med).
    @test cutoff(vac) ≈ 2NA / λ
    @test cutoff(med) ≈ cutoff(vac)
    @test cutoff(CircularPupilOTF(λ, NA, 0.3)) ≈ cutoff(vac)
    @test cutoff(vac, 0.1) ≈ cutoff(med, 0.1)
    @test attenuation(vac, cutoff(vac)) == 0
    @test attenuation(vac, 0.0u"nm^-1") ≈ 1

    @test_throws ArgumentError CircularPupilOTF(; NA, curvature=0.3)
    @test_throws ArgumentError CircularPupilOTF(; λ_vac=λ, λ_med=λ / n, NA, curvature=0.3)
    @test_throws ArgumentError CircularPupilOTF(; λ_vac=λ, n, NA, curvature=0.3)
    @test_throws ArgumentError CircularPupilOTF(; λ_med=λ / n, NA, curvature=0.3)
    @test_throws DomainError CircularPupilOTF(; λ_med=λ / n, n, NA=1.6, curvature=0.3) # NA > n
    @test_throws DomainError CircularPupilOTF(; λ_med=-λ, n, NA, curvature=0.3)
end
