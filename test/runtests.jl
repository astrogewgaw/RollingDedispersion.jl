using Aqua
using Test
using RollingDedispersion
using TimeDomainRadioData

# Reference implementation: the original row-by-row `circshift`.
function reference(I, fₕ, Δf, δt, dm)
    nf = size(I, 1)
    I′ = similar(I)
    for i in axes(I, 1)
        f = fₕ - ((i - 1) * Δf / nf)
        ξ = round(Int, RollingDedispersion.𝓓 * dm * (f^-2 - fₕ^-2) / δt)
        I′[i, :] .= circshift(I[i, :], -ξ)
    end
    return I′
end

# FRB 010724, the Lorimer burst: 2 s of Parkes data around the burst, at a DM
# of 375 pc cm⁻³. After its SIGPROC header come 2000 spectra of 96 channels of
# 3 MHz, highest first (centred at 1516.5 MHz), one every millisecond.
function lorimer()
    return reshape(
        read(joinpath(@__DIR__, "data", "frb010724.fil"))[(end - 96 * 2000 + 1):end],
        96,
        :,
    )
end

@testset "RollingDedispersion.jl" begin
    @testset "FRB 010724, the Lorimer burst" begin
        data = lorimer()
        fₕ, Δf, δt, dm = 1516.5, 288.0, 1.0e-3, 375.0

        dedispersed = rolldd(data, fₕ, Δf, δt, dm)
        ts = vec(sum(Int, dedispersed; dims = 1))
        # The burst peaks 0.689 s in, at 1516.5 MHz.
        @test argmax(ts) == 690
        @test maximum(ts) == 84

        @test dedispersed == rolldd(data, fₕ, Δf, δt, dm)
        @test dedispersed == rolldd(data, RollPlan(fₕ, Δf, 96, δt, dm))
        @test dedispersed == reference(data, fₕ, Δf, δt, dm)

        out = similar(data)
        @test rolldd!(out, data, fₕ, Δf, δt, dm) === out
        @test out == dedispersed
        rolldd!(out, data, fₕ, Δf, δt, dm)
        @test (@allocated rolldd!(out, data, fₕ, Δf, δt, dm)) < 16 * 1024
    end

    @testset "Plans" begin
        I = rand(Float32, 64, 1000)
        plan = RollPlan(1500.0, 400.0, 64, 1.0e-3, 10.0)
        expected = reference(I, 1500.0, 400.0, 1.0e-3, 10.0)
        @test rolldd(I, plan) == expected
        @test rolldd!(similar(I), I, plan) == expected
        J = copy(I)
        @test rolldd!(J, plan) === J
        @test J == expected
        @test_throws DimensionMismatch rolldd(rand(Float32, 32, 1000), plan)
        @test_throws DimensionMismatch rolldd!(rand(Float32, 32, 1000), plan)
    end

    @testset "Matches reference ($T, $nf×$nt, dm=$dm)" for T in (UInt8, Float32),
            (nf, nt) in ((7, 13), (64, 1000), (512, 1 << 12)),
            dm in (0.0, 10.0, 5000.0)  # 5000 gives delays much larger than nt.

        I = rand(T, nf, nt)
        @test rolldd(I, 1500.0, 400.0, 1.0e-3, dm) ==
            reference(I, 1500.0, 400.0, 1.0e-3, dm)
    end

    # Sizes ≥ 2¹⁶ elements take the threaded path; small dm gives many chunks,
    # large dm gives delays comparable to (or wrapping around) the time axis.
    @testset "In place ($T, $nf×$nt, dm=$dm)" for T in (UInt8, Float32),
            (nf, nt) in ((7, 13), (64, 1000), (512, 1 << 12), (256, 1 << 14)),
            dm in (0.0, 0.5, 10.0, 5000.0)

        I = rand(T, nf, nt)
        expected = reference(I, 1500.0, 400.0, 1.0e-3, dm)
        J = copy(I)
        @test rolldd!(J, 1500.0, 400.0, 1.0e-3, dm) === J
        @test J == expected
        J = copy(I)
        @test rolldd!(J, 1500.0, 400.0, 1.0e-3, dm) == expected
    end

    @testset "In place, FRB 010724" begin
        data = lorimer()
        p = (1516.5, 288.0, 1.0e-3, 375.0)
        expected = rolldd(data, p...)
        @test rolldd!(copy(data), p...) == expected
    end

    @testset "Argument checks" begin
        I = rand(Float32, 8, 16)
        @test_throws DimensionMismatch rolldd!(
            similar(I, 8, 15), I, 1500.0, 400.0, 1.0e-3, 10.0
        )
        @test_throws ArgumentError rolldd!(I, I, 1500.0, 400.0, 1.0e-3, 10.0)
    end

    @testset "TimeDomainRadioData" begin
        I = lorimer()
        spec = DynamicSpectrum(
            I;
            fch1 = 1516.5,
            foff = -3.0,
            tsamp = 1.0e-3,
            tstart = 52133.0,
            info = ObservationInfo(source = "FRB 010724"),
        )
        @test RollPlan(spec, 375.0).delays ==
            RollPlan(1516.5, 288.0, 96, 1.0e-3, 375.0).delays

        r = rolldd(spec, 375.0)
        @test r isa DynamicSpectrum{UInt8}
        @test parent(r) == rolldd(I, 1516.5, 288.0, 1.0e-3, 375.0)
        @test (dm(r), reffreq(r), r.fch1, r.foff) == (375.0, 1516.5, 1516.5, -3.0)
        @test (sampletime(r), starttime(r), source(r)) ==
            (1.0e-3, 52133.0, "FRB 010724")
        @test argmax(timeseries(r)) == 690
        @test parent(rolldd(spec, RollPlan(spec, 375.0))) == parent(r)

        # DMs add up, as long as the reference frequency is the same.
        @test dm(rolldd(rolldd(spec, 200.0), 175.0)) == 375.0
        other = DynamicSpectrum(
            I; fch1 = 1516.5, foff = -3.0, tsamp = 1.0e-3, dm = 10, fref = 1400
        )
        @test_throws ArgumentError rolldd(other, 5.0)
        K = copy(I)
        @test_throws ArgumentError rolldd!(
            DynamicSpectrum(
                K; fch1 = 1516.5, foff = -3.0, tsamp = 1.0e-3, dm = 10, fref = 1400
            ),
            5.0,
        )
        @test K == I                                    # refused before overwriting

        # A band stored lowest frequency first gives the same result, in its own order.
        up = DynamicSpectrum(
            reverse(I; dims = 1); fch1 = 1231.5, foff = 3.0, tsamp = 1.0e-3
        )
        ru = rolldd(up, 375.0)
        @test (ru.fch1, ru.foff, reffreq(ru)) == (1231.5, 3.0, 1516.5)
        @test parent(ru) == reverse(parent(r); dims = 1)

        # In place: the data are overwritten, and the returned spectrum says so.
        J = copy(I)
        s = DynamicSpectrum(J; fch1 = 1516.5, foff = -3.0, tsamp = 1.0e-3)
        r! = rolldd!(s, 375.0)
        @test parent(r!) === J && J == parent(r)
        @test dm(r!) == 375.0 && dm(s) == 0.0
        J = reverse(I; dims = 1)
        rolldd!(DynamicSpectrum(J; fch1 = 1231.5, foff = 3.0, tsamp = 1.0e-3), 375.0)
        @test J == parent(ru)
    end

    @testset "Aqua" begin
        Aqua.test_all(RollingDedispersion)
    end
end
