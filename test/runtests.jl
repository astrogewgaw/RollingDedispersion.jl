using Test
using RollingDedispersion

# Reference implementation: the original row-by-row `circshift`.
function reference(I, fₕ, Δf, δt, dm)
    nf = size(I, 1)
    I′ = similar(I)
    for i ∈ axes(I, 1)
        f = fₕ - ((i - 1) * Δf / nf)
        ξ = round(Int, RollingDedispersion.𝓓 * dm * (f^-2 - fₕ^-2) / δt)
        I′[i, :] .= circshift(I[i, :], -ξ)
    end
    I′
end

# FRB 010724, the Lorimer burst: 2 s of Parkes data around the burst, at a DM
# of 375 pc cm⁻³. After its SIGPROC header come 2000 spectra of 96 channels of
# 3 MHz, highest first (centred at 1516.5 MHz), one every millisecond.
lorimer() = reshape(read(joinpath(@__DIR__, "data", "frb010724.fil"))[end-96*2000+1:end], 96, :)

@testset "RollingDedispersion.jl" begin
    @testset "FRB 010724, the Lorimer burst" begin
        data = lorimer()
        fₕ, Δf, δt, dm = 1516.5, 288.0, 1e-3, 375.0

        dedispersed = rolldd(data; fₕ = fₕ, Δf = Δf, δt = δt, dm = dm)
        ts = vec(sum(Int, dedispersed; dims = 1))
        # The burst peaks 0.689 s in, at 1516.5 MHz.
        @test argmax(ts) == 690
        @test maximum(ts) == 84

        @test dedispersed == rolldd(data, fₕ, Δf, δt, dm)
        @test dedispersed == rolldd(data, RollPlan(fₕ, Δf, 96, δt, dm))
        @test dedispersed == reference(data, fₕ, Δf, δt, dm)

        out = similar(data)
        @test rolldd!(out, data; fₕ = fₕ, Δf = Δf, δt = δt, dm = dm) === out
        @test out == dedispersed
        rolldd!(out, data, fₕ, Δf, δt, dm)
        @test (@allocated rolldd!(out, data, fₕ, Δf, δt, dm)) < 16 * 1024
    end

    @testset "Plans" begin
        I = rand(Float32, 64, 1000)
        plan = RollPlan(1500.0, 400.0, 64, 1e-3, 10.0)
        expected = reference(I, 1500.0, 400.0, 1e-3, 10.0)
        @test rolldd(I, plan) == expected
        @test rolldd!(similar(I), I, plan) == expected
        J = copy(I)
        @test rolldd!(J, plan) === J
        @test J == expected
        @test_throws DimensionMismatch rolldd(rand(Float32, 32, 1000), plan)
        @test_throws DimensionMismatch rolldd!(rand(Float32, 32, 1000), plan)
    end

    @testset "Matches reference ($T, $nf×$nt, dm=$dm)" for T ∈ (UInt8, Float32),
        (nf, nt) ∈ ((7, 13), (64, 1000), (512, 1 << 12)),
        dm ∈ (0.0, 10.0, 5000.0) # 5000 gives delays much larger than nt.

        I = rand(T, nf, nt)
        @test rolldd(I, 1500.0, 400.0, 1e-3, dm) == reference(I, 1500.0, 400.0, 1e-3, dm)
    end

    # Sizes ≥ 2¹⁶ elements take the threaded path; small dm gives many chunks,
    # large dm gives delays comparable to (or wrapping around) the time axis.
    @testset "In place ($T, $nf×$nt, dm=$dm)" for T ∈ (UInt8, Float32),
        (nf, nt) ∈ ((7, 13), (64, 1000), (512, 1 << 12), (256, 1 << 14)),
        dm ∈ (0.0, 0.5, 10.0, 5000.0)

        I = rand(T, nf, nt)
        expected = reference(I, 1500.0, 400.0, 1e-3, dm)
        J = copy(I)
        @test rolldd!(J, 1500.0, 400.0, 1e-3, dm) === J
        @test J == expected
        J = copy(I)
        @test rolldd!(J; fₕ=1500.0, Δf=400.0, δt=1e-3, dm=dm) == expected
    end

    @testset "In place, FRB 010724" begin
        data = lorimer()
        p = (1516.5, 288.0, 1e-3, 375.0)
        expected = rolldd(data, p...)
        @test rolldd!(copy(data), p...) == expected
    end

    @testset "Argument checks" begin
        I = rand(Float32, 8, 16)
        @test_throws DimensionMismatch rolldd!(similar(I, 8, 15), I, 1500.0, 400.0, 1e-3, 10.0)
        @test_throws ArgumentError rolldd!(I, I, 1500.0, 400.0, 1e-3, 10.0)
    end
end
