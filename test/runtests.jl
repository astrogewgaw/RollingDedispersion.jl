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

@testset "RollingDedispersion.jl" begin
    @testset "Simulated FRB" begin
        open(joinpath(@__DIR__, "data", "frb.fil")) do s
            seek(s, 360)
            data = Array{UInt8}(read(s))
            data = reshape(data, 128, :)

            Δf = 200.0
            dm = 1000.0
            fₕ = 498.4375
            δt = 1.31072e-3

            dedispersed = RollingDedispersion.rolldd(
                data;
                fₕ=fₕ,
                Δf=Δf,
                δt=δt,
                dm=dm,
            )

            nt = size(dedispersed, 2)
            t = range(0.0, nt * δt, nt)
            ts = sum(Float64, dedispersed, dims=1)'[:, 1]

            @test argmax(ts) == 3898
            @test maximum(ts) ≈ 28366.0
            @test t[argmax(ts)] ≈ 5.0 atol = 0.25

            @test dedispersed == rolldd(data, fₕ, Δf, δt, dm)
            @test dedispersed == reference(data, fₕ, Δf, δt, dm)

            out = similar(data)
            @test rolldd!(out, data; fₕ=fₕ, Δf=Δf, δt=δt, dm=dm) === out
            @test out == dedispersed
            rolldd!(out, data, fₕ, Δf, δt, dm)
            @test (@allocated rolldd!(out, data, fₕ, Δf, δt, dm)) < 16 * 1024
        end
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

    @testset "In place, simulated FRB" begin
        open(joinpath(@__DIR__, "data", "frb.fil")) do s
            seek(s, 360)
            data = reshape(Array{UInt8}(read(s)), 128, :)
            p = (498.4375, 200.0, 1.31072e-3, 1000.0)
            expected = rolldd(data, p...)
            @test rolldd!(copy(data), p...) == expected
        end
    end

    @testset "Argument checks" begin
        I = rand(Float32, 8, 16)
        @test_throws DimensionMismatch rolldd!(similar(I, 8, 15), I, 1500.0, 400.0, 1e-3, 10.0)
        @test_throws ArgumentError rolldd!(I, I, 1500.0, 400.0, 1e-3, 10.0)
    end
end
