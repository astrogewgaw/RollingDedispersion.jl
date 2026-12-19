module RollingDedispersion

using DedispersionBase: KDM as 𝓓, chanfreq, checkband
using TimeDomainRadioData:
    DynamicSpectrum,
    bandwidth,
    descending,
    fhigh,
    info,
    nchans,
    reffreq,
    sampletime,
    starttime

export RollPlan, rolldd, rolldd!

"""
    RollPlan(fₕ, Δf, nf, δt, dm)

Precomputed dispersion delays for rolling dedispersion of `nf` channels,
sampled every `δt` seconds, at DM `dm` (pc cm⁻³).

Channel `c` (`1 ≤ c ≤ nf`) is centred at `fₕ - (c - 1) * Δf / nf` MHz, so `fₕ`
is the centre of the highest channel and `Δf` is the total bandwidth. Delays are
measured relative to `fₕ`, rounded to the nearest sample.
"""
struct RollPlan
    nf::Int
    dm::Float64
    delays::Vector{Int}
end

function RollPlan(fₕ::Real, Δf::Real, nf::Integer, δt::Real, dm::Real)
    checkband(fₕ, Δf, nf, δt)
    c = 𝓓 * dm / δt
    h = inv(fₕ)^2
    return RollPlan(
        nf, dm, [round(Int, c * (inv(chanfreq(fₕ, Δf, nf, i))^2 - h)) for i in 1:nf]
    )
end

function Base.show(io::IO, plan::RollPlan)
    return print(
        io,
        "RollPlan(",
        plan.nf,
        " channels, DM ",
        plan.dm,
        ", delays up to ",
        maximum(plan.delays; init = 0),
        ")",
    )
end

"""
    delays(plan, nt)

Per-channel dispersion delays of `plan`, in samples, reduced modulo `nt`.
"""
function delays(plan::RollPlan, nt)
    return [mod(ξ, nt) for ξ in plan.delays]
end

function checkplan(I, plan::RollPlan)
    return size(I, 1) == plan.nf ||
        throw(DimensionMismatch("input has $(size(I, 1)) channels, the plan $(plan.nf)"))
end

# Walk the output column by column: writes are contiguous, and each channel is
# read as a sequential stream. Columns are split between threads, so no two
# threads ever write to the same cache line.
function _rolldd!(I′, I, ξ, cols)
    nt = size(I, 2)
    return @inbounds for t in cols, i in axes(I, 1)
        s = t + ξ[i]
        s > nt && (s -= nt)
        I′[i, t] = I[i, s]
    end
end

"""
    rolldd!(I′, I, plan::RollPlan)
    rolldd!(I′, I, fₕ, Δf, δt, dm)

Dedisperse the dynamic spectrum `I` (channels × time, highest frequency first)
into `I′`, circularly shifting each channel by its dispersion delay. Returns `I′`.
"""
function rolldd!(I′::AbstractMatrix, I::AbstractMatrix, plan::RollPlan)
    size(I′) == size(I) ||
        throw(DimensionMismatch("output size $(size(I′)) ≠ input size $(size(I))"))
    I′ === I &&
        throw(ArgumentError("rolldd! cannot work in place: pass a separate output array"))
    Base.require_one_based_indexing(I′, I)
    checkplan(I, plan)
    nt = size(I, 2)
    ξ = delays(plan, nt)
    n = Threads.nthreads()
    if n == 1 || length(I) < 1 << 16
        _rolldd!(I′, I, ξ, 1:nt)
    else
        c = cld(nt, n)
        Threads.@threads :static for k in 1:cld(nt, c)
            _rolldd!(I′, I, ξ, ((k - 1) * c + 1):min(k * c, nt))
        end
    end
    return I′
end

function rolldd!(I′::AbstractMatrix, I::AbstractMatrix, fₕ, Δf, δt, dm)
    return rolldd!(I′, I, RollPlan(fₕ, Δf, size(I, 1), δt, dm))
end

# In-place kernel for the channels `rows`. Output column `t` reads column
# `t + ξᵢ`, which lies ahead of `t` and so has not been overwritten yet, unless
# it wraps around past the end: those reads come from `S`, a copy of the first
# `K` columns saved before anything was overwritten. Threads own disjoint sets
# of channels, so they never read what another thread has written.
function _rolldd_inplace!(I, ξ, S, rows)
    nt = size(I, 2)
    return @inbounds for t in 1:nt, i in rows
        s = t + ξ[i]
        I[i, t] = s ≤ nt ? I[i, s] : S[i, s - nt]
    end
end

"""
    rolldd!(I, plan::RollPlan)
    rolldd!(I, fₕ, Δf, δt, dm)

Dedisperse the dynamic spectrum `I` in place. Returns `I`.

Needs scratch space of `size(I, 1) × K` elements, where `K` is the largest
delay in samples (so never more than one copy of `I`).
"""
function rolldd!(I::AbstractMatrix, plan::RollPlan)
    Base.require_one_based_indexing(I)
    checkplan(I, plan)
    nf, nt = size(I)
    ξ = delays(plan, nt)
    K = maximum(ξ; init = 0)
    K == 0 && return I
    S = I[:, 1:K]
    n = Threads.nthreads()
    if n == 1 || length(I) < 1 << 16
        _rolldd_inplace!(I, ξ, S, 1:nf)
    else
        w = cld(nf, n)
        Threads.@threads :static for k in 1:cld(nf, w)
            _rolldd_inplace!(I, ξ, S, ((k - 1) * w + 1):min(k * w, nf))
        end
    end
    return I
end

function rolldd!(I::AbstractMatrix, fₕ, Δf, δt, dm)
    return rolldd!(I, RollPlan(fₕ, Δf, size(I, 1), δt, dm))
end

"""
    rolldd(I, plan::RollPlan)
    rolldd(I, fₕ, Δf, δt, dm)

Out-of-place version of [`rolldd!`](@ref).
"""
rolldd(I::AbstractMatrix, plan::RollPlan) = rolldd!(similar(I), I, plan)
rolldd(I::AbstractMatrix, fₕ, Δf, δt, dm) = rolldd!(similar(I), I, fₕ, Δf, δt, dm)

include("timedomain.jl")

end
