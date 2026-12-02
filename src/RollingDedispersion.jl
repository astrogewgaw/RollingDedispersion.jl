module RollingDedispersion

export rolldd, rolldd!

const 𝓓 = 4.1488064239e3

"""
    delays(nf, nt, fₕ, Δf, δt, dm)

Per-channel dispersion delays, in samples, reduced modulo `nt`.
"""
function delays(nf, nt, fₕ, Δf, δt, dm)
    c = 𝓓 * dm / δt
    h = inv(fₕ)^2
    [mod(round(Int, c * (inv(fₕ - ((i - 1) * Δf / nf))^2 - h)), nt) for i ∈ 1:nf]
end

# Walk the output column by column: writes are contiguous, and each channel is
# read as a sequential stream. Columns are split between threads, so no two
# threads ever write to the same cache line.
function _rolldd!(I′, I, ξ, cols)
    nt = size(I, 2)
    @inbounds for t ∈ cols, i ∈ axes(I, 1)
        s = t + ξ[i]
        s > nt && (s -= nt)
        I′[i, t] = I[i, s]
    end
end

"""
    rolldd!(I′, I, fₕ, Δf, δt, dm)
    rolldd!(I′, I; fₕ, Δf, δt, dm)

Dedisperse the dynamic spectrum `I` (channels × time, highest frequency first)
into `I′`, circularly shifting each channel by its dispersion delay. Returns `I′`.
"""
function rolldd!(I′::AbstractMatrix, I::AbstractMatrix, fₕ, Δf, δt, dm)
    size(I′) == size(I) || throw(DimensionMismatch("output size $(size(I′)) ≠ input size $(size(I))"))
    I′ === I && throw(ArgumentError("rolldd! cannot work in place: pass a separate output array"))
    Base.require_one_based_indexing(I′, I)
    nf, nt = size(I)
    ξ = delays(nf, nt, fₕ, Δf, δt, dm)
    n = Threads.nthreads()
    if n == 1 || length(I) < 1 << 16
        _rolldd!(I′, I, ξ, 1:nt)
    else
        c = cld(nt, n)
        Threads.@threads :static for k ∈ 1:cld(nt, c)
            _rolldd!(I′, I, ξ, ((k-1)*c+1):min(k * c, nt))
        end
    end
    I′
end

rolldd!(I′::AbstractMatrix, I::AbstractMatrix; fₕ, Δf, δt, dm) = rolldd!(I′, I, fₕ, Δf, δt, dm)

# In-place kernel for the channels `rows`. Output column `t` reads column
# `t + ξᵢ`, which lies ahead of `t` and so has not been overwritten yet, unless
# it wraps around past the end: those reads come from `S`, a copy of the first
# `K` columns saved before anything was overwritten. Threads own disjoint sets
# of channels, so they never read what another thread has written.
function _rolldd_inplace!(I, ξ, S, rows)
    nt = size(I, 2)
    @inbounds for t ∈ 1:nt, i ∈ rows
        s = t + ξ[i]
        I[i, t] = s ≤ nt ? I[i, s] : S[i, s-nt]
    end
end

"""
    rolldd!(I, fₕ, Δf, δt, dm)
    rolldd!(I; fₕ, Δf, δt, dm)

Dedisperse the dynamic spectrum `I` in place. Returns `I`.

Needs scratch space of `size(I, 1) × K` elements, where `K` is the largest
delay in samples (so never more than one copy of `I`).
"""
function rolldd!(I::AbstractMatrix, fₕ, Δf, δt, dm)
    Base.require_one_based_indexing(I)
    nf, nt = size(I)
    ξ = delays(nf, nt, fₕ, Δf, δt, dm)
    K = maximum(ξ; init=0)
    K == 0 && return I
    S = I[:, 1:K]
    n = Threads.nthreads()
    if n == 1 || length(I) < 1 << 16
        _rolldd_inplace!(I, ξ, S, 1:nf)
    else
        w = cld(nf, n)
        Threads.@threads :static for k ∈ 1:cld(nf, w)
            _rolldd_inplace!(I, ξ, S, ((k-1)*w+1):min(k * w, nf))
        end
    end
    I
end

rolldd!(I::AbstractMatrix; fₕ, Δf, δt, dm) = rolldd!(I, fₕ, Δf, δt, dm)

"""
    rolldd(I, fₕ, Δf, δt, dm)
    rolldd(I; fₕ, Δf, δt, dm)

Out-of-place version of [`rolldd!`](@ref).
"""
rolldd(I::AbstractMatrix, fₕ, Δf, δt, dm) = rolldd!(similar(I), I, fₕ, Δf, δt, dm)
rolldd(I::AbstractMatrix; fₕ, Δf, δt, dm) = rolldd(I, fₕ, Δf, δt, dm)

end
