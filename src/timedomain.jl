# Methods on TimeDomainRadioData's `DynamicSpectrum`, which carries its own
# frequencies and sampling time. The channels are worked on highest frequency
# first, through a reversed view when `spec` stores them the other way, and the
# result keeps the storage order of `spec`. Delays are relative to the highest
# frequency, which becomes the result's `reffreq`; its DM is that of `spec` plus
# the DM rolled by.

"""
    RollPlan(spec::DynamicSpectrum, dm)

A [`RollPlan`](@ref) for the channels and sampling time of `spec`.
"""
function RollPlan(spec::DynamicSpectrum, dm::Real)
    return RollPlan(
        fhigh(spec), bandwidth(spec), nchans(spec), sampletime(spec), dm
    )
end

function highfirst(A::AbstractMatrix, spec::DynamicSpectrum)
    return spec.foff < 0 ? A : view(A, size(A, 1):-1:1, :)
end

function rolled(data, spec::DynamicSpectrum, plan::RollPlan)
    fₕ = fhigh(spec)
    spec.dm == 0 ||
        reffreq(spec) == fₕ ||
        throw(
        ArgumentError(
            "spec is already dedispersed, referenced to $(reffreq(spec)) MHz: rolling " *
                "it, referenced " *
                "to $fₕ MHz, would mix the two",
        ),
    )
    return DynamicSpectrum(
        data,
        spec.fch1,
        spec.foff,
        sampletime(spec),
        starttime(spec),
        spec.dm + plan.dm,
        info(spec),
        fₕ,
    )
end

"""
    rolldd(spec::DynamicSpectrum, dm) -> DynamicSpectrum
    rolldd(spec::DynamicSpectrum, plan::RollPlan) -> DynamicSpectrum

Dedisperse `spec` by a further `dm`, circularly shifting each channel by its
delay relative to the highest frequency. The result is at DM `dm(spec) + dm`,
referenced to the highest frequency (`reffreq`); `spec` must be at DM 0 or
already referenced there.
"""
rolldd(spec::DynamicSpectrum, dm::Real) = rolldd(spec, RollPlan(spec, dm))

function rolldd(spec::DynamicSpectrum, plan::RollPlan)
    out = similar(parent(spec))
    rolldd!(highfirst(out, spec), parent(descending(spec)), plan)
    return rolled(out, spec, plan)
end

"""
    rolldd!(spec::DynamicSpectrum, dm) -> DynamicSpectrum
    rolldd!(spec::DynamicSpectrum, plan::RollPlan) -> DynamicSpectrum

In-place version of `rolldd(spec, dm)`: overwrites the data of `spec`, and
returns them wrapped with the new DM and reference frequency. Use the returned
spectrum: `spec` itself still carries the old metadata.
"""
rolldd!(spec::DynamicSpectrum, dm::Real) = rolldd!(spec, RollPlan(spec, dm))

function rolldd!(spec::DynamicSpectrum, plan::RollPlan)
    out = rolled(parent(spec), spec, plan)       # check before overwriting
    rolldd!(parent(descending(spec)), plan)
    return out
end
