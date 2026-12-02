<div align="center">
<h1><code>RollingDedispersion.jl</code></h1>
<h4><i>Rolling dedispersion, in Julia.</i></h4>
<br/>

![License][license]
![GitHub Stars][stars]
[![Gitmoji Badge][gitmoji_badge]][gitmoji]

<br/>
</div>

<div align="justify">

Install it by typing and running:

```bash
] add RollingDedispersion
```

in the Julia REPL.

## Usage

`RollingDedispersion.jl` takes a dynamic spectrum, and returns another, dedispersed dynamic spectrum. The data must be a matrix of shape `(channels, samples)`, with the highest frequency channel first, which is the usual layout of a filterbank file. Each channel is circularly shifted (rolled) by its dispersion delay. The parameters are:

- `fₕ`: the frequency of the highest channel, in MHz,
- `Δf`: the bandwidth, in MHz,
- `δt`: the sampling time, in seconds, and
- `dm`: the dispersion measure, in pc cm$^{-3}$.

Each function accepts them either as keywords or, in this order, as positional arguments.

```julia
using RollingDedispersion

# Read the data from a filterbank file, skipping its 360-byte header.
data = open("frb.fil") do f
    seek(f, 360)
    reshape(read(f), 128, :)
end

# Out of place: returns a new, dedispersed dynamic spectrum.
dedispersed = rolldd(data; fₕ=498.4375, Δf=200.0, δt=1.31072e-3, dm=1000.0)

# The same, with positional arguments.
dedispersed = rolldd(data, 498.4375, 200.0, 1.31072e-3, 1000.0)

# Into an existing array, so that repeated calls do not allocate.
out = similar(data)
rolldd!(out, data; fₕ=498.4375, Δf=200.0, δt=1.31072e-3, dm=1000.0)

# In place: overwrites `data` with the dedispersed dynamic spectrum.
rolldd!(data; fₕ=498.4375, Δf=200.0, δt=1.31072e-3, dm=1000.0)

# Sum over frequency to get the dedispersed time series.
ts = vec(sum(Float64, dedispersed; dims=1))
```

To dedisperse many dynamic spectra with the same parameters, compute the delays once, in a `RollPlan`, as in the sibling packages:

```julia
plan = RollPlan(498.4375, 200.0, 128, 1.31072e-3, 1000.0)  # fₕ, Δf, nf, δt, dm
dedispersed = rolldd(data, plan)
rolldd!(out, data, plan)
rolldd!(data, plan)
```

The in-place version only needs scratch space for as many samples as the largest dispersion delay, rather than a full copy of the data. This is most useful for large dynamic spectra whose dispersion sweep is short compared to their length. When memory is not a concern, writing into a separate array is usually a little faster.

All functions are multithreaded. To use more than one thread, start Julia with, for instance, `julia --threads=auto`.

## Example

Here is an example, obtained via `RollingDedispersion.jl`, from 30 seconds of simulated FRB data. The FRB has a DM of 1000 pc cm$^{-3}$, and an arrival time of 5 seconds:

<br/>

![Plot: Example dedispersed data via RollingDedispersion.jl](./assets/example.png)

The simulation was carried out using the [**`simulateSearch`**](https://bitbucket.csiro.au/projects/PSRSOFT/repos/simulatesearch/browse) library, and is included in this package as a part of its testing suite [**here**](./test/data/frb.fil).

</div>

[gitmoji]: https://gitmoji.dev
[presto]: https://github.com/scottransom/presto
[gitmoji_badge]: https://img.shields.io/badge/gitmoji-%20😜%20😍-FFDD67.svg?style=for-the-badge
[stars]: https://img.shields.io/github/stars/astrogewgaw/RollingDedispersion.jl?style=for-the-badge
[license]: https://img.shields.io/github/license/astrogewgaw/RollingDedispersion.jl?style=for-the-badge
