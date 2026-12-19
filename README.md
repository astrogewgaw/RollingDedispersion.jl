<div align="center">
<h1><code>RollingDedispersion.jl</code></h1>
<h4><i>Rolling dedispersion, in Julia.</i></h4>
<br/>

![License][license]
![GitHub Stars][stars]
[![Gitmoji Badge][gitmoji_badge]][gitmoji]
[![CI][ci_badge]][ci]
[![Coverage][coverage_badge]][coverage]
[![Code Style: Blue][blue_badge]][blue]
[![Code Style: Runic][runic_badge]][runic]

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

# Read the data from a filterbank file, skipping its header: here, the 2000
# samples of 96 channels of the Lorimer burst, in test/data.
data = read("frb010724.fil")
data = reshape(data[end-96*2000+1:end], 96, :)

# Out of place: returns a new, dedispersed dynamic spectrum. The arguments are
# fₕ (MHz), Δf (MHz), δt (s) and the DM, as in every *Dedispersion.jl package.
dedispersed = rolldd(data, 1516.5, 288.0, 1e-3, 375.0)

# Into an existing array, so that repeated calls do not allocate.
out = similar(data)
rolldd!(out, data, 1516.5, 288.0, 1e-3, 375.0)

# In place: overwrites `data` with the dedispersed dynamic spectrum.
rolldd!(data, 1516.5, 288.0, 1e-3, 375.0)

# Sum over frequency to get the dedispersed time series.
ts = vec(sum(Float64, dedispersed; dims=1))
```

To dedisperse many dynamic spectra with the same parameters, compute the delays once, in a `RollPlan`, as in the sibling packages:

```julia
plan = RollPlan(1516.5, 288.0, 96, 1e-3, 375.0)  # fₕ, Δf, nf, δt, dm
dedispersed = rolldd(data, plan)
rolldd!(out, data, plan)
rolldd!(data, plan)
```

The in-place version only needs scratch space for as many samples as the largest dispersion delay, rather than a full copy of the data. This is most useful for large dynamic spectra whose dispersion sweep is short compared to their length. When memory is not a concern, writing into a separate array is usually a little faster.

All functions are multithreaded. To use more than one thread, start Julia with, for instance, `julia --threads=auto`.

## Example

Here is the dynamic spectrum of **FRB 010724**, the [**Lorimer burst**](https://doi.org/10.1126/science.1147532), dedispersed by `RollingDedispersion.jl` at its DM of 375 pc cm$^{-3}$. Each channel has had its mean taken out, and the 1-bit samples are averaged over 8 channels and 2 samples, zoomed in on the 0.2 s around the burst:

<br/>

![Plot: Dedispersed dynamic spectrum of FRB 010724 via RollingDedispersion.jl](./assets/frb010724_rolldd.png)

The data are 2 seconds around the burst from beam 7 of the Parkes multibeam receiver, which recorded 96 channels of 3 MHz, from 1230 to 1518 MHz, with 1-bit samples every millisecond. The burst saturated the digitisers in beam 6, the brightest, so beam 7 is used instead. The data come from the [**Parkes archival FRB data**](https://dmc.datacentral.org.au/dataset/parkes-frbs-archival-data) released by Evan Keane, and are included in this package, whose tests also run on them, as a SIGPROC filterbank file [**here**](./test/data/frb010724.fil):

```julia
using RollingDedispersion

# Skip the SIGPROC header: the data are 2000 samples of 96 8-bit channels.
data = read("test/data/frb010724.fil")
I = reshape(data[end-96*2000+1:end], 96, :)
I′ = rolldd(I, 1516.5, 288.0, 1e-3, 375.0)        # the dedispersed dynamic spectrum
ts = vec(sum(Int, I′; dims = 1))                   # its time series, peaking 0.689 s in
```

The plot can be made again with [**this script**](./scripts/plot/plot_example.jl):

```bash
julia --project=scripts/plot -e 'using Pkg; Pkg.instantiate()'
julia --project=scripts/plot scripts/plot/plot_example.jl
```

</div>

[gitmoji]: https://gitmoji.dev
[presto]: https://github.com/scottransom/presto
[gitmoji_badge]: https://img.shields.io/badge/gitmoji-%20😜%20😍-FFDD67.svg?style=for-the-badge
[stars]: https://img.shields.io/github/stars/astrogewgaw/RollingDedispersion.jl?style=for-the-badge
[license]: https://img.shields.io/github/license/astrogewgaw/RollingDedispersion.jl?style=for-the-badge
[ci]: https://github.com/astrogewgaw/RollingDedispersion.jl/actions/workflows/CI.yml
[ci_badge]: https://img.shields.io/github/actions/workflow/status/astrogewgaw/RollingDedispersion.jl/CI.yml?branch=main&label=CI&style=for-the-badge
[coverage]: https://codecov.io/gh/astrogewgaw/RollingDedispersion.jl
[coverage_badge]: https://img.shields.io/codecov/c/github/astrogewgaw/RollingDedispersion.jl?style=for-the-badge
[blue]: https://github.com/JuliaDiff/BlueStyle
[blue_badge]: https://img.shields.io/badge/code%20style-blue-4495d1.svg?style=for-the-badge
[runic]: https://github.com/fredrikekre/Runic.jl
[runic_badge]: https://img.shields.io/badge/code_style-%E1%9A%B1%E1%9A%A2%E1%9A%BE%E1%9B%81%E1%9A%B2-black?style=for-the-badge
