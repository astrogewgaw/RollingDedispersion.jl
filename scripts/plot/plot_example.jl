# Regenerates assets/frb010724_rolldd.png, from the Lorimer burst in test/data.
#
#   julia --project=scripts/plot -e 'using Pkg; Pkg.instantiate()'
#   julia --project=scripts/plot scripts/plot/plot_example.jl
using CairoMakie
using RollingDedispersion

const ROOT = joinpath(@__DIR__, "..", "..")

# FRB 010724, the Lorimer burst: 2 s of Parkes data around the burst. After its
# SIGPROC header come 2000 spectra of 96 channels of 3 MHz, highest first
# (centred at 1516.5 MHz), one every millisecond.
data = read(joinpath(ROOT, "test", "data", "frb010724.fil"))
I = reshape(data[(end - 96 * 2000 + 1):end], 96, :)
fₕ, Δf, δt, dm = 1516.5, 288.0, 1.0e-3, 375.0

# The style shared by the example plots of every *Dedispersion.jl package.
const FG, BG, INK = colorant"#ebfb73", colorant"#271924", colorant"#80d584"
set_theme!(
    theme_dark();
    fonts = (; regular = "JetBrains Mono Regular", bold = "JetBrains Mono Bold"),
)
function styledaxis(pos; kw...)
    return Axis(
        pos;
        titlealign = :left,
        titlesize = 22,
        titlecolor = FG,
        xlabelfont = :bold,
        ylabelfont = :bold,
        xlabelsize = 20,
        ylabelsize = 20,
        xlabelcolor = INK,
        ylabelcolor = INK,
        xticklabelcolor = INK,
        yticklabelcolor = INK,
        backgroundcolor = BG,
        leftspinevisible = true,
        rightspinevisible = true,
        topspinevisible = true,
        bottomspinevisible = true,
        leftspinecolor = FG,
        rightspinecolor = FG,
        topspinecolor = FG,
        bottomspinecolor = FG,
        xgridcolor = (:white, 0.08),
        ygridcolor = (:white, 0.08),
        kw...,
    )
end
styledfigure() = Figure(; size = (750, 500), backgroundcolor = BG)
const COLORMAP = cgrad([BG, INK, FG])

# The dedispersed dynamic spectrum, each channel with its mean taken out, then
# averaged over 8 channels and 2 samples (the 1-bit samples alone are too noisy
# to show the burst), zoomed in on the 0.2 s around it.
I′ = rolldd(I, fₕ, Δf, δt, dm)
J = Float64.(I′) .- sum(I′; dims = 2) ./ size(I′, 2)
nc, ns = 8, 2
A = [
    sum(J[((c - 1) * nc + 1):(c * nc), ((s - 1) * ns + 1):(s * ns)]) / (nc * ns) for
        c in 1:(size(J, 1) ÷ nc), s in 1:(size(J, 2) ÷ ns)
]
f = [fₕ - ((c - 1) * nc + (nc - 1) / 2) * Δf / size(J, 1) for c in axes(A, 1)]
t = ((0:(size(A, 2) - 1)) .* ns .+ (ns - 1) / 2) .* δt
zoom = findall(x -> 0.59 ≤ x ≤ 0.79, t)
t, A = t[zoom], A[:, zoom]
lim = maximum(abs, A)

fig = styledfigure()
ax = styledaxis(
    fig[1, 1];
    title = "FRB 010724, via RollingDedispersion.jl",
    xlabel = "Time (in s)",
    ylabel = "Frequency (in MHz)",
)
hm = heatmap!(
    ax,
    t,
    reverse(f),
    reverse(A; dims = 1)';
    colormap = COLORMAP,
    colorrange = (-lim, lim),
)
Colorbar(
    fig[1, 2],
    hm;
    label = "Flux (in arb. units)",
    labelcolor = INK,
    labelfont = :bold,
    ticklabelcolor = INK,
    spinewidth = 0,
)
save(joinpath(ROOT, "assets", "frb010724_rolldd.png"), fig; px_per_unit = 3)
