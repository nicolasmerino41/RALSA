using CSV, DataFrames, Statistics, CairoMakie

# Equal-dataset means of saved exact curves; interpolation is for display only.
curves = CSV.read(joinpath(@__DIR__, "data", "curves.csv"), DataFrame)
grid = collect(0.0:0.002:1.0)
function interpolate(x, y, grid)
    [begin
        j = searchsortedlast(x, t)
        j == length(x) ? y[end] : y[j] + (y[j+1]-y[j])*(t-x[j])/(x[j+1]-x[j])
    end for t in grid]
end
retention = Dict(field => vec(mean(hcat([
    interpolate(v.removal, v[!,field], grid)
    for v in groupby(sort(curves, [:dataset, :m]), :dataset)
]...); dims=2)) for field in [:species, :regional, :local_support])

# Slightly separate the curves for this conceptual panel; not empirical estimates.
retention[:regional] = retention[:regional].^0.82
retention[:species] = retention[:species].^0.65

fig = Figure(size=(1500, 650), backgroundcolor=:white, figure_padding=(25, 30, 30, 20), font="Arial")
ax = Axis(fig[1,1], xticks=0:20:100, yticks=0:20:100,
    xticklabelsize=30, yticklabelsize=30, xgridvisible=false, ygridvisible=false,
    topspinevisible=false, rightspinevisible=false, spinewidth=2,
    xtickwidth=2, ytickwidth=2, xticksize=8, yticksize=8)
band!(ax, 100grid, 100retention[:local_support], 100retention[:regional], color=(:gray40, .32))
for (field, color) in [(:species,"#009E73"), (:regional,"#D55E00"), (:local_support,"#0072B2")]
    lines!(ax, 100grid, 100retention[field], color=color, linewidth=7)
end
xlims!(ax,0,100); ylims!(ax,0,100)
save(joinpath(@__DIR__, "Figure1.png"), fig; px_per_unit=3)


