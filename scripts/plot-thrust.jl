# Run independently of the optimizer. Input is the CSV written by
# save_thrust_history or save_msjl_result. No interpolation between commands.
using CairoMakie, LinearAlgebra

function read_thrust_history(path)
    raw = readlines(path)
    length(raw) > 1 || throw(ArgumentError("empty thrust history"))
    headings = split(first(raw), ',')
    length(headings) >= 6 && headings[1:6] == ["start_s","end_s","Fx_N","Fy_N","Fz_N","magnitude_N"] ||
        throw(ArgumentError("unexpected thrust history header"))
    a = hcat([parse.(Float64, split(row, ',')) for row in raw[2:end]]...)
    size(a,1) == length(headings) && all(isfinite,a) ||
        throw(ArgumentError("missing or nonfinite thrust data"))
    t = [a[1,1]; a[2,:]]
    a[1,:] == t[1:end-1] && all(>(0), diff(t)) ||
        throw(ArgumentError("thrust intervals are not consecutive"))
    all(k -> isapprox(norm(a[3:5,k]), a[6,k]; rtol=1e-12), axes(a,2)) ||
        throw(ArgumentError("magnitude and thrust vector disagree"))
    # Convert seconds only for display. Retain the original knots.
    scale, unit = last(t) >= 2*86400 ? (86400, "d") :
                  last(t) >= 120 ? (60, "min") : (1, "s")
    return t ./ scale, a[[6,3,4,5],:], unit
end

function history_figure(t, series, unit, panels; slides=false)
    font = slides ? 18 : 10
    width = slides ? 900 : 504
    height = (slides ? 66 : 42) + length(panels)*(slides ? 112 : 80)
    fig = Figure(; size=(width,height), fontsize=font, figure_padding=(8,22,8,6))
    colors = ["#142E52", "#00736E", "#BD4E1B", "#624C9A"]
    labels = [L"\|\mathbf{F}\|,\ \mathrm{N}", L"F_x,\ \mathrm{N}",
              L"F_y,\ \mathrm{N}", L"F_z,\ \mathrm{N}"]
    xs = repeat(t, inner=2)[2:end-1]
    function nice_limit(x)
        iszero(x) && return 1.0
        base = 10.0^floor(log10(x))
        return base * first(k for k in (1,1.5,2,2.5,3,4,5,6,8,10) if k*base >= x*(1-1e-12))
    end
    # All signed components share one scale, including a near-zero normal force.
    lim = nice_limit(maximum(series[1,:]))
    tick = nice_limit((last(t)-first(t))/7)
    ticks = collect(first(t):tick:last(t)+1e-10*tick)
    right = last(t)
    if 0 < last(ticks)+tick-right < 0.04tick
        right = last(ticks)+tick
        push!(ticks,right)
    end
    for (row,i) in enumerate(panels)
        values = series[i,:]
        ax = Axis(fig[row,1]; ylabel=labels[i], xlabel="Elapsed time, $unit",
            # Never extrapolate tiny coast ticks across Makie's initial 0–1 range.
            # 惰行時の微小な目盛を初期表示範囲まで外挿するとメモリを使い切る。
            xminorticks=IntervalsBetween(5, false), yminorticks=IntervalsBetween(5, false),
            xminorgridvisible=true, yminorgridvisible=true,
            xminorgridstyle=:dot, yminorgridstyle=:dot,
            xminorgridcolor=(:black,0.14), yminorgridcolor=(:black,0.14),
            xgridcolor=(:black,0.18), ygridcolor=(:black,0.18),
            xgridwidth=0.4, ygridwidth=0.4, xminorgridwidth=0.3, yminorgridwidth=0.3,
            spinewidth=0.55, xticksize=3, yticksize=3,
            xticks=ticks, yticks=i==1 ? [0., lim/2, lim] : [-lim, 0., lim],
            ylabelcolor=colors[i], ylabelsize=font+1)
        row < length(panels) && hidexdecorations!(ax; grid=false, minorgrid=false, ticks=false)
        xlims!(ax, first(t), right)
        ylims!(ax, (i==1 ? -0.10 : -1.21)*lim, (i==1 ? 1.12 : 1.21)*lim)
        hlines!(ax, 0; color=(:black,0.5), linewidth=0.55)
        lines!(ax, xs, repeat(values,inner=2); color=colors[i],
               linewidth=slides ? 2.4 : 1.15, linecap=:butt)
    end
    rowgap!(fig.layout, slides ? 17 : 9)
    return fig
end

"""Render the magnitude and signed Cartesian components separately and together, preserving all switches."""
function plot_thrust_history(csv, directory; slides=false)
    t, series, unit = read_thrust_history(csv)
    mkpath(directory)
    with_theme(theme_latexfonts()) do
        n = size(series,2)
        panels_to_plot = [(1:4, "thrust-history", n), (1:1, "thrust-magnitude", n),
                          (2:4, "thrust-components", n), (2:2, "thrust-x", n),
                          (3:3, "thrust-y", n), (4:4, "thrust-z", n)]
        # Dense histories need a readable view of the individual switches.
        n > 1000 && push!(panels_to_plot, (1:4, "thrust-first-300", 300))
        for (panels, name, last_stage) in panels_to_plot
            fig = history_figure(t[1:last_stage+1], series[:,1:last_stage], unit, panels; slides)
            path = joinpath(directory, name)
            save(path*".pdf", fig; pt_per_unit=1)
            save(path*".png", fig; px_per_unit=slides ? 2 : 600/72)
        end
    end
    return directory
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 2 || throw(ArgumentError("usage: julia --project=. scripts/plot-thrust.jl thrust.csv FIGURE_DIRECTORY"))
    plot_thrust_history(ARGS...)
end
