# The 40-stage example is Sun-centered. Its input does not specify an
# epoch or reference plane, so retain the input axes and use elapsed days.
using CairoMakie, LinearAlgebra, Printf

function transfer_figure(states, thrust; slides=false)
    a = hcat([parse.(Float64,split(row,',')) for row in readlines(states)[2:end]]...)
    b = hcat([parse.(Float64,split(row,',')) for row in readlines(thrust)[2:end]]...)
    size(a) == (8,41) && size(b,2) == 40 || error("expected the 40-stage example")
    a[1,1:40] ≈ b[1,:] && a[1,2:41] ≈ b[2,:] || error("state and thrust epochs differ")
    times = a[1,:] ./ 86400
    unit = 1e8
    x, y = a[2,:] ./ unit, a[3,:] ./ unit
    # Interpolate between integration nodes using position and velocity,
    # retaining the actual knots, event states and segment durations.
    function at(k,s)
        h = a[1,k+1]-a[1,k]
        return ((1-3s^2+2s^3)*a[2:3,k]+(3s^2-2s^3)*a[2:3,k+1] +
               h*(s*(1-s)^2*a[5:6,k]+s^2*(s-1)*a[5:6,k+1])) / unit
    end
    width = slides ? 690 : 504
    scale = slides ? 2.0 : 1.2
    font = slides ? 18 : 10
    fig = Figure(; size=(width,round(Int,1.11width)), fontsize=font, figure_padding=5)
    ax = Axis(fig[1,1]; aspect=DataAspect(), xlabel=L"x,\ 10^8\ \mathrm{km}",
        ylabel=L"y,\ 10^8\ \mathrm{km}", xticks=-1.5:.5:1.5, yticks=-1.5:.5:2.5,
        xminorticks=IntervalsBetween(5), yminorticks=IntervalsBetween(5),
        xminorgridvisible=true, yminorgridvisible=true, xminorgridstyle=:dot, yminorgridstyle=:dot,
        xminorgridcolor=(:black,0.14), yminorgridcolor=(:black,0.14),
        xgridcolor=(:black,0.20), ygridcolor=(:black,0.20),
        xgridwidth=0.4, ygridwidth=0.4, xminorgridwidth=0.3, yminorgridwidth=0.3,
        spinewidth=0.55, xticksize=3, yticksize=3)
    limits!(ax,-1.92,1.77,-1.62,2.48)
    for k in axes(b,2)
        points = [Point2f(at(k,s)...) for s in 0:.05:1]
        firing = !iszero(b[6,k])
        lines!(ax,points; color=firing ? "#174880" : "#00827A",
               linewidth=1.25scale, linestyle=firing ? :solid : :dash)
    end
    # One arrow for each firing interval, at its midpoint. A projected
    # thrust of one newton corresponds to 0.52 × 10^8 km on the page.
    index = findall(>(0),b[6,:])
    pos = [Point2f(at(k,.5)...) for k in index]
    vecs = [Vec2f((.52*b[3:4,k])...) for k in index]
    arrows2d!(ax,pos,vecs; color="#C2372F",shaftwidth=.68scale,tipwidth=3.25scale,
              tiplength=3.75scale,minshaftlength=0)
    scatter!(ax,[0.],[0.];markersize=5scale,color="#111827")
    text!(ax,.06,.04;text="Sun",align=(:left,:bottom),fontsize=font)
    for (k,dx,dy,label) in ((1,.11,.38,"Departure"),(41,.16,-.50,"Arrival"))
        text!(ax,x[k]+dx,y[k]+dy;text=@sprintf("%s\n(%.2f d)",label,times[k]),
              align=(:left,:center),fontsize=font,color="#102E4A")
        lines!(ax,[x[k],x[k]+(k==1 ? 0 : -.015)],[y[k],y[k]+dy*.94];color=:black,linewidth=.55scale)
        scatter!(ax,[x[k]],[y[k]];markersize=5scale,color=:white,strokewidth=.8scale,strokecolor=:black)
    end
    for i in 2:size(b,2)
        if iszero(b[6,i]) != iszero(b[6,i-1])
            scatter!(ax,[x[i]],[y[i]];markersize=3.8scale,color=:white,
                strokewidth=.65scale,strokecolor="#102E4A")
        end
    end
    # Open arrowheads indicate prograde motion, distinct from thrust.
    for k in (4,13,23,30)
        tangent = normalize(at(k,.7)-at(k,.3))
        normal = [-tangent[2],tangent[1]]
        c = at(k,.5) - .09normal
        points = [Point2f((c-.093tangent+.046normal)...), Point2f(c...),
                  Point2f((c-.093tangent-.046normal)...)]
        lines!(ax,points;linewidth=.9scale,color="#102E4A")
    end
    return fig
end

function plot_transfer(dir,out; slides=false)
    mkpath(out)
    with_theme(theme_latexfonts()) do
        fig = transfer_figure(joinpath(dir,"states.csv"),joinpath(dir,"thrust.csv"); slides)
        save(joinpath(out,"transfer.pdf"),fig;pt_per_unit=1)
        save(joinpath(out,"transfer.png"),fig;px_per_unit=slides ? 2 : 600/72)
    end
end
include(joinpath(@__DIR__, "..", "..", "..", "scripts", "plot-thrust.jl"))
function make_figures(root, assets=joinpath(root,"assets"))
    transfer = joinpath(root,"transfer-native")
    figures = joinpath(root,"figures")
    plot_transfer(transfer,figures)
    plot_thrust_history(joinpath(transfer,"thrust.csv"),figures)
    for folder in ("transfer-cartesian","msjl-native","msjl-cartesian",
                   "twobodysundman_traj_optimal103","destiny_spiral_optimal203")
        file = joinpath(root,folder,"thrust.csv")
        isfile(file) && plot_thrust_history(file,joinpath(root,folder,"figures"))
    end
    # Use larger text on the slides and keep the publication files separate.
    mkpath(assets)
    with_theme(theme_latexfonts()) do
        fig = transfer_figure(joinpath(transfer,"states.csv"),joinpath(transfer,"thrust.csv"); slides=true)
        save(joinpath(assets,"transfer.png"),fig;px_per_unit=2)
        for (name,folder,panels,last_stage) in (
                ("thrust-magnitude","transfer-native",1:1,40),
                ("thrust-components","transfer-native",2:4,40),
                ("thrust-history","transfer-native",1:4,40),
                ("msjl","msjl-native",1:4,2),
                ("sundman","twobodysundman_traj_optimal103",1:4,300),
                ("spiral","destiny_spiral_optimal203",1:4,300))
            file = joinpath(root,folder,"thrust.csv")
            isfile(file) || continue
            t, series, unit = read_thrust_history(file)
            fig = history_figure(t[1:last_stage+1],series[:,1:last_stage],unit,panels;slides=true)
            save(joinpath(assets,name*".png"),fig;px_per_unit=2)
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    1 <= length(ARGS) <= 2 || throw(ArgumentError("pass the results directory and optional asset directory"))
    make_figures(ARGS...)
end
