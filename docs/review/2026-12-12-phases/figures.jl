# Julia 1.12, CairoMakie. Run after check-phases.jl from the repository root.
# Both data and integration directions stay chronological on every time axis.
module PhaseFigures
using CairoMakie, LinearAlgebra, Printf, TOML
module LegacyFigures
include(joinpath(@__DIR__,"..","2026-12-12-thrust","figures.jl"))
end
const navy="#14385A"
const teal="#00766F"
const amber="#B5441A"
const purple="#604897"

function axis(fig, label; kwargs...)
    Axis(fig[1,1];ylabel=label,xminorticks=IntervalsBetween(5),
         yminorticks=IntervalsBetween(5), xminorgridvisible=true,yminorgridvisible=true,
         xminorgridstyle=:dot,yminorgridstyle=:dot,xminorgridcolor=(:black,0.13),
         yminorgridcolor=(:black,0.13),xgridcolor=(:black,0.20),ygridcolor=(:black,0.20),
         xgridwidth=.5,ygridwidth=.5,xminorgridwidth=.3,yminorgridwidth=.3,
         spinewidth=.65,xticksize=3,yticksize=3,kwargs...)
end

function transfer(dir,slides)
    path=joinpath(dir,"states.csv")
    fig=LegacyFigures.transfer_figure(path,joinpath(dir,"thrust.csv");slides)
    ax=only(fig.content)
    t,x,y=parse.(Float64,split(readlines(path)[22],',')[1:3])
    x/=1e8
    y/=1e8
    scale=slides ? 1.9 : 1.15
    lines!(ax,[x-.49,x-.04],[y,y];color=purple,linewidth=.85scale)
    scatter!(ax,[x],[y];marker=:diamond,markersize=9scale,
             color=purple,strokewidth=.55scale,strokecolor=:white)
    text!(ax,x-.52,y;text=@sprintf("Match point\n(%.3f d)",t/86400),
          align=(:right,:center),fontsize=slides ? 18 : 10,color=purple)
    return fig
end

function mass(dir,slides)
    a=hcat([parse.(Float64,split(row,',')) for row in readlines(joinpath(dir,"states.csv"))[2:end]]...)
    t,m=a[1,:]./86400,a[8,:]
    fig=Figure(;size=slides ? (702,392) : (456,255),fontsize=slides ? 20 : 10)
    ax=axis(fig,L"m,\ \mathrm{kg}";xlabel="Elapsed time, d", xticks=0:50:350,yticks=600:100:1000)
    limits!(ax,-4,354,550,1050)
    scale=slides ? 2. : 1.
    lines!(ax,t[1:21],m[1:21];color=navy,linewidth=1.5scale)
    lines!(ax,t[21:end],m[21:end];color=teal,linewidth=1.5scale)
    vlines!(ax,t[21];color=purple,linewidth=.85scale,linestyle=:dash)
    for (i,dx,dy,c,align) in ((1,9,0,navy,:left),(21,9,38,purple,:left),(41,-9,-21,teal,:right))
        scatter!(ax,[t[i]],[m[i]];color=c,markersize=5.7scale)
        text!(ax,t[i]+dx,m[i]+dy;text=@sprintf("%.3f",m[i]),color=c,align=(align,:center))
    end
    return fig
end

powerticks(exponents)=(10. .^ exponents, [rich("10",superscript(replace(string(i),"-"=>"−"))) for i in exponents])

function convergence(dir,slides)
    trace=TOML.parsefile(joinpath(dir,"hddp-result.toml"))["history"]
    fig=Figure(;size=slides ? (690,395) : (456,255),fontsize=slides ? 19 : 10)
    ax=axis(fig,"Scaled residual";xlabel="Iteration",yscale=log10,xticks=[1,5,10,15,20,25,30],
            yticks=powerticks(-12:2:2))
    limits!(ax,.7,30.3,1e-12,100.)
    scale=slides ? 2. : 1.15
    for (key,caption,c,mark,limit) in (("phase_constraint","Feasibility",teal,:circle,1e-9),
                 ("stationarity_gap","Stationarity",amber,:rect,1e-8))
        series=trace[key]
        k=series["iteration"]
        v=series["value"]
        all(>(0.),v) || error("expected strictly positive residuals")
        hlines!(ax,limit;linewidth=.65scale,color=c,linestyle=:dash)
        scatterlines!(ax,k,v;label=caption,color=c,marker=mark,markersize=3.1scale,linewidth=1.1scale)
    end
    axislegend(ax;position=:lb,orientation=:horizontal,framevisible=false,padding=1,margin=(9,0,2,0))
    return fig
end

function duration(results,slides)
    sample=TOML.parsefile(joinpath(results,"analytic.toml"))
    cost(t)=.5t+(t-4)^2+(t-5)^2
    fig=Figure(;size=slides ? (680,377) : (456,251),fontsize=slides ? 19 : 10)
    ax=axis(fig,"Objective";xlabel="Duration, s",xticks=3.5:.25:5.25,yticks=2.5:.5:4.5)
    limits!(ax,3.47,5.28,2.42,4.43)
    scale=slides ? 2. : 1.
    t=3.5:.005:5.25
    lines!(ax,t,cost.(t);color=navy,linewidth=1.35scale)
    vlines!(ax,4.1;linestyle=:dash,color=amber,linewidth=.9scale)
    for (key,c,align,dx,dy) in (("free",teal,(:left,:center),.025,-.10),
                               ("bounded",amber,(:left,:bottom),.045,.43))
        data=sample["duration-forward-"*key]
        x,y=data["time_s"],data["cost"]
        scatter!(ax,[x],[y];color=c,markersize=6scale)
        text!(ax,x+dx,y+dy;text=@sprintf("%.3f s",x),color=c,align)
    end
    return fig
end

function rk4(results,slides)
    replay=TOML.parsefile(joinpath(results,"transfer.toml"))["rk4"]
    n=sort(parse.(Int,collect(keys(replay))))
    errors=[replay[string(k)]["final_position_km"] for k in n]
    fig=Figure(;size=slides ? (700,386) : (456,252),fontsize=slides ? 19 : 10)
    ax=axis(fig,"Final position difference, km";xlabel="RK4 steps per thrust interval",
            xscale=log10,yscale=log10,xticks=(n,string.(n)),yticks=powerticks(-6:2:6))
    limits!(ax,.8,310,1e-6,2e5)
    scale=slides ? 2. : 1.
    scatterlines!(ax,n,errors;color=teal,marker=:circle,markersize=5.7scale,linewidth=1.2scale)
    text!(ax,n[end]*.76,errors[end]*1.0;text=@sprintf("%.1f mm",1e6*errors[end]),
          color=navy,align=(:right,:center))
    return fig
end

function coast_errors(dir,slides)
    report=TOML.parsefile(joinpath(dir,"orbit.toml"))
    fig=Figure(;size=slides ? (681,376) : (456,250),fontsize=slides ? 19 : 10)
    ax=axis(fig,"Position error, mm";xlabel="Elapsed time, s",
            xticks=0:1000:5000,yticks=0:.02:.10,ytickformat="{:.2f}")
    limits!(ax,-65,5150,-.004,.104)
    scale=slides ? 2. : 1.15
    for (name,label,color,marker) in (("backward","Backward",amber,:rect),("forward","Forward",teal,:circle))
        v=1e3 .* report[name]["position_errors_m"]
        t=range(0,report["period_s"]/2,length=length(v))
        scatterlines!(ax,t,v;label,color,marker,markersize=3.1scale,linewidth=1.15scale)
    end
    axislegend(ax;position=:lt,orientation=:horizontal,framevisible=false,padding=2,margin=(5,0,0,2))
    return fig
end

function angular_limits(dir,slides)
    data=TOML.parsefile(joinpath(dir,"radius-bounds.toml"))
    fig=Figure(;size=slides ? (1100,362) : (635,212),fontsize=slides ? 19 : 10.5)
    factor=slides ? 1.7 : 1.
    for (i,case,ymax,cap,label) in (
            (1,"twobodysundman_traj_iniguess001",48,"target_radius_km","Sundman 001"),
            (2,"destiny_spiral_iniguess001",33,"minimum_radius_km","Spiral 001"))
        item=data[case]["4"]
        radii=item["radius_envelope_km"]./1000
        boundary=item[cap]/1000
        k=item["completed_intervals"]
        ax=Axis(fig[1,i];xlabel="Completed intervals",ylabel="Radius, 1000 km",
             title=label,titlealign=:left,titlesize=slides ? 21 : 12,
             xticks=0:10:40,yticks=0:(i==1 ? 10 : 5):ymax,
             xminorgridvisible=true,yminorgridvisible=true,
             xminorticks=IntervalsBetween(5),yminorticks=IntervalsBetween(5),
             xminorgridcolor=(:black,.12),yminorgridcolor=(:black,.12),
             xminorgridstyle=:dot,yminorgridstyle=:dot,xgridcolor=(:black,.2),ygridcolor=(:black,.2),
             xgridwidth=.5,ygridwidth=.5,xminorgridwidth=.3,yminorgridwidth=.3,spinewidth=.65)
        limits!(ax,-1,41.5,0,ymax)
        hlines!(ax,boundary;linewidth=factor,linestyle=:dash,color=amber)
        text!(ax,i==1 ? 1 : 15,boundary+.6;
            text=(i==1 ? "Target" : "Threshold")*@sprintf("  %.3f",boundary),
            color=amber,align=(:left,:bottom))
        lines!(ax,0:40,radii;linewidth=1.5factor,color=teal)
        y=radii[k+1]
        scatter!(ax,[k],[y];markersize=5.6factor,color=teal)
        text!(ax,k-1,y;text=@sprintf("Upper bound  %.3f",y),color=teal,
            align=(:right,i==1 ? :center : :top),offset=(0,i==1 ? 0 : -3factor))
    end
    return fig
end

function save_panel(root,assets,name,make,source)
    println("Drawing ",name)
    flush(stdout)
    fig=make(source,false)
    save(joinpath(root,name*".pdf"),fig;pt_per_unit=1)
    save(joinpath(root,name*".png"),fig;px_per_unit=600/72)
    save(joinpath(assets,name*".png"),make(source,true);px_per_unit=2)
end

function run(dir; assets=joinpath(dir,"assets"))
    transfer_dir=joinpath(dir,"transfer")
    plots=joinpath(transfer_dir,"figures")
    mkpath(assets)
    mkpath(plots)
    with_theme(theme_latexfonts()) do
        for (name,make,root) in (("transfer",transfer,transfer_dir),("mass",mass,transfer_dir),
                ("convergence",convergence,transfer_dir),("duration",duration,dir),("rk4",rk4,dir))
            save_panel(plots,assets,name,make,root)
        end
        if isfile(joinpath(dir,"orbit.toml"))
            save_panel(dir,assets,"orbit",coast_errors,dir)
        end
        if isfile(joinpath(dir,"radius-bounds.toml"))
            save_panel(dir,assets,"radius-bounds",angular_limits,dir)
        end
        t,series,unit=LegacyFigures.read_thrust_history(joinpath(transfer_dir,"thrust.csv"))
        for (name,panels) in (("thrust-magnitude",1:1),("thrust-components",2:4),("thrust-history",1:4))
            fig=LegacyFigures.history_figure(t,series,unit,panels;slides=true)
            save(joinpath(assets,name*".png"),fig;px_per_unit=2)
        end
    end
    for case in ("result","result-native","transfer","free")
        root=joinpath(dir,case)
        case=="free" && !isdir(root) && continue
        LegacyFigures.plot_thrust_history(joinpath(root,"thrust.csv"),joinpath(root,"figures"))
    end
end

if abspath(PROGRAM_FILE)==@__FILE__
    run(only(ARGS))
end
end
