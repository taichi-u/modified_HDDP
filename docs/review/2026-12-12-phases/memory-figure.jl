# Compare the archived before and final measurements in decimal MB.
module AllocationFigure
using CairoMakie, Printf, TOML

function allocation_chart(dir, slides)
    before,after=[TOML.parsefile(joinpath(dir,path*".toml")) for path in ("before","final")]
    cases=["replay-12000","replay-10000","solve-two-40","dual-12000"]
    labels=["Spiral, 12 000","Sundman, 10 000","2 iterations, 40","Projection, 12 000"]
    ratio=[100 * after[k]["allocated_bytes"]/before[k]["allocated_bytes"] for k in cases]
    fig=Figure(;size=slides ? (720,382) : (460,251),fontsize=slides ? 20 : 10)
    scale=slides ? 1.75 : 1.
    ax=Axis(fig[1,1];xlabel="Allocation relative to baseline, %",
        yticks=(1:4,reverse(labels)),xticks=0:20:100,
        xminorticks=IntervalsBetween(4), xminorgridvisible=true,xminorgridstyle=:dot,
        xminorgridcolor=(:black,.13),xgridcolor=(:black,.22),ygridvisible=false,
        xgridwidth=.5,xminorgridwidth=.3,spinewidth=.65,xticksize=3,yticksize=3)
    for i in 1:4
        j=5-i
        lines!(ax,[ratio[i],100.],[j,j];color="#9BB2C1",linewidth=1.4scale)
        scatter!(ax,[100.],[j];marker=:rect,color="#14385A",markersize=6scale)
        scatter!(ax,[ratio[i]],[j];color="#00766F",markersize=7scale)
        text!(ax,ratio[i]+1.6,j+.065;text=@sprintf("%.1f%%",ratio[i]),
              align=(:left,:bottom),color="#00766F",fontsize=slides ? 18 : 10)
    end
    limits!(ax,-2,104,.46,4.58)
    return fig
end

function run(dir, assets)
    mkpath(assets)
    with_theme(theme_latexfonts()) do
        fig=allocation_chart(dir,false)
        save(joinpath(dir,"allocation.pdf"),fig;pt_per_unit=1)
        save(joinpath(dir,"allocation.png"),fig;px_per_unit=600/72)
        save(joinpath(assets,"allocation.png"),allocation_chart(dir,true);px_per_unit=2)
    end
end

if abspath(PROGRAM_FILE)==@__FILE__
    length(ARGS)==2 || error("pass the measurement directory and the asset directory")
    run(ARGS...)
end
end
