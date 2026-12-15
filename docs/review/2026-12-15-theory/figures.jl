# Reuse the common trajectory and zero-order-hold thrust conventions.
# 既存の軌道図と区分一定の推力履歴図を再計算した CSV に適用する。
using CairoMakie, TOML
include(joinpath(@__DIR__, "..", "2026-12-12-phases", "figures.jl"))

function figures(out)
    assets = joinpath(dirname(out), "assets")
    mkpath(assets)
    csv = joinpath(out, "thrust.csv")
    history = TOML.parsefile(joinpath(out, "hddp-result.toml"))["history"]
    with_theme(theme_latexfonts()) do
        for slides in (false, true)
            fig = PhaseFigures.transfer(out, slides)
            if slides
                save(joinpath(assets, "orbit.png"), fig; px_per_unit = 2)
            else
                save(joinpath(assets, "orbit.pdf"), fig; pt_per_unit = 1)
                save(joinpath(assets, "orbit-600.png"), fig; px_per_unit = 600 / 72)
            end
        end
        t, series, unit = PhaseFigures.LegacyFigures.read_thrust_history(csv)
        for (panels, name) in ((1:1, "magnitude"), (2:4, "components"), (1:4, "thrust"))
            fig = PhaseFigures.LegacyFigures.history_figure(t, series, unit, panels)
            save(joinpath(assets, name * ".pdf"), fig; pt_per_unit = 1)
            save(joinpath(assets, name * "-600.png"), fig; px_per_unit = 600 / 72)
            if name == "thrust"
                slide = PhaseFigures.LegacyFigures.history_figure(t, series, unit, panels; slides = true)
                save(joinpath(assets, "thrust.png"), slide; px_per_unit = 2)
            end
        end
        fig = Figure(size = (620, 345), fontsize = 18)
        ax = PhaseFigures.axis(fig, "Scaled constraint norm, f"; xlabel = "Accepted updates",
            yscale = log10, xticks = 0:3, yticks = PhaseFigures.powerticks(-11:2:-1))
        limits!(ax, -.16, 3.16, 1e-11, .05)
        scatterlines!(ax, 0:length(history) - 1, getindex.(history, "f");
                      color = PhaseFigures.teal, markersize = 11, linewidth = 3)
        hlines!(ax, 1e-10; color = PhaseFigures.amber, linestyle = :dash, linewidth = 1.7)
        text!(ax, .08, 2e-10; text = "Tolerance", align = (:left, :bottom), color = PhaseFigures.amber)
        save(joinpath(assets, "residual.png"), fig; px_per_unit = 2)
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    figures(only(ARGS))
end
