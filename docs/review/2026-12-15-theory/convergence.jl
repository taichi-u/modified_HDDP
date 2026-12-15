# Standalone vector plot of all sweep checks, including rejections.
# 棄却・最終判定も含めた全反復の最大絶対残差を対数軸で描く。
using TOML

function convergence(input, output)
    doc = TOML.parsefile(input)
    log = doc["history"]["phase_constraint"]
    k, r = log["iteration"], log["value"]
    tol = doc["solver"]["tol_feasible"]
    @assert length(k) == length(r) && all(x -> 1e-13 <= x <= 1e-5, r)
    x(i) = round(84 + 518 * (i - first(k)) / (last(k) - first(k)); digits = 2)
    y(v) = round(58 + 32 * (-5 - log10(v)); digits = 2)
    points = join(["$(x(i)),$(y(v))" for (i, v) in zip(k, r)], " ")
    open(output, "w") do io
        println(io, """<svg xmlns="http://www.w3.org/2000/svg" width="628" height="390" viewBox="0 0 628 390">
        <title>Maximum absolute terminal residual by HDDP sweep</title>
        <rect width="628" height="390" fill="white"/>
        <g font-family="Segoe UI, sans-serif" font-size="19" fill="#17334b">
        <text x="84" y="30" font-size="22" font-weight="600">Scaled terminal residual ‖ψ‖∞</text>""")
        for (j, label) in zip(5:2:13, ["10⁻⁵", "10⁻⁷", "10⁻⁹", "10⁻¹¹", "10⁻¹³"])
            h = y(10.0^-j)
            println(io, """<path d="M84,$h H602" stroke="#c5d4d8"/>
            <text text-anchor="end" x="72" y="$(h + 6)">$label</text>""")
        end
        for i in [first(k); 10:10:last(k); last(k)]
            println(io, """<text text-anchor="middle" x="$(x(i))" y="341">$i</text>""")
        end
        h = y(tol)
        println(io, """<path d="M84,58 V314 H602" stroke="#16334d" fill="none"/>
        <path d="M84,$h H602" stroke="#ad5815" stroke-width="2.5" stroke-dasharray="8 5"/>
        <text x="100" y="$(h-9)" fill="#924705">Tolerance</text>
        <polyline points="$points" stroke="#006f70" fill="none" stroke-width="3.5" stroke-linejoin="round"/>
        <circle cx="$(x(last(k)))" cy="$(y(last(r)))" r="5" fill="#006f70"/>
        <text x="340" y="378" text-anchor="middle" font-size="22">HDDP sweep</text>
        </g></svg>""")
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    convergence(joinpath(@__DIR__, "native", "hddp-result.toml"), joinpath(@__DIR__, "assets", "native.svg"))
end
