# Recompute the first-order optimality gap from two saved solutions without
# importing the solver, its derivatives, or its ODE library. These are the
# two fixed-time cases in check.jl, not a general TOML configuration reader.
module StationarityCheck
using LinearAlgebra, Test, TOML

function problem(root, name)
    folder = joinpath(root, name)
    # Both examples use 10^8 km and 10^6 s as their distance and time units.
    # The transfer uses 1 kg as its mass unit and the MSJL case uses 1000 kg.
    if name == "transfer-native"
        p = only(TOML.parsefile(joinpath(folder, "restart.toml"))["phase"])
        x = p["state_node"]
        target = [-172682023., 176959469., 7948912., -16.427384, -14.860506, .0921486] ./
                 [1e8, 1e8, 1e8, 100., 100., 100.]
        q = permutedims(reduce(hcat, p["control_fwd"]))
        λ = p["lagrange_multiplier"]
        duration, force, exhaust = 753386.4/1e6, 5., .196
    elseif name == "msjl-native"
        p = only(TOML.parsefile(joinpath(folder, "iniguess001.toml"))["phase"])
        supplement = TOML.parsefile(joinpath(folder, "hddp-result.toml"))
        scale = [1e8, 1e8, 1e8, 100., 100., 100., 1000.]
        x = p["state_node"] ./ scale
        target = supplement["target_rv"] ./ scale[1:6]
        q = reshape(p["native_control_fwd"], 4, :)
        λ = supplement["lagrange_multiplier"]
        duration, force, exhaust = 1800/1e6, .005, .1962
    else
        throw(ArgumentError("unknown example"))
    end
    z = vcat(q[1:1,:], q[1:1,:] .* q[2:4,:])
    return (; x, target, z, λ, duration, force, exhaust)
end

# Analytic continuation of the real dynamics. norm(r), abs2 and conjugate
# transposes would discard or change the imaginary part of the perturbation.
@inline function rate(x, u, force, exhaust)
    r2 = x[1]^2 + x[2]^2 + x[3]^2
    a = -(132712440041.9393/1e12) / (r2 * sqrt(r2))
    b = force/x[7]
    return (x[4], x[5], x[6], a*x[1]+b*u[2], a*x[2]+b*u[3], a*x[3]+b*u[4],
            -force*u[1]/exhaust)
end

# Repropagate the full path for each scalar input using fixed-step RK4.
function terminal(p, n, column, h)
    x = ntuple(i -> complex(p.x[i]), 7)
    compensation = ntuple(_ -> 0.0 + 0.0im, 7)
    dt = p.duration/n
    for k in axes(p.z,2)
        u = ntuple(i -> complex(p.z[i,k], 4(k-1)+i == column ? h : 0.0), 4)
        for _ in 1:n
            a = rate(x, u, p.force, p.exhaust)
            b = rate(x .+ (dt/2) .* a, u, p.force, p.exhaust)
            c = rate(x .+ (dt/2) .* b, u, p.force, p.exhaust)
            d = rate(x .+ dt .* c, u, p.force, p.exhaust)
            dx = (dt/6) .* (a .+ 2 .* b .+ 2 .* c .+ d) .- compensation
            next = x .+ dx
            compensation = (next .- x) .- dx
            x = next
        end
    end
    return x
end

# The minimum of a linear function over the truncated cone is attained at
# coast or full throttle with the direction opposite to its vector gradient.
function gap(z, g)
    return sum(axes(z,2)) do k
        coast_or_burn = min(0., g[1,k] - norm(g[2:4,k]))
        max(0., dot(g[:,k], z[:,k]) - coast_or_burn)
    end
end

function assess(p, n; h=1e-20)
    g, wrong = similar(p.z), similar(p.z)
    cost_weights = [10.,10.,10.,100.,100.,100.]
    for i in eachindex(g)
        x = terminal(p, n, i, h)
        r = collect(x[1:6]) .- p.target
        J = -.05*x[7] + sum(cost_weights .* r.^2)
        linear = sum(p.λ .* r)
        g[i] = imag(J+linear)/h
        wrong[i] = imag(J-linear)/h
    end
    x0 = terminal(p, n, 0, 0.)
    residual = maximum(abs(real(x0[i])-p.target[i]) for i in 1:6)
    return (; residual, gradient=g, gap=gap(p.z,g), reversed=gap(p.z,wrong))
end

function check(root)
    expected = TOML.parsefile(joinpath(root, "checks.toml"))
    @testset "Complex-step stationarity" verbose=true begin
        for (name, stages, n) in (("msjl-native",2,16), ("transfer-native",40,256))
            @testset "$name" begin
                p = problem(root, name)
                @test size(p.z) == (4, stages)
                @test all(v -> norm(v[2:4]) <= v[1]+1e-14 && 0 <= v[1] <= 1, eachcol(p.z))
                coarse = assess(p, n÷2)
                fine = assess(p, n)
                alternate = assess(p, n; h=1e-16)
                saved = expected[name]["stationarity_gap"]
                change = maximum(abs, fine.gradient - coarse.gradient)
                println(name, "  saved=", saved, "  independent=", fine.gap,
                        "  max gradient change=", change, "  reversed=", fine.reversed)
                @test fine.residual < 1e-10
                @test change < 2e-11
                @test maximum(abs, alternate.gradient - fine.gradient) < 1e-12
                @test fine.gap < 1e-10
                @test abs(fine.gap - saved) < 1e-11
                @test fine.reversed > 1e-8
            end
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) <= 1 || throw(ArgumentError("pass the results directory or no arguments"))
    check(isempty(ARGS) ? joinpath(@__DIR__, "results") : only(ARGS))
end
end
