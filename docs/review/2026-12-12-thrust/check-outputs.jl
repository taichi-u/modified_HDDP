# Verify the saved files without using the dynamics, solver or plotting library.
module OutputReport
using TOML, Test, LinearAlgebra

const cases = (
    ("transfer-native", 40, 0.5, 9.8, 2000., .1, 1e-6),
    ("transfer-cartesian", 40, 0.5, 9.8, 2000., .1, 1e-6),
    ("msjl-native", 2, 0.5, 9.81, 2000., 100., 1e-7),
    ("msjl-cartesian", 2, 0.5, 9.81, 2000., 100., 1e-7),
    ("twobodysundman_traj_optimal103", 10000, 0.7, 9.8, 2000., 10., 1e-6),
    ("destiny_spiral_optimal203", 12000, 0.04, 9.8, 3000., 1., 1e-6))

function table(file)
    return permutedims(hcat((parse.(Float64,split(row,',')) for row in readlines(file)[2:end])...))
end

function check_case(root, name, n, T, g0, isp, scale, smoothing)
    folder = joinpath(root,name)
    long = n > 1000
    msjl = startswith(name,"msjl-")
    native = !endswith(name,"cartesian")
    summary = long ? TOML.parsefile(joinpath(root,"long-checks.toml"))[name]["optimized"] :
                     TOML.parsefile(joinpath(root,"checks.toml"))[name]
    @test summary["intervals"] == n
    @test summary["status"] == "solved"
    rows = table(joinpath(folder,"thrust.csv"))
    @test size(rows) == (n,9) && all(isfinite,rows)
    @test rows[1,1] == 0 && all(rows[:,2] .> rows[:,1])
    @test rows[2:end,1] == rows[1:end-1,2]
    @test rows[end,2]/86400 ≈ summary["days"]
    dt = rows[:,2]-rows[:,1]
    F = rows[:,3:5]
    mag, flow, used, predicted = eachcol(rows[:,6:9])
    @test maximum(abs,mag-norm.(eachrow(F))) < 1e-13
    @test maximum(mag) <= T+1e-13
    @test maximum(mag) ≈ summary[long ? "peak_N" : "max_thrust_N"]
    @test all(>=(0),used)
    @test maximum(abs,dt .* flow ./ (g0*isp)-predicted) < 1e-10
    @test maximum(abs,used-predicted) < 1e-9
    @test sum(used) ≈ summary["mass_used_kg"] atol=1e-9
    @test count(iszero,mag) == summary[long ? "coast_intervals" : "zero_thrust_intervals"]

    if msjl
        phase = only(TOML.parsefile(joinpath(folder,"iniguess001.toml"))["phase"])
        output = TOML.parsefile(joinpath(folder,"hddp-result.toml"))
        saved = output["thrust"]
        @test output["diagnostics"]["status"] == "solved"
        @test output["diagnostics"]["residual_inf_scaled"] == summary["residual_inf_scaled"]
        @test saved["elapsed_s"] == [0.;rows[:,2]]
        @test saved["magnitude_N"] == mag
        @test saved["mass_used_kg"] == used
        @test reduce(hcat,saved["components_N"])' == F
        # Both bundled inputs store physical components in component-major order.
        @test reshape(phase["control_fwd"],n,3) ≈ F atol=1e-13
        mass = last.(output["trajectory"]["state_by_node"])
        q = native ? reshape(phase["native_control_fwd"],4,n)' : nothing
    else
        phase = only(TOML.parsefile(joinpath(folder,"restart.toml"))["phase"])
        q = reduce(hcat,phase["control_fwd"])
        @test size(q) == (n,native ? 4 : 3)
        if !long
            state = table(joinpath(folder,"states.csv"))
            @test size(state) == (n+1,8)
            @test state[:,1] ≈ [0.;rows[:,2]]
            mass = state[:,end]
            iterations = readlines(joinpath(folder,"iterations.csv"))[2:end]
            @test length(iterations) == summary["iterations"]
            @test count(row->split(row,',')[2]=="true",iterations) == summary["accepted"]
            final = split(last(iterations),',')
            @test parse(Float64,final[3]) == summary["cost"]
            @test parse(Float64,final[4]) == summary["residual_inf_scaled"]
            @test !parse(Bool,final[2])
        end
    end
    if native
        @test all(t->0 <= t <= 1,q[:,1])
        @test maximum(norm,eachrow(q[:,2:4])) <= 1+8eps()
        @test maximum(abs,T .* q[:,1]-flow) < 1e-13
        @test maximum(abs,flow .* q[:,2:4]-F) < 1e-13
        off = iszero.(q[:,1])
        @test all(iszero,used[off]) && all(iszero,predicted[off])
        @test sum(used[off]) == summary["coast_loss_kg"] == 0.
        @test summary["stationarity_gap"] < 1e-10
    else
        @test maximum(abs,sqrt.(mag.^2 .+ smoothing*scale^2) - flow) < 1e-13
        if !msjl
            @test maximum(abs,scale .* q-F) < 1e-13
        end
    end
    if !long
        @test length(mass) == n+1
        @test maximum(abs,used+diff(mass)) < 1e-10
        @test last(mass) ≈ summary["final_mass_kg"]
    end
end

function check_outputs(root)
    @testset "Saved thrust, times, controls and mass balance" begin
        for params in cases
            @testset "$(first(params))" begin
                check_case(root,params...)
            end
        end
        limits = TOML.parsefile(joinpath(root,"limits.toml"))
        @test limits["coast"]["cartesian"]["coast_loss_kg"] ≈ 3600sqrt(1e-7)*100/(9.81*2000)
        @test limits["coast"]["magnitude_relaxed_direction"]["coast_loss_kg"] == 0.
        initial = TOML.parsefile(joinpath(root,"initial-checks.toml"))
        for example in values(initial)
            @test example["status"] == "solved"
            @test example["final_mass_difference_kg"] < 1e-4
            @test example["max_thrust_component_difference_N"] < 1e-3
        end
        methods = TOML.parsefile(joinpath(root,"methods.toml"))
        for run in ("msjl-restart","transfer-restart")
            @test methods[run]["status"] == "solved"
            @test methods[run]["accepted"] == 0
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 1 || throw(ArgumentError("pass the directory containing the six cases"))
    check_outputs(only(ARGS))
end

end
