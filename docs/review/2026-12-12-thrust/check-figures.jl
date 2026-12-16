module CSVReport
using Test
include(joinpath(@__DIR__, "..", "..", "..", "scripts", "plot-thrust.jl"))

function check_figures(root)
    @testset "Thrust plots and time grids" begin
        for (folder,n,unit) in (("transfer-native",40,"d"), ("transfer-cartesian",40,"d"),
                                ("msjl-native",2,"min"), ("msjl-cartesian",2,"min"),
                                ("twobodysundman_traj_optimal103",10000,"d"),
                                ("destiny_spiral_optimal203",12000,"d"))
            path = joinpath(root,folder,"thrust.csv")
            t, F, label = read_thrust_history(path)
            @test size(F) == (4,n)
            @test length(t) == n+1
            @test all(>(0),diff(t))
            @test label == unit
            @test all(isapprox.(F[1,:],norm.(eachcol(F[2:4,:]));atol=1e-14))
            if folder == "transfer-native"
                @test t[end] ≈ 348.79
                @test findall(iszero,F[1,:]) == [7;18:33]
                @test all(F[2:3,1].>0) && all(F[2:3,end].<0)
            end
            dir = folder == "transfer-native" ? joinpath(root,"figures") : joinpath(root,folder,"figures")
            names = ["thrust-history","thrust-magnitude","thrust-components",
                     "thrust-x","thrust-y","thrust-z"]
            n>1000 && push!(names,"thrust-first-300")
            folder == "transfer-native" && push!(names,"transfer")
            for name in names
                @test read(joinpath(dir,name*".png"),8) == UInt8[137,80,78,71,13,10,26,10]
                @test String(read(joinpath(dir,name*".pdf"),5)) == "%PDF-"
            end
        end
        mktempdir() do dir
            path = joinpath(dir,"test.csv")
            header = "start_s,end_s,Fx_N,Fy_N,Fz_N,magnitude_N\n"
            write(path,header*"0,1,3,4,0,5\n")
            t,F,unit = read_thrust_history(path)
            @test t == [0.,1.] && unit == "s"
            @test F[:,1] == [5.,3.,4.,0.]
            for bad in ("0,1,3,4,0,4", "0,1,NaN,4,0,5", "0,0,0,0,0,0",
                        "0,1,3,4,0,5\n2,3,3,4,0,5", "0,1,3,4,0")
                write(path,header*bad*"\n")
                @test_throws ArgumentError read_thrust_history(path)
            end
            write(path,"invalid header\n0,1,3,4,0,5\n")
            @test_throws ArgumentError read_thrust_history(path)
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 1 || throw(ArgumentError("pass the directory containing all six cases and their figures"))
    check_figures(only(ARGS))
end

end
