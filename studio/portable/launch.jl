# Entrypoint in the unpacked Studio application.
VERSION >= v"1.12" || error("HDDP Studio requires Julia 1.12 or later. https://julialang.org/install/")
println("HDDP Studio   Julia ", VERSION)
println("パッケージを確認しています。初回はインターネットからダウンロードします。")
flush(stdout)
using Pkg
Pkg.activate(@__DIR__)
Pkg.instantiate(; allow_autoprecomp=false)
if "--test" in ARGS
    include("studio/test.jl")
else
    get!(ENV, "HDDP_STUDIO_BROWSER", "1")
    include("studio/start.jl")
end
