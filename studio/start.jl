# Run the web dependencies and HDDP from their respective project environments.
Threads.nthreads() >= 2 || error("julia --project=studio --threads=2 studio/start.jl")
println("HDDP と Studio を読み込んでいます。初回は数分かかります。")
using HTTP, JSON
pushfirst!(LOAD_PATH, dirname(@__DIR__))
using LinearAlgebra
BLAS.set_num_threads(1)
include("server.jl")

function bind_studio()
    if haskey(ENV,"HDDP_STUDIO_PORT")
        port = parse(Int,ENV["HDDP_STUDIO_PORT"])
        1 <= port <= 65535 || error("HDDP_STUDIO_PORT は 1～65535 で指定してください")
        return port, listen_studio(port)
    end
    for port in 8771:8780
        try
            return port, listen_studio(port)
        catch err
            err isa Base.IOError && err.code == Base.UV_EADDRINUSE || rethrow()
        end
    end
    error("8771～8780 を使用できません。HDDP_STUDIO_PORT を指定してください。")
end

function open_studio(url)
    cmd = Sys.iswindows() ? `rundll32.exe url.dll,FileProtocolHandler $url` :
          Sys.isapple() ? `open $url` : `xdg-open $url`
    try
        run(cmd)
    catch err
        err isa InterruptException && rethrow()
        @warn "ブラウザで $url を開いてください。"
    end
end

port, server = bind_studio()
try
    url = "http://127.0.0.1:$port/"
    println("HDDP Studio   $url   (Ctrl+C で終了)")
    flush(stdout)
    get(ENV, "HDDP_STUDIO_BROWSER", "0") == "1" && open_studio(url)
    wait(server)
finally
    close(server)
end
