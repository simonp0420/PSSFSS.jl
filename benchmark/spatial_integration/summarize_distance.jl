include("paired.jl")

function distance_report(io,dir)
    files = ("distance_28","large_distance_28","distance_8","distance_1")
    data = reduce(vcat,[rows(joinpath(dir,"$file.csv")) for file in files])
    meta = only(unique((r.reference,r.pgf,r.zint,r.julia,r.cpu) for r in data))
    println(io,"# G2 versus G4 distance calculation\n")
    println(io,"Julia $(meta[4]), $(meta[5]), one BLAS thread. PGF blobs G2 `$(meta[1])` and G4 `$(meta[2])`. Both use Zint `$(meta[3])`.\n")
    println(io,"Medians in ms, six alternating pairs per row. Speedup is the ratio of medians. Wins count the pairs in which G4 took less time. Spatial times in full fills come from the solver log. See [method](../README.md#distance-calculation).")
    for mode in ("direct","full")
        direct = mode=="direct"
        println(io,direct ? "\n## Direct integration\n" : "\n## Fresh matrix fills\n")
        extra = direct ? "" : " Spatial G2 | Spatial G4 |"
        println(io,"| Threads | Case | G2 | G4 | Speedup | Wins |",extra)
        println(io,"|---:|:---|---:|---:|---:|---:|",direct ? "" : "---:|---:|")
        keys = unique((r.threads,r.case) for r in data if r.mode==mode)
        @assert length(keys)==(direct ? 26 : 28)
        wins = 0
        for (nt,name) in keys
            group = filter(r->r.case==name && r.threads==nt && r.mode==mode,data)
            p = paired(group,("G2","G4"))
            wins += p.wins
            @printf(io,"| %s | %s | %.3f | %.3f | %.3f× | %d/6 |",nt,name,p.x,p.y,p.speed,p.wins)
            if !direct
                @printf(io," %.3f | %.3f |",mid(p.a,:spatial_ms),mid(p.g,:spatial_ms))
            end
            println(io)
        end
        println(io,"\nG4 won $wins of $(6length(keys)) pairs.")
    end
end
if abspath(PROGRAM_FILE)==@__FILE__
    dir = only(ARGS)
    path = joinpath(dir,"distance.md")
    ispath(path) && error("Choose a new report directory")
    write(path,sprint(distance_report,dir))
end
