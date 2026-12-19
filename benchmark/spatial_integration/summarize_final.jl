include("paired.jl")

function final_report(io,dir)
    fills = reduce(vcat,[rows(joinpath(dir,"$f.csv")) for f in
                        ("a_g2_28","large_a_g2_28","a_g2_8","a_g2_1")])
    sweeps = rows(joinpath(dir,"sweeps_a_g2_28.csv"))
    meta = only(unique((r.reference,r.pgf,r.zint,r.julia,r.cpu) for r in Iterators.flatten((fills,sweeps))))
    labels = first(fills).variant=="A" ? ("A","G2") : ("reference","candidate")
    @assert meta[1]=="10126d637d1fdc132033c07e3b413696191c0240"
    @assert meta[2] in ("8d3b68a1bef1b37be3f432ebc43d6c269ec96f71","900d23067840c2f81cff8ed96d79b5d0235fe548")
    @assert meta[3]=="1c8dc80fba94c18d05544c1abeb7e62494692ef1"
    println(io,"# Spatial integration A versus G2\n")
    println(io,"Julia $(meta[4]), $(meta[5]), one BLAS thread. A is `$(meta[1])`. G2 uses PGF blob `$(meta[2])` and Zint blob `$(meta[3])`.\n")
    println(io,"Each row compares six alternating pairs after warm-up. Times are medians. Speedup divides the A median by the G2 median. Wins count pairs where G2 took less time. All retained calls reported zero compilation time. See [method](../README.md#final-comparison).\n")
    println(io,"## Rationally interpolated sweeps\n")
    println(io,"101 requested points from 4 to 6 GHz, 28 Julia threads. Spatial time sums the logged integrations within each sweep before taking medians. Times in seconds.\n")
    println(io,"| Case | Analyzed | Integrations | Spatial A | Spatial G2 | Total A | Total G2 | Saved | Speedup | Wins |")
    println(io,"|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
    @assert length(sweeps)==36
    for name in unique(r.case for r in sweeps)
        group = filter(r->r.case==name,sweeps)
        p = paired(group,labels)
        n,m,knots = only(unique((r.analyzed,r.fills,r.knots) for r in group))
        @assert length(split(knots,'/'))==parse(Int,n)
        @printf(io,"| %s | %s | %s | %.3f | %.3f | %.3f | %.3f | %.3f | %.2f× | %d/6 |\n",
                name,n,m,mid(p.a,:spatial_ms)/1000,mid(p.g,:spatial_ms)/1000,
                p.x/1000,p.y/1000,(p.x-p.y)/1000,p.speed,p.wins)
    end
    @assert length(fills)==648
    for mode in ("full","direct")
        println(io,mode=="full" ? "\n## Complete matrix fill (ms)\n" : "\n## Direct spatial integration (ms)\n")
        extra = mode=="full" ? " Spatial A | Spatial G2 |" : " A bytes | G2 bytes |"
        println(io,"| Threads | Case | Pairs | A | G2 | Speedup | Wins |",extra)
        println(io,"|---:|:---|---:|---:|---:|---:|---:|---:|---:|")
        for (nt,name) in unique((r.threads,r.case) for r in fills if r.mode==mode)
            group = filter(r->r.threads==nt && r.case==name && r.mode==mode,fills)
            pairs = only(unique(r.pairs for r in group))
            p = paired(group,labels)
            @printf(io,"| %s | %s | %s | %.3f | %.3f | %.2f× | %d/6 |",nt,name,pairs,p.x,p.y,p.speed,p.wins)
            if mode=="full"
                @printf(io," %.3f | %.3f |\n",mid(p.a,:spatial_ms),mid(p.g,:spatial_ms))
            else
                @printf(io," %.0f | %.0f |\n",mid(p.a,:bytes),mid(p.g,:bytes))
            end
        end
    end
end

if abspath(PROGRAM_FILE)==@__FILE__
    dir = only(ARGS)
    path = joinpath(dir,"a_g2.md")
    ispath(path) && error("Report already exists")
    write(path,sprint(final_report,dir))
end
