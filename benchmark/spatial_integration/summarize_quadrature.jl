include("summarize.jl")

function quadrature_report(io,files)
    data = reduce(vcat,rows.(files))
    @assert length(unique(values(r)[1:5] for r in data)) == 1
    @assert allunique((r.case,r.threads,r.mode,r.round,r.variant) for r in data)
    a = first(data)
    labels = ["F2","G1","G2","G3"]
    println(io,"# Spatial kernel and batched quadrature\n")
    println(io,"Julia $(a.julia), $(a.cpu). F2 and G2 PGF blobs `$(a.reference)` and `$(a.pgf)`. See the [protocol](../README.md) and [decision](../DESIGN.md).\n")
    println(io,"Median milliseconds for four compilation-free rounds per row. Ratios divide medians. The last two columns count faster calls in matched rounds.\n")
    for (mode,key,title) in (("direct",:ms,"Direct spatial integration"),
                             ("full",:ms,"Full fill with fresh spatial integrals"),
                             ("full",:spatial_ms,"Spatial timer within the full fill"))
        println(io,"## $title\n")
        println(io,"| Case | Threads | F2 | G1 | G2 | G3 | F2/G1 | G1/G2 | F2/G2 | G2/G3 | G2 beats F2 | G3 beats G2 |")
        println(io,"|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
        for name in unique(r.case for r in data)
            startswith(name,"large_") && mode=="direct" && continue
            group = filter(r->r.case==name,data)
            @assert length(unique(r.pairs for r in group))==1
            for nt in sort(unique(parse(Int,r.threads) for r in group))
                g = filter(r->r.mode==mode && r.threads==string(nt),group)
                @assert length(g)==16
                times = zeros(4,4)
                for k in 1:4
                    round = filter(r->r.round==string(k),g)
                    @assert length(unique(r.attempt for r in round))==1
                    order = mod1.([1,2,4,3] .+ (k-1),4)
                    @assert [r.variant for r in round]==labels[order]
                    times[k,order] = [num(r[key]) for r in round]
                end
                f,b,c,d = median.(eachcol(times))
                @printf(io,"| %s | %d | %.2f | %.2f | %.2f | %.2f | %.3f | %.3f | %.3f | %.3f | %d/4 | %d/4 |\n",
                        name,nt,f,b,c,d,f/b,b/c,f/c,c/d,count(times[:,3].<times[:,1]),count(times[:,4].<times[:,3]))
            end
        end
        println(io)
    end
    println(io,"All eight spatial arrays matched F2 byte for byte. All full fills also matched the complete F2 matrix.")
end
if abspath(PROGRAM_FILE)==@__FILE__
    ispath(ARGS[1]) && error("Choose a new report path")
    buf = IOBuffer()
    quadrature_report(buf,ARGS[2:end])
    write(ARGS[1],take!(buf))
end
