include("summarize.jl")

function geometry_report(io,files)
    data = reduce(vcat,rows.(files))
    @assert length(unique(values(r)[1:5] for r in data)) == 1
    @assert allunique((r.case,r.threads,r.mode,r.round,r.variant) for r in data)
    a = first(data)
    println(io,"# Face geometry precomputation\n")
    println(io,"Julia $(a.julia), $(a.cpu). Zint blobs D2 `$(a.reference)` and E `$(a.zint)`. [Protocol](../README.md) and [decision](../DESIGN.md).\n")
    println(io,"Six compilation-free pairs per row. D2 ran first in odd rounds and E in even rounds. Times are medians in milliseconds, including E’s geometry setup. Speedup divides the D2 median by the E median. Wins count pairs in which E was faster. The last column is the median of the six percentage reductions in time. Negative values indicate a slowdown.\n")
    for (mode,field,label) in (("direct",:ms,"Direct spatial integration"),
                               ("full",:ms,"Full fill with fresh spatial integrals"),
                               ("full",:spatial_ms,"Spatial timer within the full fill"))
        println(io,"## $label\n")
        println(io,"| Case | Threads | D2 | E | Speedup | E wins | Paired reduction |")
        println(io,"|:---|---:|---:|---:|---:|---:|---:|")
        for name in unique(r.case for r in data)
            startswith(name,"large_") && mode=="direct" && continue
            group = filter(r->r.case==name,data)
            @assert length(unique(r.pairs for r in group))==1
            for nt in sort(unique(parse(Int,r.threads) for r in group))
                g = filter(r->r.mode==mode && r.threads==string(nt),group)
                @assert length(g)==12
                d,e = Float64[],Float64[]
                for k in 1:6
                    pair = filter(r->r.round==string(k),g)
                    @assert [r.variant for r in pair] == (isodd(k) ? ["D2","E"] : ["E","D2"])
                    @assert pair[1].attempt==pair[2].attempt
                    iseven(k) && reverse!(pair)
                    push!(d,num(pair[1][field]))
                    push!(e,num(pair[2][field]))
                end
                @assert all(>(0),d) && all(>(0),e)
                @printf(io,"| %s | %d | %.2f | %.2f | %.3f | %d/6 | %.2f%% |\n",
                        name,nt,median(d),median(e),median(d)/median(e),count(e .< d),
                        100median((d .- e) ./ d))
            end
        end
        println(io)
    end
    println(io,"All eight spatial arrays matched D2 byte for byte. Every full fill also matched the entire D2 matrix. Internal spatial times come from rounded solver logs.")
end

if abspath(PROGRAM_FILE) == @__FILE__
    ispath(ARGS[1]) && error("Choose a new report path")
    buf = IOBuffer()
    geometry_report(buf,ARGS[2:end])
    write(ARGS[1],take!(buf))
end
