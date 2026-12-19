include("summarize.jl")

function comparison(io,files)
    data = reduce(vcat,rows.(files))
    @assert length(unique(values(row)[1:5] for row in data)) == 1
    @assert allunique((r.case,r.threads,r.mode,r.round,r.variant) for r in data)
    firstrow = first(data)
    accum = any(r->r.variant=="D2",data)
    scheduling = any(r->r.variant=="F2",data)
    variants = scheduling ? ["D2","F1","F2"] : accum ? ["C","D1","D2"] : ["A","B","C"]
    x,y,z = variants
    println(io,scheduling ? "# Spatial scheduling\n" : accum ? "# Local accumulation and buffer initialization\n" : "# Lattice precomputation\n")
    intro = scheduling ?
        "D2 uses two dynamic chunks per thread. F1 uses 32 dynamic chunks per thread. F2 uses 32 contiguous chunks per thread with a greedy scheduler." : accum ?
        "C uses grouped lattice traversal (Zint blob `$(firstrow.reference)`). D1 accumulates locally. D2 also removes output clearing." :
        "A is `$(firstrow.reference)`. B precomputes translations. C also precomputes oblique phases and traverses contiguous ring data."
    println(io,"Julia $(firstrow.julia), $(firstrow.cpu). $intro See the [protocol](../README.md) and [interpretation](../DESIGN.md).\n")
    println(io,"Median milliseconds. Each speedup divides the earlier median by the later one. Wins count faster $z calls in matched rounds against $x. Large cases use three cyclic full fills per variant. Other cases use all six orderings separately in each mode.\n")
    sections = [("direct","Direct spatial integration",:ms),("full","Full fill with fresh spatial integrals",:ms)]
    scheduling && push!(sections,("full","Internal spatial time during full fills",:spatial_ms))
    for (mode,label,field) in sections
        println(io,"## $label\n")
        println(io,"| Case | Threads | $x | $y | $z | $x/$y | $y/$z | $x/$z | $z wins |")
        println(io,"|:---|---:|---:|---:|---:|---:|---:|---:|---:|")
        for name in unique(r.case for r in data)
            large = startswith(name,"large_")
            large && mode=="direct" && continue
            group = filter(r->r.case==name,data)
            @assert length(unique(r.pairs for r in group))==1
            for nt in sort(unique(parse(Int,r.threads) for r in group))
                g = filter(r->r.mode==mode && r.threads==string(nt),group)
                n = large ? 3 : 6
                @assert length(g)==3n
                for k in 1:n
                    triplet = filter(r->r.round==string(k),g)
                    @assert length(unique(r.attempt for r in triplet))==1
                    @assert sort([r.variant for r in triplet])==variants
                end
                times = [num(only(r for r in g if r.variant==v && r.round==string(k))[field])
                         for k in 1:n, v in variants]
                a,b,c = median.(eachcol(times))
                wins = count(times[:,3] .< times[:,1])
                @printf(io,"| %s | %d | %.2f | %.2f | %.2f | %.3f | %.3f | %.3f | %d/%d |\n",
                        name,nt,a,b,c,a/b,b/c,a/c,wins,n)
            end
        end
        println(io)
    end
    println(io,"All eight spatial arrays matched $x byte for byte on every call. All full fills also matched the entire $x matrix.")
end
if abspath(PROGRAM_FILE) == @__FILE__
    ispath(ARGS[1]) && error("Choose a new report path")
    buffer = IOBuffer()
    comparison(buffer,ARGS[2:end])
    write(ARGS[1],take!(buffer))
end
