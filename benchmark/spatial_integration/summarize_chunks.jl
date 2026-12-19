include("summarize.jl")

function chunk_report(io,files)
    data = reduce(vcat,rows.(files))
    @assert length(unique(values(r)[1:4] for r in data))==1
    @assert allunique((r.case,r.threads,r.round,r.factor) for r in data)
    factors = [1,2,4,8,16,32]
    println(io,"# Dynamic scheduler sweep\n")
    println(io,"Julia $(data[1].julia), $(data[1].cpu). Columns give requested chunks per thread. D2 uses 2. Each cell is the median of six compilation-free calls to filljk!. See the [protocol](../README.md) and [paired validation](schedule.md).\n")
    for (key,title,scale) in ((:ms,"Direct spatial time in milliseconds",1),(:bytes,"Allocated kilobytes per call",1000))
        println(io,"## $title\n")
        println(io,"| Case | Threads | 1 | 2 | 4 | 8 | 16 | 32 |")
        println(io,"|:---|---:|---:|---:|---:|---:|---:|---:|")
        for name in unique(r.case for r in data)
            group = filter(r->r.case==name,data)
            @assert length(unique(r.pairs for r in group))==1
            for nt in sort(unique(parse(Int,r.threads) for r in group))
                g = filter(r->r.threads==string(nt),group)
                @assert length(g)==36
                for i in 1:6
                    trial = filter(r->r.round==string(i),g)
                    @assert length(unique(r.attempt for r in trial))==1
                    @assert [parse(Int,r.factor) for r in trial]==[factors[mod1(i+j,6)] for j in (0,1,5,2,4,3)]
                end
                print(io,"| $name | $nt |")
                for k in factors
                    samples = filter(r->r.factor==string(k),g)
                    @assert sort(parse.(Int,[r.position for r in samples]))==1:6
                    @printf(io," %.2f |",mid(samples,key)/scale)
                end
                println(io)
            end
        end
        println(io)
    end
end
if abspath(PROGRAM_FILE)==@__FILE__
    ispath(ARGS[1]) && error("Choose a new report path")
    buf = IOBuffer()
    chunk_report(buf,ARGS[2:end])
    write(ARGS[1],take!(buf))
end
