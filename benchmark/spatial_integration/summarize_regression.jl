include("paired.jl")

function regression_report(io,files)
    groups = Dict{Tuple{String,String,String},Vector{NamedTuple}}()
    metadata = Set()
    for file in files
        data = rows(file)
        isempty(data) && error("No samples in $file")
        for r in data
            push!(metadata,(r.reference,r.pgf,r.zint,r.fillzy,r.driver,r.julia,r.cpu))
            key = (r.threads,r.case,get(r,:mode,"sweep"))
            push!(get!(groups,key,NamedTuple[]),r)
        end
    end
    length(metadata)==1 || error("Supply runs from one reference, checkout and environment")
    ref,pgf,zint,fill,driver,julia,cpu = only(metadata)
    println(io,"# Spatial regression against `$ref`\n")
    println(io,"Julia $julia on $cpu. Median milliseconds over six alternating pairs.\n")
    println(io,"Candidate PGF `$pgf`, Zint `$zint`, FillZY `$fill`, PSSFSS `$driver`.\n")
    println(io,"| Threads | Case | Mode | Analyses | Integrations | Reference | Candidate | Speedup | Wins |")
    println(io,"|---:|:---|:---|---:|---:|---:|---:|---:|---:|")
    for key in sort(collect(keys(groups)))
        group = groups[key]
        p = paired(group,("reference","candidate"))
        n,m = "-","-"
        if key[3]=="sweep"
            n,m,knots = only(unique((r.analyzed,r.fills,r.knots) for r in group))
            @assert length(split(knots,'/'))==parse(Int,n)
        end
        @printf(io,"| %s | %s | %s | %s | %s | %.3f | %.3f | %.2f× | %d/6 |\n",
                key[1],key[2],key[3],n,m,p.x,p.y,p.speed,p.wins)
    end
end

if abspath(PROGRAM_FILE)==@__FILE__
    print(sprint(regression_report,ARGS))
end
