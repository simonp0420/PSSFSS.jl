using Statistics: median
using Printf

# The benchmark writes unquoted fields with no embedded commas.
function rows(file)
    lines = readlines(file)
    header = Tuple(Symbol.(split(first(lines),',')))
    [NamedTuple{header}(Tuple(split(line,','))) for line in lines[2:end]]
end
num(x) = parse(Float64,x)
mid(group,key) = median(num(r[key]) for r in group)
function report(io, rings, files)
    records = reduce(vcat,rows.(files))
    @assert allunique((r.case,r.threads,r.mode,r.sample) for r in records)
    @assert allunique((r.case,r.ring) for r in rings)
    @assert length(unique((r.commit,r.zint,r.pgf,r.fillzy,r.rwg,r.cpu,r.julia) for r in records)) == 1
    println(io,"# Spatial integration baseline\n")
    r = first(records)
    println(io,"Julia $(r.julia), $(r.cpu), solver `$(r.commit)`. Five compilation-free samples per mode. Times are medians in milliseconds.\n")
    println(io,"| Case | Faces | Pairs | Threads | Direct | ns/pair | Full | Spatial in full | Share |")
    println(io,"|:---|---:|---:|---:|---:|---:|---:|---:|---:|")
    for name in unique(r.case for r in records)
        group = filter(r->r.case==name,records)
        a = first(group)
        # Include the input parameters and every SHA-256 digest.
        @assert all(r->values(r)[9:20]==values(a)[9:20] && values(r)[31:end]==values(a)[31:end],group)
        for t in sort(unique(parse(Int,r.threads) for r in group))
            g = filter(r->r.threads==string(t),group)
            d = filter(r->r.mode=="direct",g)
            f = filter(r->r.mode=="full",g)
            @assert length(g)==10 && length(d)==length(f)==5
            direct = mid(d,:direct_ms)
            share = median(num(r.spatial_ms)/num(r.full_ms) for r in f)
            @printf(io,"| %s | %s | %s | %d | %.2f | %.1f | %.2f | %.2f | %.1f%% |\n",
                name,a.faces,a.pairs,t,direct,1e6direct/num(a.pairs),mid(f,:full_ms),mid(f,:spatial_ms),100share)
        end
    end
    println(io,"\nAll recorded spatial arrays and matrices matched their warm-up references byte for byte. Digests matched across measured thread counts for each shared case. Share is the median of individual ratios.\n")
    println(io,"## Untimed convergence counts\n")
    println(io,"| Case | Calls | Mean rings | Mean noncentral terms per call | Last ring (calls) |")
    println(io,"|:---|---:|---:|---:|:---|")
    for name in unique(r.case for r in rings)
        g = filter(r->r.case==name,rings)
        calls = sum(parse(Int,r.calls) for r in g)
        @assert calls == 7*parse(Int,first(g).pairs)
        @assert all(r->r.pairs==first(g).pairs,filter(r->r.case==name,records))
        counts = join(["$(r.ring) ($(r.calls))" for r in g],", ")
        @printf(io,"| %s | %d | %.3f | %.2f | %s |\n",name,calls,
            sum(num(r.ring)*num(r.calls) for r in g)/calls,
            sum(num(r.noncentral_terms) for r in g)/calls,counts)
    end
end
function summarize(path,hist,files...)
    ispath(path) && error("Choose a new report name")
    buf = IOBuffer()
    report(buf,rows(hist),files)
    write(path,take!(buf))
end
if abspath(PROGRAM_FILE) == @__FILE__
    summarize(ARGS...)
end
