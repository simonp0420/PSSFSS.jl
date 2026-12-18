using DelimitedFiles: readdlm
using Printf: @printf
using Statistics: median

function summarize_large(io, file)
    data, header = readdlm(file, ',', Any; header=true)
    fields = Tuple(Symbol.(vec(header)))
    rows = [NamedTuple{fields}(Tuple(row)) for row in eachrow(data)]
    rev, version, cpu, threads = only(unique((r.commit, r.julia, r.cpu, r.threads) for r in rows))
    @assert all(r -> r.faces >= 3000 && r.max_rel_error < 1e-12, rows)
    @assert length(rows) == 96
    println(io, "# Large-mesh comparison of basis-function and colored fills\n")
    println(io, "A (`ad58c052`) and F (`$(first(rev, 8))`) on $threads threads, ",
            "Julia $version, $cpu. See the [protocol](../README.md#large-mesh-comparison) ",
            "and [raw timings]($(basename(file))).\n")
    println(io, "Times are medians in milliseconds. Speedups divide A by F. Wins count ",
            "how often F was faster in six alternating pairs. Full fill includes assembly. ",
            "Mesh setup and the unique-pair search are excluded.")
    for cached in (false, true)
        println(io, "\n## Spatial integrals ", cached ? "reused" : "recomputed", "\n")
        println(io, "| Mesh | Faces | RWGs | fufp | Unique pairs | Class | A assembly | F assembly | ",
                "Speedup | Wins | A full | F full | Speedup | Wins |")
        println(io, "|:---|", repeat("---:|", 13))
        for mesh in ("strip", "disk"), fufp in (true, false), class in ("J", "M")
            runs = filter(r -> r.mesh == mesh && r.class == class &&
                          string(r.fufp) == string(fufp) && string(r.cached) == string(cached), rows)
            @assert sort([r.pair for r in runs]) == 1:6
            @assert all(r -> r.first == (isodd(r.pair) ? "A" : "F"), runs)
            nf, nb, nu = only(unique((r.faces, r.rwgs, r.unique_pairs) for r in runs))
            print(io, "| $mesh | $nf | $nb | $fufp | $nu | $class |")
            for (a, f) in ((:a_assembly_ms, :f_assembly_ms), (:a_total_ms, :f_total_ms))
                ta, tf = median(r[a] for r in runs), median(r[f] for r in runs)
                wins = count(r -> r[f] < r[a], runs)
                @printf(io, " %.2f | %.2f | %.3f× | %d |", ta, tf, ta / tf, wins)
            end
            println(io)
        end
    end
    @printf(io, "\nMaximum relative Frobenius error against A was %.3g.\n",
            maximum(r.max_rel_error for r in rows))
end

if abspath(PROGRAM_FILE) == @__FILE__
    report, file = ARGS
    write(report, sprint(summarize_large, file))
end
