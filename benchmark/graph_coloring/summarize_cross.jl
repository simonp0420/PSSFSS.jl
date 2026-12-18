using DelimitedFiles: readdlm
using Printf: @sprintf
using Statistics: median

function summarize_cross(io, files)
    rows = NamedTuple[]
    for file in files
        data, header = readdlm(file, ',', Any; header=true)
        fields = Tuple(Symbol.(vec(header)))
        append!(rows, (NamedTuple{fields}(Tuple(row)) for row in eachrow(data)))
    end
    threads = sort(unique(r.threads for r in rows))
    meshes = unique(r.ntri for r in rows)
    compression(r) = r.faces^2 / r.unique_pairs
    sort!(meshes; by=n -> compression(first(r for r in rows if r.ntri == n)))
    println(io, "## Meshes and ratios\n")
    println(io, "Compression is the number of ordered face pairs per unique face pair. ",
            "Table MB is the payload of D's 3×3 blocks (144 bytes per unique pair). ",
            "Each timing ratio divides the median assembly time for E by the median for D. ",
            "Values below 1 favor on-demand evaluation. Column numbers are thread counts.\n")
    cols = [(t, c) for t in threads for c in ("J", "M")]
    println(io, "| ntri | Faces | RWGs | UFPs | Compression | Table MB | ",
            join(["$c $t" for (t, c) in cols], " | "), " |")
    println(io, "|", repeat("---:|", 6 + length(cols)))
    stats = Dict()
    for n in meshes
        mesh = filter(r -> r.ntri == n, rows)
        nf, nb, nu = only(unique((r.faces, r.rwgs, r.unique_pairs) for r in mesh))
        ratios = String[]
        for (t, c) in cols
            runs = filter(r -> r.threads == t && r.class == c, mesh)
            sort([r.pair for r in runs]) == 1:10 || error("Check samples for $n, $t, $c")
            all(r -> r.first == (isodd(r.pair) ? "D" : "E"), runs) || error("Unexpected order")
            d = median([r.d_ms for r in runs])
            e = median([r.e_ms for r in runs])
            saved = median([r.d_fill_bytes - r.e_fill_bytes for r in runs]) / 1e6
            wins = count(r -> r.e_ms < r.d_ms, runs)
            stats[n,t,c] = @sprintf("%.3f | %.3f | %d | %.3f", d, e, wins, saved)
            push!(ratios, @sprintf("%.2f", e / d))
        end
        println(io, "| $n | $nf | $nb | $nu | ", @sprintf("%.2f | %.2f", nf^2 / nu, 144nu / 1e6),
                " | ", join(ratios, " | "), " |")
    end
    println(io, "\n## Paired results\n")
    println(io, "D and E times are medians in milliseconds. Wins count how often E ",
            "finished assembly faster in ten pairs. Saved MB is the median reduction ",
            "in allocated bytes for the entire warmed fill, in decimal megabytes.\n")
    for t in threads
        println(io, "### ", t == 1 ? "1 thread" : "$t threads", "\n")
        println(io, "| ntri | J D | J E | J wins | J saved MB | M D | M E | M wins | M saved MB |")
        println(io, "|", repeat("---:|", 9))
        for n in meshes
            println(io, "| $n | ", stats[n,t,"J"], " | ", stats[n,t,"M"], " |")
        end
        println(io)
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) >= 2 || error("Usage: summarize_cross.jl REPORT.md INPUT.csv ...")
    write(first(ARGS), sprint(summarize_cross, ARGS[2:end]))
end
