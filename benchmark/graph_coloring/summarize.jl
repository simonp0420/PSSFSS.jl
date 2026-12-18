using DelimitedFiles: readdlm
using Printf: @sprintf
using Statistics: median

# Accept the raw CSVs in any order. Check the cases and settings before comparing them.
function summarize(io, files)
    rows = NamedTuple[]
    for file in files
        data, header = readdlm(file, ',', Any; header=true)
        fields = Tuple(Symbol.(vec(header)))
        append!(rows, (NamedTuple{fields}(Tuple(row)) for row in eachrow(data)))
    end
    threads = sort(unique(r.threads for r in rows))
    names = unique(r.case for r in rows)
    first(threads) == 1 || error("Include a single-thread reference")
    samples = maximum(r.sample for r in rows)
    revision, julia, cpu = only(unique((r.commit, r.julia, r.cpu) for r in rows))
    groups = Dict((n, t) => filter(r -> r.case == n && r.threads == t, rows)
                  for n in names, t in threads)
    for n in names
        ref = first(groups[n, 1])
        for t in threads
            runs = groups[n, t]
            sort([r.sample for r in runs]) == 1:samples || error("Check samples for $n at $t threads")
            for r in runs
                settings = (:fill, :frequency_GHz, :theta_deg, :phi_deg, :faces, :rwgs, :fufp, :unique_pairs)
                all(k -> r[k] == ref[k], settings) || error("Mismatched setup for $n")
                isapprox(r.matrix_norm, ref.matrix_norm; rtol=1e-12) || error("Check matrix for $n")
                0 < r.assembly_ms <= r.total_ms + 0.05 || error("Check assembly time for $n")
            end
        end
    end

    println(io, "# Matrix fill results\n")
    println(io, "PSSFSS `$revision` · Julia $julia · $cpu · $samples samples per configuration\n")
    split_timing = hasproperty(first(rows), :fillzy_blob)
    colored = hasproperty(first(rows), :coloring_us)
    if split_timing
        blob = only(unique(r.fillzy_blob for r in rows))
        println(io, "Git HEAD above is the base revision. Tested `src/FillZY.jl` blob `$blob`.\n")
        println(io, "Assembly includes face setup, local block precomputation and global assembly. ",
                "For on-demand cases global assembly includes block evaluation. ",
                "Phase medians need not sum to the median of the combined times.\n")
    end
    if colored
        blob = only(unique(r.rwg_blob for r in rows))
        println(io, "Tested `src/RWG.jl` blob `$blob`.\n")
        println(io, "## Coloring at mesh setup\n")
        println(io, "Coloring runs once per mesh. Times are medians of independent ",
                "single-threaded coloring calls pooled across all runs and excluded from fills.\n")
        println(io, "| Case | Faces per color | Coloring (μs) |")
        println(io, "|:---|:---|---:|")
        for n in names
            cases = filter(r -> r.case == n, rows)
            sizes = only(unique(r.color_sizes for r in cases))
            sum(parse.(Int, split(sizes, '/'))) == first(cases).faces || error("Bad color counts for $n")
            us = median([r.coloring_us for r in cases])
            println(io, "| `$n` | ", replace(sizes, "/" => " / "), " | ", round(us; digits=2), " |")
        end
        println(io)
    end
    println(io, "Columns give the number of Julia worker threads. Speedup uses the one-thread median.\n")
    tables = [("Median assembly time (ms)", :assembly_ms, false),
              ("Assembly speedup", :assembly_ms, true),
              ("Median full fill time (ms)", :total_ms, false)]
    if split_timing
        append!(tables, [("Median face setup (ms)", :face_setup_ms, false),
                         ("Median local block precomputation (ms)", :precompute_ms, false),
                         ("Median global matrix assembly (ms)", :global_fill_ms, false)])
    end
    for (title, field, speedup) in tables
        println(io, "## $title\n")
        println(io, "| Case | RWGs | ", join(threads, " | "), " |")
        println(io, "|:---|---:|", repeat("---:|", length(threads)))
        for n in names
            times = [median([r[field] for r in groups[n, t]]) for t in threads]
            values = if speedup
                [@sprintf("%.2f×", times[1]/v) for v in times]
            elseif field in (:face_setup_ms, :precompute_ms, :global_fill_ms) ||
                   (colored && field == :assembly_ms)
                [@sprintf("%.3f", v) for v in times]
            else
                [@sprintf("%.1f", v) for v in times]
            end
            println(io, "| `$n` | ", first(groups[n, 1]).rwgs, " | ", join(values, " | "), " |")
        end
        println(io)
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) >= 2 || error("Usage: summarize.jl REPORT.md INPUT.csv ...")
    report = sprint(summarize, ARGS[2:end])
    write(first(ARGS), report)
end
