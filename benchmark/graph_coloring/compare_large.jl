# Run from the project root with the original basis-function revision in Git.
module CompareLarge

include("run_benchmarks.jl")
using .FillBenchmarks: symmetric_strip, absorber_disk, prepare, milliseconds, check_coloring
using LinearAlgebra: BLAS, norm
using Logging: with_logger
using PSSFSS: facecount
using PSSFSS.FillZY: fillz, filly
using PSSFSS.Log: FileLevel
using Test: TestLogger

module Basis
const revision = "ad58c052531635c2edf38d0aa194993c8d26787a"
const source = read(`git show $(revision):src/FillZY.jl`, String)
include_string(@__MODULE__, source, "A/FillZY.jl")
end

function measure(fn, args, cached)
    cached || (args[7].u = 0.0)
    logger = TestLogger(min_level=FileLevel)
    stats = with_logger(logger) do
        @timed fn(args...)
    end
    iszero(stats.compile_time) || return nothing
    spatial = cached ? 0.0 : milliseconds(logger, "seconds for spatial face integrals")
    spectral = milliseconds(logger, "seconds for spectral face integrals")
    assembly = milliseconds(logger, "seconds to fill")
    return (spatial, spectral, assembly, 1000stats.time, 1000stats.gctime)
end

distance(a, b) = sqrt(sum(abs2(x - y) for (x, y) in zip(a, b)))

function compare_class(io, args, metadata, nsamples)
    sheet, rwg = args[7:8]
    a, f = sheet.class == 'J' ? (Basis.FillZY.fillz, fillz) : (Basis.FillZY.filly, filly)
    println(metadata, " ", sheet.class, " warming up")
    flush(stdout)
    measure(a, args, false)
    reference = copy(rwg.zorymat)
    magnitude = norm(reference)
    @assert isfinite(magnitude) && magnitude > 0
    measure(f, args, false)
    @assert isapprox(reference, rwg.zorymat; rtol=1e-12)
    GC.gc()
    for cached in (false, true)
        pair = 1
        for attempt in 1:(nsamples + 10)
            a_first = isodd(pair)
            t1 = measure(a_first ? a : f, args, cached)
            err1 = distance(reference, rwg.zorymat) / magnitude
            t2 = measure(a_first ? f : a, args, cached)
            err2 = distance(reference, rwg.zorymat) / magnitude
            err = max(err1, err2)
            @assert err < 1e-12
            (isnothing(t1) || isnothing(t2)) && continue
            ta, tf = a_first ? (t1, t2) : (t2, t1)
            row = (metadata..., sheet.class, cached, pair, a_first ? "A" : "F",
                   ta..., tf..., err)
            println(io, join(row, ','))
            flush(io)
            println("  cached=$cached pair=$pair A/F ms ", ta[4], " / ", tf[4])
            flush(stdout)
            pair += 1
            pair > nsamples && break
        end
        pair == nsamples + 1 || error("Insufficient compilation-free pairs")
    end
end

function compare_mesh(io, name, fufp, revision, nsamples)
    make(class) = name == :strip ? symmetric_strip(125; class, fufp) :
                                  absorber_disk(; ntri=3000, class, fufp)
    j, m = make('J'), make('M')
    for field in (:ρ, :fe, :fv, :e1, :e2, :s₁, :s₂, :units, :fufp)
        @assert getproperty(j.sheet, field) == getproperty(m.sheet, field)
    end
    faces = facecount(j.sheet)
    @assert faces >= 3000 && j.sheet.fufp == fufp
    println("Preparing $name, $faces faces, fufp=$fufp")
    flush(stdout)
    args = prepare(j)
    rwg = last(args)
    check_coloring(rwg, faces, 1)
    meta = (revision, VERSION, Sys.CPU_NAME, Threads.nthreads(), name, faces,
            size(rwg.bff, 2), fufp, rwg.nufp)
    compare_class(io, args, meta, nsamples)
    compare_class(io, (args[1:6]..., m.sheet, rwg), meta, nsamples)
end

function compare(output; nsamples=6)
    isfile(output) && error("Choose a new output path")
    BLAS.set_num_threads(1)
    revision = readchomp(`git rev-parse HEAD`)
    run(`git diff --exit-code HEAD -- src`)
    open(output, "w") do io
        println(io, "commit,julia,cpu,threads,mesh,faces,rwgs,fufp,unique_pairs,class,cached,pair,first," *
                    "a_spatial_ms,a_spectral_ms,a_assembly_ms,a_total_ms,a_gc_ms," *
                    "f_spatial_ms,f_spectral_ms,f_assembly_ms,f_total_ms,f_gc_ms,max_rel_error")
        for name in (:strip, :disk), fufp in (true, false)
            GC.gc()
            compare_mesh(io, name, fufp, revision, nsamples)
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    compare(only(ARGS))
end
end
