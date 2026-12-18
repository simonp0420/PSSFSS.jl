# Paired D/E checks for Jerusalem crosses. Run from the repository root
# with both solver revisions in Git history.
module CompareBlocks

include("run_benchmarks.jl")
using .FillBenchmarks: CASES, prepare, milliseconds
using LinearAlgebra: BLAS
using Logging: with_logger
using PSSFSS.Log: FileLevel
using Test: TestLogger

# Pin both fill routines so the adaptive solver cannot change the comparison.
# Both methods share RWGData, sheet, material stack and cached spatial integrals.
module Precomputed
const revision = "9c662cc872b0ed51ec57b03bbbce38ea8d931421"
const source = read(`git show $(revision):src/FillZY.jl`, String)
include_string(@__MODULE__, source, "D/FillZY.jl")
end

module OnDemand
const revision = "458720447040a96615315d2eada33d4fdc572684"
const source = read(`git show $(revision):src/FillZY.jl`, String)
include_string(@__MODULE__, source, "E/FillZY.jl")
end

function measure(f, args)
    logger = TestLogger(min_level=FileLevel)
    stats = with_logger(logger) do
        @timed f(args...)
    end
    iszero(stats.compile_time) || return nothing
    assembly = milliseconds(logger, "seconds to fill")
    precompute = milliseconds(logger, "seconds for local interaction precomputation")
    return (; assembly, precompute, bytes=stats.bytes)
end

function compare_case(io, args, ntri, class)
    d, e = class == 'J' ? (Precomputed.FillZY.fillz, OnDemand.FillZY.fillz) :
                          (Precomputed.FillZY.filly, OnDemand.FillZY.filly)
    rwg = last(args)
    faces = size(rwg.ufpm, 1)
    rwgs = size(rwg.bff, 2)
    println(" $class  ntri=$ntri  faces=$faces  UFPs=$(rwg.nufp)  threads=$(Threads.nthreads())")
    reference = copy(d(args...))
    measure(d, args)
    measure(e, args)
    GC.gc()
    pair = 1
    for attempt in 1:20
        # Alternate which implementation goes first in each pair.
        d_first = isodd(pair)
        a = measure(d_first ? d : e, args)
        @assert isapprox(rwg.zorymat, reference; rtol=1e-12)
        b = measure(d_first ? e : d, args)
        @assert isapprox(rwg.zorymat, reference; rtol=1e-12)
        (isnothing(a) || isnothing(b)) && continue
        td, te = d_first ? (a, b) : (b, a)
        td.precompute > 0 && te.precompute < td.precompute ||
            error("Expected D to precompute blocks and E to evaluate them on demand")
        println(io, join((Threads.nthreads(), pair, d_first ? "D" : "E",
                          td.assembly, te.assembly, td.bytes, te.bytes, ntri, class,
                          faces, rwgs, rwg.nufp, td.precompute), ','))
        if pair == 10
            flush(io)
            return
        end
        pair += 1
    end
    error("Insufficient compilation-free samples")
end

function compare_mesh(io, ntri, classes)
    # J and M use the same triangulation, coloring and UFP map. Each sheet
    # retains its own integral buffers, and the matrix is reset by every fill.
    case = CASES.jerusalem(; class=first(classes), ntri)
    args = prepare(case)
    compare_case(io, args, ntri, first(classes))
    for class in Iterators.drop(classes, 1)
        sheet = CASES.jerusalem(; class, ntri).sheet
        for field in (:ρ, :fe, :fv, :e1, :e2, :s₁, :s₂, :units, :fufp)
            @assert getproperty(sheet, field) == getproperty(case.sheet, field)
        end
        compare_case(io, (args[1:6]..., sheet, last(args)), ntri, class)
    end
end

function compare(output; sweep=false)
    isfile(output) && error("Choose a new output path")
    BLAS.set_num_threads(1)
    ntris = sweep ? (800, 125, 200, 350, 450, 550, 675, 1075, 1200) : (800,)
    open(output, "w") do io
        println(io, "threads,pair,first,d_ms,e_ms,d_fill_bytes,e_fill_bytes," *
                    "ntri,class,faces,rwgs,unique_pairs,d_precompute_ms")
        for (i, ntri) in enumerate(ntris)
            classes = sweep ? (isodd(i) ? ('J','M') : ('M','J')) : ('M',)
            compare_mesh(io, ntri, classes)
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    if length(ARGS) == 2 && ARGS[1] == "--sweep"
        compare(ARGS[2]; sweep=true)
    else
        compare(only(ARGS))
    end
end
end
