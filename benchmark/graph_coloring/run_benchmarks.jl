module FillBenchmarks

using PSSFSS
using PSSFSS.Constants: c₀
using PSSFSS.FillZY: fillz, filly
using PSSFSS.Log: FileLevel
using PSSFSS.RWG: setup_rwg, color_faces
using LinearAlgebra: BLAS, norm, ⋅
using Logging: with_logger
using Statistics: median
using Test: TestLogger
using Unitful: ustrip

include("test_cases.jl")

function prepare(case)
    (; sheet, layers, s, GHz, θ, ϕ) = case
    scale = ustrip(Float64, sheet.units, 1u"m")
    u = 0.5 * max(norm(sheet.β₁), norm(sheet.β₂)) * scale
    k0 = 2π * GHz * 1e9 / c₀
    kxy = k0 * sind(θ) * [cosd(ϕ), sind(ϕ)]
    ψ₁, ψ₂ = (kxy ⋅ sheet.s₁) / scale, (kxy ⋅ sheet.s₂) / scale
    rwg = setup_rwg(sheet)
    return (k0, u, layers, s, ψ₁, ψ₂, sheet, rwg)
end

# Capture the production timers in memory.
function milliseconds(logger, label)
    msg = only(r.message for r in logger.logs if r.level == FileLevel && occursin(label, r.message))
    return round(1000 * parse(Float64, first(split(msg))); digits=3)
end

function sample(fillfn, args)
    sheet = args[7]
    sheet.u = 0.0  # invalidate the spatial integrals but reuse allocated storage
    logger = TestLogger(min_level=FileLevel)
    stats = with_logger(logger) do
        @timed fillfn(args...)
    end
    iszero(stats.compile_time) || return nothing
    spatial = milliseconds(logger, "seconds for spatial face integrals")
    spectral = milliseconds(logger, "seconds for spectral face integrals")
    setup = milliseconds(logger, "seconds for face setup")
    precompute = milliseconds(logger, "seconds for local interaction precomputation")
    global_fill = milliseconds(logger, "seconds for global matrix assembly")
    assembly = milliseconds(logger, "seconds to fill")
    # Each timer rounds to 0.001 ms.
    abs(assembly - (setup + precompute + global_fill)) <= 0.00201 || error("Inconsistent assembly timers")
    return (; spatial, spectral, setup, precompute, global_fill, assembly,
            total=1000stats.time, gc=1000stats.gctime)
end

# setup_rwg has already colored this mesh. Time the same operation independently
# of the UFP search and fill, and validate the groups used by the solver.
function check_coloring(rwg, nface, nsamples)
    groups = rwg.face_colors
    length(groups) <= 4 || error("Too many face colors")
    sort!(reduce(vcat, groups)) == 1:nface || error("Incomplete or repeated face coverage")
    colors = zeros(Int, nface)
    for (c, group) in enumerate(groups)
        colors[group] .= c
    end
    for bf in axes(rwg.bff, 2)
        colors[rwg.bff[1, bf]] != colors[rwg.bff[2, bf]] || error("Conflict at RWG $bf")
    end
    times = Float64[]
    for attempt in 1:(nsamples + 10)
        stats = @timed color_faces(rwg.bff, nface)
        stats.value == groups || error("Inconsistent coloring")
        iszero(stats.compile_time) || continue
        push!(times, 1e6 * stats.time)
        length(times) == nsamples && return times
    end
    error("Could not obtain compilation-free coloring samples")
end

function measure(io, name, case, nsamples, revision, fillzy_blob, rwg_blob)
    args = prepare(case)
    (; sheet, GHz, θ, ϕ) = case
    rwg = last(args)
    coloring_us = check_coloring(rwg, facecount(sheet), nsamples)
    populations = join(length.(rwg.face_colors), '/')
    fillfn = sheet.class == 'J' ? fillz : filly
    nbf = size(rwg.bff, 2)
    println(name, "  ", nbf, " RWGs, ", Threads.nthreads(), " threads")
    sample(fillfn, args)  # unconditional warm-up, including logging and parallel work
    reference = copy(rwg.zorymat)
    magnitude = norm(reference)
    isfinite(magnitude) && magnitude > 0 || error("Invalid matrix for $name")
    GC.gc()
    times = Float64[]
    for attempt in 1:(nsamples + 10)
        t = sample(fillfn, args)
        isnothing(t) && continue
        isequal(rwg.zorymat, reference) || error("Non-reproducible fill for $name")
        push!(times, t.assembly)
        row = (revision, VERSION, Sys.CPU_NAME, Threads.nthreads(), name, nameof(fillfn),
               GHz, θ, ϕ, facecount(sheet), nbf, sheet.fufp, rwg.nufp, length(times),
               t.spatial, t.spectral, t.assembly, t.total, t.gc, t.setup, t.precompute,
               t.global_fill, fillzy_blob, rwg_blob, populations, coloring_us[length(times)], magnitude)
        println(io, join(row, ','))
        length(times) == nsamples && break
    end
    length(times) == nsamples || error("Could not obtain $nsamples compilation-free samples")
    flush(io)
    println("  Median assembly time ", median(times), " ms")
end

function run_suite(output; nsamples=5, names=keys(CASES))
    nsamples > 0 || error("Specify a positive number of samples")
    root = normpath(joinpath(@__DIR__, "..", ".."))
    samefile(pkgdir(PSSFSS), root) || error("Run with --project=. from the PSSFSS root")
    revision = readchomp(`git -C $root rev-parse HEAD`)
    fillzy_blob = readchomp(`git -C $root hash-object src/FillZY.jl`)
    rwg_blob = readchomp(`git -C $root hash-object src/RWG.jl`)
    BLAS.set_num_threads(1)
    mkpath(dirname(abspath(output)))
    isfile(output) && error("Choose a new path to preserve existing results: $output")
    open(output, "w") do io
        println(io, "commit,julia,cpu,threads,case,fill,frequency_GHz,theta_deg,phi_deg," *
                    "faces,rwgs,fufp,unique_pairs,sample,spatial_ms,spectral_ms,assembly_ms," *
                    "total_ms,gc_ms,face_setup_ms,precompute_ms,global_fill_ms,fillzy_blob," *
                    "rwg_blob,color_sizes,coloring_us,matrix_norm")
        for name in names
            measure(io, name, CASES[name](), nsamples, revision, fillzy_blob, rwg_blob)
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 1 || error("Usage: julia --project=. -t N run_benchmarks.jl OUTPUT.csv")
    run_suite(only(ARGS))
end

end
