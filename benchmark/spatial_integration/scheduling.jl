module Scheduling
include("compare.jl")
const M = CompareSpatial
const S = M.S
using PSSFSS
using LinearAlgebra: BLAS

module Trial end
module Dynamic end
const factors = (1,2,4,8,16,32)
const original = "nchunks = 2 * nthr"
@assert M.blob(M.d2_source)==M.d2_blob
@assert M.blob(M.f2_pgf)==M.c_pgf
@assert count(original,M.d2_source)==1
M.load_spatial(Trial,replace(M.d2_source,
    "module Zint"=>"module Zint\nconst factor = Ref(2)",
    original=>"nchunks = factor[] * nthr"))

# Fixed code for the independent comparison, with no runtime tuning knob.
const dynamic = replace(M.d2_source,original=>"nchunks = 32 * nthr")
const greedy = replace(dynamic,
    "DynamicScheduler, StaticScheduler"=>"GreedyScheduler",
    "DynamicScheduler(; nchunks)"=>"GreedyScheduler(; ntasks=nthr, nchunks, split=:consecutive)")
M.load_spatial(Dynamic,dynamic)
@assert M.active_source == greedy

function sweep(io,name)
    args = M.F.prepare(S.cases[name]())
    sh,rwg = args[7:8]
    println(name," ",rwg.nufp)
    M.full(sh.class=='J' ? M.D2.FillZY.fillz : M.D2.FillZY.filly,args)
    ref = map(copy,S.outputs(sh))
    matrix = copy(rwg.zorymat)
    trialfill = sh.class=='J' ? Trial.FillZY.fillz : Trial.FillZY.filly
    for k in factors
        Trial.Zint.factor[] = k
        M.full(trialfill,args)
        S.check(rwg.zorymat,matrix,:matrix)
        foreach(S.check,S.outputs(sh),ref,S.fields)
        M.direct(Trial.Zint.filljk!,args)
        foreach(S.check,S.outputs(sh),ref,S.fields)
    end
    GC.gc()
    accepted = 0
    for attempt in 1:16
        rows = Tuple[]
        # Balanced Latin square. Each ordered pair occurs once as neighbors.
        for (pos,j) in enumerate((0,1,5,2,4,3))
            k = factors[1+mod(j+accepted,6)]
            Trial.Zint.factor[] = k
            t = M.direct(Trial.Zint.filljk!,args)
            foreach(S.check,S.outputs(sh),ref,S.fields)
            isnothing(t) && break
            push!(rows,(M.d2_blob,M.c_pgf,VERSION,Sys.CPU_NAME,Threads.nthreads(),
                        name,rwg.nufp,accepted+1,attempt,pos,k,t[1:3]...))
        end
        length(rows)==6 || continue
        for row in rows
            println(io,join(row,','))
        end
        flush(io)
        accepted += 1
        accepted==6 && return
    end
    error("Compilation discards")
end

function run_suite(path,names;factor=0,large=false)
    ispath(path) && error("Choose a new output path")
    BLAS.set_num_threads(1)
    open(path,"w") do io
        if factor==0
            println(io,"reference,pgf,julia,cpu,threads,case,pairs,round,attempt,position,factor,ms,bytes,gc_ms")
        else
            @assert factor==32
            println(io,"reference,pgf,zint,julia,cpu,threads,case,pairs,mode,round,attempt,variant,ms,bytes,gc_ms,spatial_ms")
        end
        for name in names
            if factor==0
                sweep(io,name)
            else
                meta = (M.d2_blob,M.c_pgf,M.blob(greedy),
                        VERSION,Sys.CPU_NAME,Threads.nthreads())
                M.measure(io,name,meta,large ? 3 : 6,(M.D2,Dynamic,M.F2),large,("D2","F1","F2"))
            end
            GC.gc()
        end
    end
end
if abspath(PROGRAM_FILE)==@__FILE__
    factor = parse(Int,popfirst!(ARGS))
    large = first(ARGS)=="--large"
    large && popfirst!(ARGS)
    run_suite(popfirst!(ARGS),Symbol.(ARGS);factor,large)
end
end
