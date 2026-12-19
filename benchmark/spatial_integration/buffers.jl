module SpatialBuffers

include("compare.jl")
const M = CompareSpatial
const S = M.S
using PSSFSS
using PSSFSS.Sheets: RWGSheet, SV2
using LinearAlgebra: BLAS

# Measure only the serial initialization from C and D1 with resident buffers.
# Return the arrays so a change in allocation policy cannot go unnoticed.
init = match(r"(?ms)^    J = nufp ==.*?(?=^    i2s = CartesianIndices)",M.c_source).match
Base.include_string(@__MODULE__,"""
function clear_outputs!(metal, nufp)
$init
    return J,J_ξ,J_η,K,K_ξ,K_η,ρ_r,rinv
end
""")

poison!(a) = fill!(reinterpret(Float64,a),NaN)

function verify()
    # Exercise a queue with fewer pairs than workers on multithreaded runs.
    tiny = rectstrip(; Nx=1, Ny=1, Lx=1, Ly=1, Px=2, Py=2, units=mm, fufp=false)
    mapdata = PSSFSS.RWG.setup_rwg(tiny)
    @assert mapdata.nufp == 4
    tiny.u = 1.5
    tiny.ψ₁, tiny.ψ₂ = 0.6, -0.4
    for closed in (true,false)
        M.C.Zint.filljk!(tiny,mapdata,closed)
        ref = map(copy,S.outputs(tiny))
        for _ in 1:20
            foreach(poison!,S.outputs(tiny))
            PSSFSS.Zint.filljk!(tiny,mapdata,closed)
            foreach(S.check,S.outputs(tiny),ref,S.fields)
        end
    end
    for name in (:disk_xy,:strip_normal)
        args = M.F.prepare(S.cases[name]())
        sh,rwg = args[7:8]
        M.full(M.C.FillZY.fillz,args)
        for closed in (false,true)
            M.C.Zint.filljk!(sh,rwg,closed)
            ref = map(copy,S.outputs(sh))
            for mod in (M.D1,M.D2,M.E,M.F2,PSSFSS), fresh in (true,false)
                foreach(fresh ? empty! : poison!,S.outputs(sh))
                mod.Zint.filljk!(sh,rwg,closed)
                foreach(S.check,S.outputs(sh),ref,S.fields)
            end
        end
    end
end

function measure(io,n)
    sh = RWGSheet()
    buffers = S.outputs(sh)
    foreach(a->resize!(a,n),buffers)
    clear_outputs!(sh,n)
    GC.gc()
    accepted = 0
    for attempt in 1:20
        foreach(poison!,buffers)
        t = @timed clear_outputs!(sh,n)
        @assert all(a===b for (a,b) in zip(t.value,buffers))
        @assert all(a->all(iszero,reinterpret(UInt8,a)),buffers)
        iszero(t.compile_time) || continue
        accepted += 1
        println(io,join((M.c_blob,VERSION,Sys.CPU_NAME,n,sum(sizeof,buffers),
                         accepted,attempt,1000t.time,t.bytes,1000t.gctime),','))
        accepted == 9 && return
    end
    error("Too many compilation discards")
end

function run_suite(path)
    BLAS.set_num_threads(1)
    ispath(path) && error("Choose a new path")
    verify()
    open(path,"w") do io
        println(io,"reference,julia,cpu,pairs,payload_bytes,sample,attempt,ms,allocation_bytes,gc_ms")
        for n in (15124,37636,736164,10336225)
            measure(io,n)
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    run_suite(only(ARGS))
end
end
