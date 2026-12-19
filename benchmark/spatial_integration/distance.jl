module Distance
include("compare.jl")
const M = CompareSpatial
using InteractiveUtils: code_native
using LinearAlgebra: BLAS
module G2 end
module G4 end
const simple = """    # Scaled distances in practical meshes can be squared without overflow or underflow.
    @inbounds for i in 1:8r
        dx, dy = x - lattice.shifts[offset + i]
        distances[i] = sqrt(dx * dx + dy * dy)
    end
"""
const g4 = replace(M.g2_source,M.distance_region=>simple)
@assert M.current_pgf in (M.g2_source,g4) && g4 != M.g2_source
for (mod,src) in ((G2,M.g2_source),(G4,g4))
    M.spatial_kernel(mod,src)
    M.load_spatial(mod,M.active_source)
end

function simd(io)
    println(io,"Julia $VERSION, $(Sys.CPU_NAME)")
    for p in (G2.PGF,G4.PGF)
        types = (Int,p.SV2,p.SpatialLattice,Vector{Float64})
        asm = sprint(io->code_native(io,p._jkring,types;debuginfo=:none))
        println(io,p)
        for line in split(asm,'\n')
            occursin("sqrt",line) && println(io,strip(line))
        end
    end
end

function run_suite(path,names;large=false,n=6)
    BLAS.set_num_threads(1)
    ispath(path) && error("Choose a new output file")
    meta = (M.blob(M.g2_source),M.blob(g4),M.blob(M.active_source),VERSION,Sys.CPU_NAME,Threads.nthreads())
    open(path,"w") do io
        println(io,"reference,pgf,zint,julia,cpu,threads,case,pairs,mode,round,attempt,variant,ms,bytes,gc_ms,spatial_ms")
        for name in names
            M.measure(io,name,meta,n,(G2,G4),large,("G2","G4"))
            GC.gc()
        end
    end
end
if abspath(PROGRAM_FILE)==@__FILE__
    if first(ARGS)=="--simd"
        open(simd,ARGS[2],"w")
    else
        large = first(ARGS)=="--large"
        large && popfirst!(ARGS)
        run_suite(popfirst!(ARGS),Symbol.(ARGS);large)
    end
end
end
