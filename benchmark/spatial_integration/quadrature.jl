module Quadrature
include("compare.jl")
const M = CompareSpatial
using PSSFSS
using LinearAlgebra: BLAS
module G1 end
module G2 end
module G3 end

@assert M.blob(M.active_source)=="1c8dc80fba94c18d05544c1abeb7e62494692ef1"
@assert M.blob(M.f2_pgf)==M.c_pgf
const g2 = M.measured_pgf
@assert M.blob(g2)=="8d3b68a1bef1b37be3f432ebc43d6c269ec96f71"

# G1 takes scratch storage once per sum but retains F2's distance loop.
const norms = match(r"(?ms)^    # Each ring has 8r points.*?(?=^    return _sumring)",M.f2_loop).match
const g1 = replace(g2,r"(?ms)^    # Keep the common path.*?(?=^    return _sumring)"=>norms)
@assert g1 != g2
M.spatial_kernel(G1,g1)
M.load_spatial(G1,M.active_source)

# G3 processes a ring for every unconverged point before advancing.
const init = match(r"(?ms)^    small = 1e-5.*?(?=^    # Begin loop over summation lattice rings)",g2).match
const batch = "function central(uρ⃗₀₀,extract)\n" * init * "return jsum,ksum\nend\n" *
              read(joinpath(@__DIR__,"batched.jl"),String)
M.spatial_kernel(G3,g2,batch)
const z3 = replace(M.active_source,
    "using ..PGF: jksums,"=>"using ..PGF: batch_sums,",
    r"(?ms)^        @inbounds for i ∈ eachindex\(ξ\).*?^            Jsum, Ksum = jksums\(uρ00, lattice, clsflg\)"=>
"""        points = map(ξ,η) do x,y
            ulocal * (rmc - (rs[1] + rs21*x + rs31*y))
        end
        js,ks = batch_sums(points,lattice,clsflg)
        @inbounds for i in eachindex(ξ)
            Jsum,Ksum = js[i],ks[i]""")
@assert occursin("js,ks = batch_sums",z3)
M.load_spatial(G3,z3)
M.spatial_kernel(G2,g2)
M.load_spatial(G2,M.active_source)
const mods = (M.F2,G1,G2,G3)
const labels = ("F2","G1","G2","G3")

function run_suite(path,names;large=false)
    BLAS.set_num_threads(1)
    ispath(path) && error("Choose a new output file")
    meta = (M.c_pgf,M.blob(g2),M.blob(M.active_source),VERSION,Sys.CPU_NAME,Threads.nthreads())
    open(path,"w") do io
        println(io,"reference,pgf,zint,julia,cpu,threads,case,pairs,mode,round,attempt,variant,ms,bytes,gc_ms,spatial_ms")
        for name in names
            M.measure(io,name,meta,4,mods,large,labels)
            GC.gc()
        end
    end
end
if abspath(PROGRAM_FILE)==@__FILE__
    large = first(ARGS)=="--large"
    large && popfirst!(ARGS)
    run_suite(popfirst!(ARGS),Symbol.(ARGS);large)
end
end
