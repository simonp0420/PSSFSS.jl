# Production check against the Git revision passed to sweeps.jl via --ref.
include("sweeps.jl")
using PSSFSS, InteractiveUtils
let p = PSSFSS.PGF
    types = (Int,p.SV2,p.SpatialLattice,Vector{Float64})
    asm = sprint(io->code_native(io,p._jkring,types;debuginfo=:none))
    println("Production square roots on ", Sys.CPU_NAME)
    foreach(println,filter(line->occursin("sqrt",line),split(asm,'\n')))
end
# One paired check per case. Discard timings because these are verification runs.
mktempdir() do dir
    FinalSweeps.run_suite(joinpath(dir,"check.csv"),(:disk_xy,:disk_normal,:rings_xy);n=1)
end
println("Production sweeps verified against ",FinalSweeps.M.revision)
