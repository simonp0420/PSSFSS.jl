module ProfileF2
include("compare.jl")
const M = CompareSpatial
const S = M.S
using Profile, PSSFSS, LinearAlgebra, Unitful

function run_suite(path)
    @assert Threads.nthreads()==1
    BLAS.set_num_threads(1)
    ids = [M.blob(M.f2_pgf),M.blob(M.active_source)]
    @assert ids == ["31ccab5b91b8677b845751e17c46172014e20ba5","1c8dc80fba94c18d05544c1abeb7e62494692ef1"]
    ispath(path) && error("Choose a fresh path")
    open(path,"w") do io
        println(io,VERSION," ",Sys.CPU_NAME," ",join(ids," "))
        for name in (:disk_xy,:disk_normal,:strip_xy)
            args = S.F.prepare(S.cases[name]())
            sh,rwg = args[7:8]
            sh.ψ₁,sh.ψ₂ = args[5:6]
            sh.u = args[2]/ustrip(Float64,sh.units,1u"m")
            M.F2.Zint.filljk!(sh,rwg,true)
            ref = map(copy,S.outputs(sh))
            GC.gc()
            Profile.clear()
            @profile for _ in 1:16
                M.F2.Zint.filljk!(sh,rwg,true)
            end
            foreach(S.check,S.outputs(sh),ref,S.fields)
            println(io,name)
            Profile.print(io;format=:flat,sortedby=:count,mincount=10)
        end
    end
end
if abspath(PROGRAM_FILE)==@__FILE__
    run_suite(only(ARGS))
end
end
