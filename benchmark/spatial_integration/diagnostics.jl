module SpatialDiagnostics
include("compare.jl")
const B = CompareSpatial.S
const A = CompareSpatial.A
using Profile, Unitful
using PSSFSS
using .CompareSpatial.A.PGF: _jkring, jkringmax
using LinearAlgebra: norm, BLAS

# Instrument a private copy of the production loop. Keep _jkring untouched.
const histogram = zeros(Int,jkringmax)
pgf = CompareSpatial.source("PGF")
body = match(r"(?ms)^function jksums\(.*?^end\b",pgf).match
Base.include_string(@__MODULE__,replace(body,"return (jsum, ksum)" =>
    "histogram[rsave] += 1\n    return (jsum, ksum)"))
zint = CompareSpatial.source("Zint")
Base.include_string(@__MODULE__,replace(zint,
    "using ..PGF: jksums, jkringmax" => "using ..SpatialDiagnostics: jksums, jkringmax",
    r"using \.\.(Sheets|Layers|RWG|UnitVectors):" => s"using PSSFSS.\1:"))

function diagnose(stem,names=keys(B.cases)[1:8])
    @assert Threads.nthreads()==1
    BLAS.set_num_threads(1)
    csv, profile = stem*".csv", stem*".txt"
    (ispath(csv) || ispath(profile)) && error("Choose a new output stem")
    open(csv,"w") do io
        println(io,"case,pairs,ring,calls,noncentral_terms")
        open(profile,"w") do out
            for name in names
                args = B.F.prepare(B.cases[name]())
                sh, rwg = args[7:8]
                sh.ψ₁, sh.ψ₂ = args[5:6]
                sh.u = args[2] / B.F.ustrip(Float64, sh.units, 1u"m")
                A.Zint.filljk!(sh,rwg,true)
                ref = map(copy,B.outputs(sh))
                fill!(histogram,0)
                Zint.filljk!(sh,rwg,true)
                foreach(B.check,B.outputs(sh),ref,B.fields)
                @assert sum(histogram)==7*rwg.nufp
                for r in findall(!iszero,histogram)
                    println(io,join((name,rwg.nufp,r,histogram[r],4r*(r+1)*histogram[r]),','))
                end
                flush(io)
                name in (:disk_xy,:disk_normal) || continue
                Profile.clear()
                @profile for _ in 1:5
                    A.Zint.filljk!(sh,rwg,true)
                end
                println(out,name)
                Profile.print(out; format=:flat,sortedby=:count,mincount=10)
            end
        end
    end
end
if abspath(PROGRAM_FILE) == @__FILE__
    diagnose(only(ARGS))
end
end
