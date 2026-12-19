module SpatialKernels
include("baseline.jl")
const B = SpatialBaseline
using PSSFSS.Zint: vtxcrd
using PSSFSS.PGF: jksums, _jkring
using Statistics: mean
using Unitful
using LinearAlgebra: BLAS

# One real quadrature point from each pair. The centroid includes self interactions.
function points(sh,rwg,u)
    pairs = CartesianIndices(rwg.ufpm)
    map(rwg.ufp2fp) do group
        m,s = Tuple(pairs[first(group)])
        a,b,c = vtxcrd(s,sh)
        rt = a + (b-a)*0.33333333333333330 + (c-a)*0.33333333333333333
        u*(mean(vtxcrd(m,sh))-rt)
    end
end

whole(x,a,b,p,q) = jksums(x,p,q,a,b,true)
ring7(x,a,b,p,q) = _jkring(7,x,a,b,p,q)
function batch!(out,func::F,x,params) where F
    for i in eachindex(x)
        out[i] = func(x[i],params...)
    end
end
function measure(io,name,func,points,params)
    out = Vector{NTuple{2,ComplexF64}}(undef,length(points))
    batch!(out,func,points,params)
    ref = copy(out)
    @assert all(t->all(isfinite,t),ref)
    hash = B.digest(ref)
    n = 0
    for attempt in 1:15
        t = @timed batch!(out,func,points,params)
        iszero(t.compile_time) || continue
        B.check(out,ref,name)
        n += 1
        println(io,join((name,nameof(func),length(out),n,attempt,1e9*t.time/length(out),
                         t.bytes,1000t.gctime,hash),','))
        n==5 && return
    end
    error("Too many compilation discards")
end
function run_suite(path)
    @assert Threads.nthreads()==1
    BLAS.set_num_threads(1)
    ispath(path) && error("Choose a new output path")
    open(path,"w") do io
        println(io,"case,kernel,calls,sample,attempt,ns_per_call,bytes,gc_ms,sha256")
        for name in (:disk_xy,:disk_x,:disk_normal,:strip_xy,:strip_normal)
            args = B.F.prepare(B.cases[name]())
            sh,rwg = args[7:8]
            u = args[2]/ustrip(Float64,sh.units,1u"m")
            x = points(sh,rwg,u)
            params = (u*sh.s₁,u*sh.s₂,args[5],args[6])
            for func in (whole,ring7)
                measure(io,name,func,x,params)
            end
        end
    end
end
if abspath(PROGRAM_FILE) == @__FILE__
    run_suite(only(ARGS))
end
end
