module ReleaseWorker
using PSSFSS, LinearAlgebra, SHA
using Test: TestLogger
include("../graph_coloring/test_cases.jl")

struct Capture
    logger::TestLogger
end
PSSFSS.Log.pssfss_logger(c::Capture) = c.logger

function prepare(name)
    if name == :jerusalem
        # Simon (2024), Listing 1, including the original steering order.
        c = jerusalem_wang_werner(ntri=3400)
        return ([c.layers[1],c.sheet,c.layers[2:end]...],2,1:0.05:20,(ϕ=1,θ=45))
    end
    if name == :filter
        sh = loadedcross(class='M', w=0.023, L1=0.8, L2=0.14,
                         s1=[0.861,0.0], s2=[0.0,0.861], ntri=2400, units=cm)
        outer() = Layer(ϵᵣ=1.3, width=1.1cm)
        stack = [Layer(),outer(),sh,Layer(ϵᵣ=1.9,width=0.6cm),sh,outer(),Layer()]
        return (stack,3,1:0.1:20,(ϕ=0,θ=0))
    end
    strip = name in (:strip_normal,:strip_xy)
    c = strip ? symmetric_strip(100) : name == :rings_xy ? split_ring() : absorber_disk()
    angles = name in (:disk_normal,:strip_normal) ? (θ=0.,ϕ=0.) :
             name == :rings_xy ? (θ=30.,ϕ=65.) : (θ=45.,ϕ=30.)
    grid = strip ? (0.4:0.002:0.6) : (4.0:0.02:6.0)
    ([c.layers[1:c.s]...,c.sheet,c.layers[c.s+1:end]...],c.s+1,grid,angles)
end

const inputs = Dict{Symbol,Any}()
function setup(name,project,nt,nb)
    @assert realpath(pkgdir(PSSFSS)) == realpath(project)
    BLAS.set_num_threads(nb)
    @assert Threads.nthreads()==nt && BLAS.get_num_threads()==nb
    stack,k,grid,angles = inputs[name] = prepare(name)
    sh = stack[k]
    geom = bytes2hex(sha256(vcat(reinterpret(UInt8,sh.ρ),reinterpret(UInt8,vec(sh.fv)))))
    (;geom,faces=facecount(sh),angles,blas=string(BLAS.get_config()),cpu=Sys.CPU_NAME)
end

function mesh(path)
    stack,k = inputs[:filter]
    sh = stack[k]
    open(path,"w") do io
        println(io,"x1_cm,y1_cm,x2_cm,y2_cm,x3_cm,y3_cm")
        for vertices in eachcol(sh.fv)
            println(io,join((x for i in vertices for x in sh.ρ[i]),','))
        end
    end
end

function sample(name)
    stack,k,grid,angles = inputs[name]
    run(deepcopy(stack),k,grid,angles)
end
outputs(results) = extract_result(results,@outputs FGHz s11db(v,v) s21db(v,v) s21db(tm,tm))
function run(stack,k,grid,angles)
    sh = stack[k]
    @assert count(x->x===sh,stack)==(length(stack)==7 ? 2 : 1)
    @assert isempty(sh.J)
    logfile = Capture(TestLogger(min_level=PSSFSS.Log.FileLevel))
    GC.gc()
    t = @timed analyze(stack,grid,angles;logfile,fastsweep=true,resultfile=devnull,showprogress=false)
    @assert [r.FGHz for r in t.value] == grid
    msgs = [string(e.message) for e in logfile.logger.logs if e.level==PSSFSS.Log.FileLevel]
    knots = [parse(Float64,m[1]) for s in msgs for m in eachmatch(r"^  ([0-9.eE+-]+) GHz$",s)]
    times(label) = [parse(Float64,first(split(s))) for s in msgs if occursin(label,s)]
    spatial = times("seconds for spatial face integrals")
    fills = times("seconds total matrix fill time")
    lu = times("seconds to factor matrix")
    @assert allunique(knots) && 0<length(knots)<=length(grid)
    @assert length(spatial)==(iszero(angles.θ) ? 1 : length(knots))
    @assert length(fills)==length(lu)==length(knots)*count(x->x===sh,stack)
    vv = outputs(t.value)
    gsm = [r.gsm[i,j][a,b] for a=1:2,b=1:2,i=1:2,j=1:2,r in t.value]
    @assert all(isfinite,gsm)
    (;seconds=t.time,gc=t.gctime,bytes=t.bytes,compile=t.compile_time,knots,
      spatial=sum(spatial),integrations=length(spatial),fill=sum(fills),lu=sum(lu),
      pairs=length(sh.J),gsm,vv)
end
end
nothing
