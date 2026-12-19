module SpatialBaseline
include("../graph_coloring/run_benchmarks.jl")
const F = FillBenchmarks
using PSSFSS
using PSSFSS.Zint: filljk!
using LinearAlgebra: BLAS
using SHA

oblique(c, θ=45.0, ϕ=30.0) = (; c..., θ, ϕ)
function skew()
    sheet = polyring(; units=mm, sides=24, a=[0.0], b=[7.0], s1=[20,0],
                     s2=[6,20], ntri=180, class='J', fufp=false)
    return (; sheet, layers=[Layer(), Layer()], s=1, GHz=5.0, θ=60.0, ϕ=35.0)
end
const cases = (
    disk_xy = () -> oblique(F.absorber_disk(ntri=180)),
    disk_x = () -> oblique(F.absorber_disk(ntri=180), 45.0, 0.0),
    disk_normal = () -> F.absorber_disk(ntri=180),
    skew = skew,
    strip_xy = () -> oblique(F.symmetric_strip(100)),
    strip_normal = () -> F.symmetric_strip(100),
    rings_xy = () -> oblique(F.split_ring(), 30.0, 65.0),
    cross = F.jerusalem_wang_werner,
    disk_858_xy = () -> oblique(F.absorber_disk()),
    disk_858_normal = F.absorber_disk,
    large_xy = () -> oblique(F.absorber_disk(ntri=3000)),
    large_normal = () -> F.absorber_disk(ntri=3000))
const fields = (:J, :J_ξ, :J_η, :K, :K_ξ, :K_η, :ρ_r, :rinv)
outputs(sh) = map(k -> getproperty(sh,k), fields)
bytes(a) = reinterpret(UInt8, vec(a))
digest(a) = bytes2hex(sha256(bytes(a)))
function check(a,b,label)
    bytes(a) == bytes(b) || error("Changed bits in $label")
end

function measure(io, name, meta, count)
    c = cases[name]()
    args = F.prepare(c)
    sh, rwg = args[7:8]
    fn = sh.class == 'J' ? F.fillz : F.filly
    println(name, " ", rwg.nufp, " pairs")
    F.sample(fn,args)
    filljk!(sh,rwg,true)
    ref = map(copy, outputs(sh))
    matrix = copy(rwg.zorymat)
    all(a -> all(isfinite, reinterpret(Float64,vec(a))), (ref...,matrix)) || error("Nonfinite")
    hashes = map(digest,(ref...,matrix))
    GC.gc()
    for mode in (:direct,:full)
        accepted = 0
        for attempt in 1:count+10
            if mode == :direct
                t = @timed filljk!(sh,rwg,true)
                iszero(t.compile_time) || continue
                times = (1000t.time,t.bytes,1000t.gctime,"","","","")
            else
                f = F.sample(fn,args)
                isnothing(f) && continue
                check(rwg.zorymat,matrix,:matrix)
                times = ("","",f.gc,f.total,f.spatial,f.spectral,f.assembly)
            end
            foreach(check,outputs(sh),ref,fields)
            accepted += 1
            println(io,join((meta...,name,sh.class,c.GHz,c.θ,c.ϕ,sh.ψ₁,sh.ψ₂,sh.u,
                facecount(sh),size(matrix,1),sh.fufp,rwg.nufp,mode,accepted,attempt,
                times...,hashes...),','))
            flush(io)
            accepted == count && break
        end
        accepted == count || error("Too many compilation discards")
    end
end

function run_suite(path, names=keys(cases)[1:8]; count=5)
    BLAS.set_num_threads(1)
    root = normpath(joinpath(@__DIR__,"../.."))
    @assert samefile(pkgdir(PSSFSS),root)
    blobs = [readchomp(`git -C $root hash-object src/$file.jl`) for file in ("Zint","PGF","FillZY","RWG")]
    meta = (readchomp(`git -C $root rev-parse HEAD`),blobs...,VERSION,Sys.CPU_NAME,Threads.nthreads())
    mkpath(dirname(abspath(path)))
    ispath(path) && error("Choose a new output path")
    open(path,"w") do io
        println(io,"commit,zint,pgf,fillzy,rwg,julia,cpu,threads,case,class,GHz,theta,phi,psi1,psi2,u_local,faces,rwgs,fufp,pairs,mode,sample,attempt,direct_ms,bytes,gc_ms,full_ms,spatial_ms,spectral_ms,assembly_ms,",join((fields...,:matrix),','))
        for name in names
            measure(io,name,meta,count)
            GC.gc()
        end
    end
end
if abspath(PROGRAM_FILE) == @__FILE__
    names = length(ARGS)==1 ? keys(cases)[1:8] : Symbol.(ARGS[2:end])
    run_suite(ARGS[1],names)
end
end
