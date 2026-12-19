using Distributed, Tar, SHA

const root = normpath(joinpath(@__DIR__,"../.."))
const revisions = ("v1.14.2","99555b7f605323a6ec4f6367606a168516161054")
const cases = (:filter,:disk_xy,:disk_normal,:rings_xy,:strip_xy,:strip_normal,:jerusalem)
const nt, nb = 28, 8
const labels = ("v1.14.2","main")
csv(io,row...) = println(io,join(row,','))
remote(pid,expr) = remotecall_fetch(Core.eval,pid,Main,expr)

function start(tmp,ref)
    commit = readchomp(`git -C $root rev-parse --verify $(ref*"^{commit}")`)
    dir = joinpath(tmp,commit)
    Tar.extract(`git -C $root archive --format=tar $commit Project.toml src`,dir)
    cp(joinpath(root,"Manifest.toml"),joinpath(dir,"Manifest.toml"))
    pid = only(addprocs(1;exeflags=`--project=$dir --startup-file=no --threads=$nt,0`))
    remotecall_fetch(Base.include,pid,Main,joinpath(@__DIR__,"worker.jl"))
    (;pid,commit,dir)
end

function save_outputs(path,results)
    open(path,"w") do io
        csv(io,"version","GHz","s11vv_dB","s21vv_dB","s21tm_dB",
            ("s$(i)$(j)_$(a)$(b)_$part" for j=1:2 for i=1:2 for b=1:2 for a=1:2 for part in ("re","im"))...)
        for i in 1:2
            x = results[i]
            for k in axes(x.vv,1)
                csv(io,labels[i],x.vv[k,:]...,
                    (v for z in view(x.gsm,:,:,:,:,k) for v in (real(z),imag(z)))...)
            end
        end
    end
end

function compare(ws,out,name,n)
    @assert name in cases
    file = joinpath(out,"$name.csv")
    ispath(file) && error("Choose a new directory for $name")
    setup = [remote(w.pid,:(ReleaseWorker.setup($(QuoteNode(name)),$(w.dir),$nt,$nb))) for w in ws]
    @assert setup[1]==setup[2]
    config = setup[1]
    println(name," ",config.faces," faces ",config.blas)
    if name==:filter
        mesh = abspath(joinpath(out,"mesh.csv"))
        remote(ws[2].pid,:(ReleaseWorker.mesh($mesh)))
    end
    function trial(i)
        x = remote(ws[i].pid,:(ReleaseWorker.sample($(QuoteNode(name)))))
        println("  ",labels[i]," ",round(x.seconds;digits=3)," s, ",length(x.knots)," analyses, compilation ",x.compile)
        flush(stdout)
        x
    end
    warm = trial.(1:2)
    @assert warm[1].pairs==warm[2].pairs>0
    @assert warm[1].vv[:,1]==warm[2].vv[:,1]
    open(file,"w") do io
        println(io,"version,commit,julia,cpu,threads,blas_threads,case,theta,phi,faces,pairs,mesh_sha256,requested,round,attempt,seconds,gc_s,bytes,compile_s,spatial_s,fill_s,factor_s,integrations,analyzed,knots,repeat_max,pair_max,bitwise_equal")
        accepted = 0
        for attempt in 1:n+6
            order = iseven(accepted) ? (1,2) : (2,1)
            results = similar(warm)
            for i in order
                x = results[i] = trial(i)
                @assert x.knots==warm[i].knots && x.pairs==warm[i].pairs
            end
            any(x->!iszero(x.compile),results) && continue
            accepted += 1
            err = maximum(abs,results[1].gsm-results[2].gsm)
            equal = isequal(results[1].gsm,results[2].gsm)
            accepted==1 && save_outputs(joinpath(out,"$(name)_gsm.csv"),results)
            for i in order
                x = results[i]
                repeat = maximum(abs,x.gsm-warm[i].gsm)
                csv(io,labels[i],ws[i].commit,VERSION,config.cpu,nt,nb,name,config.angles.θ,config.angles.ϕ,
                    config.faces,x.pairs,config.geom,size(x.vv,1),accepted,attempt,x.seconds,x.gc,x.bytes,
                    x.compile,x.spatial,x.fill,x.lu,x.integrations,length(x.knots),join(x.knots,'/'),repeat,err,equal)
            end
            flush(io)
            accepted==n && return
        end
        error("Persistent compilation")
    end
end

function main(out,names)
    mkpath(out)
    mktempdir() do tmp
        ws = [start(tmp,ref) for ref in revisions]
        try
            for name in names
                compare(ws,out,name,4)
            end
        finally
            rmprocs([w.pid for w in ws])
        end
    end
end
if abspath(PROGRAM_FILE)==@__FILE__
    main(ARGS[1],length(ARGS)>1 ? Symbol.(ARGS[2:end]) : cases)
end
