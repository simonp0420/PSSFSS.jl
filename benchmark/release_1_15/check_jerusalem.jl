# Untimed spot checks at the largest complex and TM dB differences.
include("compare.jl")
function check(out)
    mktempdir() do tmp
        results = map(revisions) do ref
            w = start(tmp,ref)
            try
                remote(w.pid,quote
                    ReleaseWorker.setup(:jerusalem,$(w.dir),$nt,$nb)
                    let (stack,k,grid,angles)=ReleaseWorker.inputs[:jerusalem]
                        r = ReleaseWorker.analyze(stack,[5.55,6.10],angles;fastsweep=false,
                            logfile=devnull,resultfile=devnull,showprogress=false)
                        values = [x.gsm[i,j][a,b] for a=1:2,b=1:2,i=1:2,j=1:2,x in r]
                        (;gsm=values,vv=ReleaseWorker.outputs(r))
                    end
                end)
            finally
                rmprocs(w.pid)
            end
        end
        save_outputs(joinpath(out,"jerusalem_direct.csv"),results)
        println("Maximum absolute difference ",maximum(abs,results[1].gsm-results[2].gsm))
    end
end
check(only(ARGS))
