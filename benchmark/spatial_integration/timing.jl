# Shared by the historical experiments and the Git revision comparison.
include("baseline.jl")
const S = SpatialBaseline
const F = S.F
using PSSFSS
using LinearAlgebra: BLAS

function direct(fn,args)
    sh,rwg = args[7:8]
    t = @timed fn(sh,rwg,true)
    iszero(t.compile_time) || return nothing
    return (1000t.time,t.bytes,1000t.gctime,"")
end
function full(fn,args)
    t = F.sample(fn,args)
    isnothing(t) && return nothing
    return (t.total,"",t.gc,t.spatial)
end

const orders = ((1,2,3),(3,2,1),(2,3,1),(1,3,2),(3,1,2),(2,1,3))
function trial_order(count,large,accepted)
    if count == 4
        return map(j -> mod1(j+accepted,4),(1,2,4,3))
    end
    count == 2 && return iseven(accepted) ? (1,2) : (2,1)
    return orders[large ? 2accepted+1 : accepted+1]
end
function measure(io,name,meta,n,mods,large,variants)
    args = F.prepare(S.cases[name]())
    sh,rwg = args[7:8]
    println(name," ",rwg.nufp," pairs")
    fills = map(m->sh.class=='J' ? m.FillZY.fillz : m.FillZY.filly,mods)
    spatial = map(m->m.Zint.filljk!,mods)
    full(first(fills),args)
    ref = map(copy,S.outputs(sh))
    matrix = copy(rwg.zorymat)
    function verify(mode,label)
        foreach(S.outputs(sh),ref,S.fields) do x,y,k
            S.check(x,y,"$name $label $k")
        end
        mode == :full && S.check(rwg.zorymat,matrix,"$name $label matrix")
    end
    for i in eachindex(mods)
        i==1 || full(fills[i],args)
        verify(:full,i)
        if !large
            direct(spatial[i],args)
            verify(:direct,i)
        end
    end
    GC.gc()
    for mode in (large ? (:full,) : (:direct,:full))
        accepted = 0
        for attempt in 1:n+10
            order = trial_order(length(mods),large,accepted)
            rows = Tuple[]
            for i in order
                t = mode == :direct ? direct(spatial[i],args) : full(fills[i],args)
                verify(mode,i)
                isnothing(t) && break
                push!(rows,(meta...,name,rwg.nufp,mode,accepted+1,attempt,variants[i],t...))
            end
            length(rows)==length(mods) || continue
            for row in rows
                println(io,join(row,','))
            end
            flush(io)
            accepted += 1
            accepted == n && break
        end
        accepted == n || error("Too many compilation discards")
    end
end
