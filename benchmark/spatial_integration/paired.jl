include("summarize.jl")

function paired(group,labels)
    @assert length(group)==12
    for k in 1:6
        a,b = group[2k-1:2k]
        @assert a.round==b.round==string(k) && a.attempt==b.attempt
        @assert (a.variant,b.variant)==(isodd(k) ? labels : reverse(labels))
    end
    a,g = map(v -> filter(r->r.variant==v,group),labels)
    x,y = mid(a,:ms),mid(g,:ms)
    wins = count(num(u.ms)>num(v.ms) for (u,v) in zip(a,g))
    (;x,y,speed=x/y,wins,a,g)
end
