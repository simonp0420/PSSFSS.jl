include("../spatial_integration/summarize.jl")
const labels = ("v1.14.2","main")
const names = ("jerusalem"=>"Jerusalem cross · oblique",
               "filter"=>"Loaded cross · normal", "disk_xy"=>"Disk · oblique",
               "disk_normal"=>"Disk · normal", "rings_xy"=>"Split ring · oblique",
               "strip_xy"=>"Strip · oblique", "strip_normal"=>"Strip · normal")
byversion(data) = map(v->filter(r->r.version==v,data),labels)
fmt(x) = @sprintf("%.3g",x)

function differences(io,dir,name,a,b)
    old,new = byversion(rows(joinpath(dir,name*"_gsm.csv")))
    @assert length(old)==length(new)==parse(Int,a.requested)
    @assert getproperty.(old,:GHz)==getproperty.(new,:GHz)
    knots(r) = split(r.knots,'/')
    common = intersect(knots(a),knots(b))
    mask = [r.GHz in common for r in old]
    @assert count(mask)==length(common)>0
    changed = 0
    peak = solved = 0.0
    low = Float64[]
    columns = filter(k->endswith(string(k),"_re"),keys(first(old)))
    @assert length(columns)==16
    for col in columns
        key = chop(string(col);tail=3)
        value(r) = complex(num(r[col]),num(r[Symbol(key*"_im")]))
        x,y = value.(old),value.(new)
        diff = x-y
        @assert all(isfinite,diff)
        errors = abs.(diff)
        maxima,i = findmax(errors)
        direct = maximum(errors[mask])
        small = min.(abs.(x),abs.(y))
        weak = errors[small .< 1e-3]
        tiny = errors[small .< 1e-8]
        append!(low,weak)
        n = count(.!isequal.(x,y))
        changed += n
        peak = max(peak,maxima)
        solved = max(solved,direct)
        optional(v) = isempty(v) ? "" : maximum(v)
        println(io,join((name,key,length(x),n,maxima,old[i].GHz,maximum(abs,real.(diff)),
            maximum(abs,imag.(diff)),direct,optional(errors[.!mask]),length(weak),
            optional(weak),length(tiny),optional(tiny)),','))
    end
    @assert peak==num(a.pair_max) && (changed==0)==parse(Bool,a.bitwise_equal)
    (changed,solved,isempty(low) ? "—" : fmt(maximum(low)))
end

function report(dir)
    times,phases,errors,detail = ntuple(_->IOBuffer(),4)
    println(detail,"case,component,points,different_bits,max_abs,worst_GHz,max_real,max_imag,max_common_solved,max_other,below_1e-3,max_abs_below_1e-3,below_1e-8,max_abs_below_1e-8")
    for (name,label) in names
        data = rows(joinpath(dir,name*".csv"))
        @assert length(data)==8
        for k in 1:4
            a,b = data[2k-1:2k]
            @assert (a.version,b.version)==(isodd(k) ? labels : reverse(labels))
            @assert a.round==b.round==string(k) && a.attempt==b.attempt
        end
        @assert all(r->r.case==name && iszero(num(r.compile_s)),data)
        firstrow = first(data)
        for key in (:mesh_sha256,:faces,:pairs,:requested,:theta,:phi,:julia,:cpu,:threads,:blas_threads)
            @assert allequal(r[key] for r in data)
        end
        old,new = byversion(data)
        for group in (old,new)
            @assert allequal(r.knots for r in group)
        end
        seconds(g) = mid(g,:seconds)
        x,y = seconds(old),seconds(new)
        wins = count(num(a.seconds)>num(b.seconds) for (a,b) in zip(old,new))
        counts(key) = join(unique(r[key] for r in data)," / ")
        @printf(times,"| %s | %s | %s | %s | %.3f | %.3f | %.2f× | %.1f%% | %d/4 |\n",
            label,firstrow.requested,counts(:analyzed),counts(:integrations),x,y,x/y,100*(1-y/x),wins)
        print(phases,"| $label | $(firstrow.faces) | $(firstrow.pairs) |")
        for key in (:spatial_s,:fill_s,:factor_s), g in (old,new)
            @printf(phases," %.3f |",mid(g,key))
        end
        println(phases)
        n,direct,weak = differences(detail,dir,name,first(old),first(new))
        same = first(old).knots==first(new).knots ? "Yes" : "No"
        peak = fmt(maximum(num(r.pair_max) for r in data))
        repeat = fmt(maximum(num(r.repeat_max) for r in data))
        println(errors,"| $label | $same | $n / $(16parse(Int,firstrow.requested)) | $peak | $(fmt(direct)) | $weak | $repeat |")
    end
    write(joinpath(dir,"accuracy.csv"),take!(detail))
    write(joinpath(dir,"comparison.md"),"""# End-to-end sweep comparison

Median seconds for four alternating pairs of complete `analyze` calls. Speedup divides the v1.14.2 median by the main median. Wins count the faster main runs. [Inputs and method](../README.md).

| Case | Requested | Analyzed | Integrations | v1.14.2 | Main | Speedup | Time saved | Wins |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|
$(String(take!(times)))
## Solver timers

Median cumulative seconds per sweep. Fill includes spatial integration. Factorization runs separately. Timers are rounded in the solver log. Geometry counts refer to one sheet.

| Case | Faces | Unique pairs | Spatial old | Spatial main | Fill old | Fill main | Factor old | Factor main |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|
$(String(take!(phases)))
## Scattering coefficients

Max Δ is the largest absolute complex difference across all pairs and all 16 coefficients. Repeat Δ measures changes from the corresponding warm-up. The first pair supplies bitwise counts, maxima at frequencies directly solved by both versions and maxima where either magnitude falls below −60 dB. A dash means no terms qualified. [Per-component results](accuracy.csv) include terms below −160 dB, real and imaginary parts and worst frequencies.

| Case | Same knot order | Different in first pair | Max Δ | Solved Δ | Below −60 dB Δ | Repeat Δ |
|:---|:---:|---:|---:|---:|---:|---:|
$(String(take!(errors)))""")
end

if abspath(PROGRAM_FILE)==@__FILE__
    report(isempty(ARGS) ? joinpath(@__DIR__,"results") : only(ARGS))
end
