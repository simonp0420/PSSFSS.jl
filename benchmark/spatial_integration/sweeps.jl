module FinalSweeps
include("regression.jl")
const M = SpatialRegression
using PSSFSS
using Test: TestLogger
using LinearAlgebra: BLAS

# Use the same driver and solver dependencies, varying only the fill bindings.
module Original
using ..SpatialRegression.Reference.FillZY: fillz, filly
end

# Untimed replay. Keep independent sheet caches from the first call onward.
# Both fills clear and return the same RWG matrix, so copy the reference before calling the candidate.
module Checked
import ..SpatialRegression as M
const other = Ref{Union{Nothing,M.S.RWGSheet}}(nothing)
const count_fills = Ref(0)
function check_fill(a,g,k0,u,layers,s,p1,p2,sheet,rwg)
    isnothing(other[]) && (other[] = deepcopy(sheet))
    matrix = copy(a(k0,u,layers,s,p1,p2,sheet,rwg))
    result = g(k0,u,layers,s,p1,p2,other[],rwg)
    M.S.check(matrix,result,:matrix)
    foreach(M.S.check,M.S.outputs(sheet),M.S.outputs(other[]),M.S.fields)
    count_fills[] += 1
    return result
end
fillz(args...) = check_fill(M.Reference.FillZY.fillz,PSSFSS.FillZY.fillz,args...)
filly(args...) = check_fill(M.Reference.FillZY.filly,PSSFSS.FillZY.filly,args...)
end
for mod in (Original,Checked)
    src = M.working("PSSFSS")
    imports = match(r"(?ms)^using Reexport.*?(?=^export analyze)",src).match
    imports = replace(imports,r"(?m)^include[^\n]*$"=>"","@reexport "=>"",
                      "using .FillZY: fillz, filly"=>"","using ."=>"using PSSFSS.")
    driver = match(r"(?ms)^function analyze\(.*?^function calculate_mtype_gsm\(.*?^end\b",src).match
    preamble = """
    Base.Experimental.@optlevel 3
    import PSSFSS
    using PSSFSS: _is_ijulia, run_environment, getsttuple, check_inputs, unique_indices,
                  get_gbldup, report_layers_sheets
    """
    Base.include_string(mod,preamble * imports * "\n" * driver,"$mod/PSSFSS.jl")
end

struct Capture
    logger::TestLogger
end
PSSFSS.Log.pssfss_logger(c::Capture) = c.logger

function sample(fn,c,grid,ref)
    sheet = deepcopy(c.sheet)
    strata = Any[c.layers[1:c.s]...,sheet,c.layers[c.s+1:end]...]
    steering = (θ=c.θ,ϕ=c.ϕ)
    logfile = Capture(TestLogger(min_level=PSSFSS.Log.FileLevel))
    t = @timed fn(strata,grid,steering; logfile,resultfile=devnull,showprogress=false,fastsweep=true)
    knots = Float64[]
    times = Float64[]
    for entry in logfile.logger.logs
        entry.level == PSSFSS.Log.FileLevel || continue
        m = match(r"^  ([0-9.eE+-]+) GHz$",entry.message)
        isnothing(m) || push!(knots,parse(Float64,m[1]))
        m = match(r"^\s*([0-9.eE+-]+) seconds for spatial face integrals$",entry.message)
        isnothing(m) || push!(times,parse(Float64,m[1]))
    end
    @assert !isempty(knots) && allunique(knots) && length(knots)<length(grid)
    # The verification driver logs both fills at each recomputation.
    copies = fn === Checked.analyze ? 2 : 1
    @assert length(times) == copies * (iszero(c.θ) ? 1 : length(knots))
    @assert [r.FGHz for r in t.value] == grid
    blocks = [r.gsm[i,j] for r in t.value, i in 1:2, j in 1:2]
    @assert all(b -> all(isfinite,b),blocks)
    arrays = M.S.outputs(sheet)
    if isnothing(ref)
        return (;knots,blocks,arrays)
    end
    @assert knots == ref.knots
    for i in eachindex(blocks)
        M.S.check(blocks[i],ref.blocks[i],i)
    end
    foreach(M.S.check,arrays,ref.arrays,M.S.fields)
    iszero(t.compile_time) || return nothing
    (1000t.time,t.bytes,1000t.gctime,1000sum(times),length(times),length(knots),join(knots,'/'))
end

function run_suite(path,names=(:disk_858_xy,:disk_858_normal,:rings_xy);n=6)
    BLAS.set_num_threads(1)
    grid = 4.0:0.02:6.0
    meta = M.metadata()
    open(path,"w") do io
        println(io,"reference,pgf,zint,fillzy,driver,julia,cpu,threads,case,round,attempt,variant,ms,bytes,gc_ms,spatial_ms,fills,analyzed,knots")
        for name in names
            c = M.S.cases[name]()
            ref = sample(Original.analyze,c,grid,nothing)
            sample(PSSFSS.analyze,c,grid,ref)
            Checked.other[] = nothing
            Checked.count_fills[] = 0
            sample(Checked.analyze,c,grid,ref)
            @assert Checked.count_fills[] == length(ref.knots)
            Checked.other[] = nothing
            GC.gc()
            @info "Warm sweep" name analyses=length(ref.knots)
            accepted = attempt = 0
            while accepted<n
                attempt += 1
                attempt <= n+10 || error("Persistent compilation")
                order = iseven(accepted) ? (1,2) : (2,1)
                samples = map(i -> sample((Original.analyze,PSSFSS.analyze)[i],c,grid,ref),order)
                any(isnothing,samples) && continue
                accepted += 1
                for (i,s) in zip(order,samples)
                    println(io,join((meta...,name,accepted,attempt,M.labels[i],s...),','))
                end
                flush(io)
            end
        end
    end
end
if abspath(PROGRAM_FILE)==@__FILE__
    args = M.positional
    isempty(args) && error("Expected [--ref REV] OUTPUT.csv [CASE ...]")
    ispath(first(args)) && error("Choose a new output file")
    length(args)==1 ? run_suite(first(args)) : run_suite(first(args),Symbol.(args[2:end]))
end
end
