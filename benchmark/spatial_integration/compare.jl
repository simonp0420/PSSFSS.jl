module CompareSpatial
include("timing.jl")
using SHA: sha1

const revision = "10126d637d1fdc132033c07e3b413696191c0240"
const root = pkgdir(PSSFSS)
source(file) = read(`git -C $root show $(revision):src/$file.jl`,String)

# Rebuild the two reference modules without modifying the checkout.
module A end
module B end
function load_variant(mod)
    pgf = first(split(source("PGF"),"function _jkringslow")) * "\nend\n"
    zint = source("Zint")
    if mod === B
        # B changes only the translation term. Keep the phase loop intact.
        pgf = replace(pgf,
            "us⃗₁, us⃗₂, extract, convtest" => "shifts, extract, convtest",
            "us⃗₁, us⃗₂, ψ₁, ψ₂)" => "shifts, ψ₁, ψ₂)",
            "us⃗₁::SV2, us⃗₂::SV2," => "shifts,",
            "(m * us⃗₁ + n * us⃗₂)" => "shifts[4r*(r-1) + i]")
        zint = replace(zint,
            "using ..PGF:" => "using PSSFSS.Rings: Ring\nusing ..PGF:",
            "us2 = ulocal * metal.s₂" => """us2 = ulocal * metal.s₂
    shifts = Vector{SV2}(undef, 4jkringmax*(jkringmax+1))
    k = 0
    for r in 1:jkringmax, (m,n) in Ring(r)
        k += 1
        shifts[k] = m*us1 + n*us2
    end""",
            "us1, us2, clsflg" => "shifts, clsflg")
    end
    for (file,code) in (("PGF",pgf),("Zint",zint),("FillZY",source("FillZY")))
        code = replace(code,r"using \.\.(Rings|Sheets|Layers|Constants|Log|RWG|UnitVectors):" => s"using PSSFSS.\1:",
                       "using PSSFSS.Zint:" => "using ..Zint:")
        Base.include_string(mod,code,"$mod/$file.jl")
    end
end
load_variant(A)
load_variant(B)

# C was measured before the solver edits were committed. Reconstruct it
# from A, then check the Git blob IDs recorded in grouped_28.csv.
module C end
module D1 end
module D2 end
module E end
const c_blob = "d9a251c2b17dd4f9f44440504a770895bd0ba29a"
const c_pgf = "31ccab5b91b8677b845751e17c46172014e20ba5"
blob(code) = bytes2hex(sha1("blob $(sizeof(code))\0" * code))
const c_source = replace(source("Zint"),
    "using ..PGF: jksums, jkringmax" => "using ..PGF: jksums, SpatialLattice",
    "us2 = ulocal * metal.s₂" => "us2 = ulocal * metal.s₂\n    lattice = SpatialLattice(us1, us2, metal.ψ₁, metal.ψ₂)",
    "jksums(uρ00, metal.ψ₁, metal.ψ₂, us1, us2, clsflg) # spatial sums" =>
        "jksums(uρ00, lattice, clsflg)")
@assert blob(c_source) == c_blob

const current_pgf = replace(read(joinpath(root,"src","PGF.jl"),String),"\r\n"=>"\n")
# Reconstruct the two distance loops, keeping the rest of PGF identical.
const distance_region = r"(?ms)^    # (?:Keep the common path|Scaled distances).*?(?=^    return _sumring)"
const g2_loop = replace(read(joinpath(@__DIR__,"g2_loop.jl"),String),"\r\n"=>"\n")
const g2_source = replace(current_pgf,distance_region=>g2_loop)
@assert blob(g2_source) == "900d23067840c2f81cff8ed96d79b5d0235fe548"
# Recover the measured source before the six G2 docstrings were added.
const measured_pgf = replace(g2_source,
    r"(?ms)^\"\"\"\n    (?:SpatialLattice|jksums\(uρ⃗₀₀, lattice|_jkring\(|_sumring\().*?^\"\"\"\n"=>"")
const f2_loop = replace(read(joinpath(@__DIR__,"f2_loop.jl"),String),"\r\n"=>"\n")
const loop_region = r"(?ms)^function jksums\(uρ⃗₀₀, lattice,.*?(?=^function _jkring\(r::Int, uρ⃗₀₀)"
const f2_pgf = replace(measured_pgf,loop_region=>f2_loop)
function spatial_kernel(mod,pgf,extra="")
    src = first(split(pgf,"function _jkringslow")) * "\n" * extra * "\nend\n"
    Base.include_string(mod,replace(src,"using .."=>"using PSSFSS."),"$mod/PGF.jl")
    return Base.invokelatest(getproperty,mod,:PGF)
end
module Original end
blob(f2_pgf) == c_pgf || error("Historical PGF mismatch. Use the study worktree or regression.jl --ref REV.")
const prior = spatial_kernel(Original,f2_pgf)
function load_spatial(mod,code,kernel=prior)
    isdefined(mod,:PGF) || Core.eval(mod,:(const PGF = $kernel))
    Base.include_string(mod, replace(code, r"using \.\.(?!PGF:)" => "using PSSFSS."), "$mod/Zint.jl")
    Base.include_string(mod, replace(source("FillZY"), "using PSSFSS.Zint:" => "using ..Zint:"), "$mod/FillZY.jl")
end
load_spatial(C,c_source)
module F2 end

# E is archived with the source used for the measured run. The active
# solver supplies the scheduling changes that are reversed below.
const d2_blob = "61d68c0eb5b1d45bc8b0cb33d683978172cf504f"
const e_blob = "080de8f4a43d0f6cb9d3d862b8226b817e8c0eee"
const e_source = replace(read(joinpath(@__DIR__,"Zint_E.jl"),String),"\r\n"=>"\n")
# The source_geometry docstring postdates the measured E implementation.
const measured_e = replace(e_source, r"(?ms)^\"\"\"\n    source_geometry\(rs, ξ, η\)\n.*?^\"\"\"\n"=>"")
@assert blob(measured_e) == e_blob
load_spatial(E,e_source)
const active_source = replace(read(joinpath(root,"src","Zint.jl"),String),"\r\n"=>"\n")
load_spatial(F2,active_source)
const d2_source = replace(active_source,
    "@tasks, @set, GreedyScheduler"=>"@tasks, @set, DynamicScheduler, StaticScheduler",
    "nchunks = 32 * nthr"=>"nchunks = 2 * nthr",
    "GreedyScheduler(; ntasks=nthr, nchunks, split=:consecutive)"=>"DynamicScheduler(; nchunks)")
function load_d1(code)
    # Keep the D2 pair loop verbatim and restore C's allocation and clearing.
    init = r"(?ms)^    nufp = rwgdat.nufp.*?(?=^    i2s = CartesianIndices)"
    d1 = replace(code,init=>match(init,c_source).match)
    @assert d1 != code && d1 != c_source
    load_spatial(D1,d1)
end
blob(d2_source) == d2_blob || error("Historical Zint mismatch. Use the study worktree or regression.jl --ref REV.")
load_d1(d2_source)
load_spatial(D2,d2_source)
const labels = ("A","B","C")
const dlabels = ("C","D1","D2")

function run_suite(path,names; large=false,accum=false,geometry=false,
                   n=large && !geometry ? 3 : 6)
    BLAS.set_num_threads(1)
    ispath(path) && error("Choose a new output file")
    if geometry
        variants, mods = ("D2","E"), (D2,E)
        reference, candidate = d2_blob,e_blob
    elseif accum
        variants, mods = dlabels, (C,D1,D2)
        reference, candidate = c_blob,d2_blob
    else
        variants, mods = labels, (A,B,C)
        reference, candidate = revision,c_blob
    end
    meta = (reference,blob(f2_pgf),candidate,VERSION,Sys.CPU_NAME,Threads.nthreads())
    open(path,"w") do io
        println(io,"reference,pgf,zint,julia,cpu,threads,case,pairs,mode,round,attempt,variant,ms,bytes,gc_ms,spatial_ms")
        for name in names
            measure(io,name,meta,n,mods,large,variants)
            GC.gc()
        end
    end
end
if abspath(PROGRAM_FILE) == @__FILE__
    first(ARGS) == "--final" && error("Use regression.jl --ref $revision instead of compare.jl --final")
    geometry = first(ARGS) == "--geometry"
    geometry && popfirst!(ARGS)
    accum = first(ARGS) == "--accum"
    accum && popfirst!(ARGS)
    large = first(ARGS) == "--large"
    large && popfirst!(ARGS)
    run_suite(ARGS[1],Symbol.(ARGS[2:end]); large,accum,geometry)
end
end
