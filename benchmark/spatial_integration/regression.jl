module SpatialRegression
include("timing.jl")

# The reference is fixed for this Julia process. Resolve branches and tags once.
const root = pkgdir(PSSFSS)
const explicit_ref = !isempty(ARGS) && first(ARGS) == "--ref"
explicit_ref && length(ARGS)<2 && error("Expected --ref REV")
const requested = explicit_ref ? ARGS[2] : "HEAD"
const positional = explicit_ref ? ARGS[3:end] : copy(ARGS)
const revision = readchomp(`git -C $root rev-parse --verify --end-of-options $(requested * "^{commit}")`)
const labels = ("reference","candidate")
working(file) = replace(read(joinpath(root,"src","$file.jl"),String),"\r\n"=>"\n")
source(file) = read(`git -C $root show $(revision):src/$file.jl`,String)

# Load only the reference PGF and Zint modules. Both variants share the
# checkout's types, spectral routines, assembly and sweep driver.
module Reference
import PSSFSS: Rings, Sheets, Layers, Constants, Log, RWG, UnitVectors
end
for file in ("PGF","Zint")
    Base.include_string(Reference,source(file),"$revision/src/$file.jl")
end
let fill = working("FillZY")
    redirected = replace(fill,"using PSSFSS.Zint:"=>"using ..Zint:")
    redirected != fill || error("Cannot redirect FillZY's Zint import")
    Base.include_string(Reference,redirected,"Reference/FillZY.jl")
end
@assert Reference.FillZY.filljk! === Reference.Zint.filljk!
@assert Reference.Zint.jksums === Reference.PGF.jksums

function metadata()
    hashes = [readchomp(`git -C $root hash-object src/$file.jl`) for file in ("PGF","Zint","FillZY","PSSFSS")]
    (revision,hashes...,VERSION,Sys.CPU_NAME,Threads.nthreads())
end

function run_suite(path,names;large=false,n=6)
    BLAS.set_num_threads(1)
    ispath(path) && error("Choose a new output file")
    meta = metadata()
    open(path,"w") do io
        println(io,"reference,pgf,zint,fillzy,driver,julia,cpu,threads,case,pairs,mode,round,attempt,variant,ms,bytes,gc_ms,spatial_ms")
        for name in names
            measure(io,name,meta,n,(Reference,PSSFSS),large,labels)
            GC.gc()
        end
    end
end

if abspath(PROGRAM_FILE)==@__FILE__
    large = !isempty(positional) && first(positional)=="--large"
    args = large ? positional[2:end] : positional
    length(args)>=2 || error("Expected [--ref REV] [--large] OUTPUT.csv CASE ...")
    run_suite(first(args),Symbol.(args[2:end]);large)
end
end
