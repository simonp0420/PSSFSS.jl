module VerifyQuadrature
include("quadrature.jl")
const Q = Quadrature
const M = Q.M
const S = M.S
using Test, PSSFSS, StaticArrays
using PSSFSS.Sheets: SV2

function verify()
    @testset "Individual point and ring comparisons against F2" begin
        a,b = SV2(3.1,0.0),SV2(0.6,2.9)
        points = @SVector [SV2(0.1,0.2), SV2(0.3,-1.2), SV2(1e-7,0.0),
                           SV2(-1.2,0.45), SV2(1.8,1.4), SV2(2.99,0.01), SV2(-2.4,-2.8)]
        for (p,q) in ((0.0,0.0),(0.0,-1.1),(0.91,0.0),(0.6,-1.4))
            tables = map(m->m.PGF.SpatialLattice(a,b,p,q),Q.mods)
            for r in 1:M.prior.jkringmax, x in points
                ref = M.prior._jkring(r,x,tables[1])
                for k in 2:4
                    @test Q.mods[k].PGF._jkring(r,x,tables[k]) === ref
                end
            end
            for extract in (true,false)
                js,ks = Q.G3.PGF.batch_sums(points,tables[4],extract)
                for i in eachindex(points)
                    ref = M.prior.jksums(points[i],tables[1],extract)
                    @test (js[i],ks[i]) === ref
                    for k in 2:3
                        @test Q.mods[k].PGF.jksums(points[i],tables[k],extract) === ref
                    end
                end
            end
        end
    end
    @testset "Storage and extraction" begin
        for name in (:disk_xy,:strip_normal)
            args = M.F.prepare(S.cases[name]())
            sh,rwg = args[7:8]
            M.full(M.F2.FillZY.fillz,args)
            for closed in (true,false)
                M.F2.Zint.filljk!(sh,rwg,closed)
                ref = map(copy,S.outputs(sh))
                for mod in Q.mods[2:end], fresh in (true,false)
                    for a in S.outputs(sh)
                        fresh ? empty!(a) : fill!(reinterpret(Float64,a),NaN)
                    end
                    mod.Zint.filljk!(sh,rwg,closed)
                    @test all(S.bytes(a)==S.bytes(b) for (a,b) in zip(S.outputs(sh),ref))
                end
            end
        end
    end
end
if abspath(PROGRAM_FILE)==@__FILE__
    verify()
end
end
