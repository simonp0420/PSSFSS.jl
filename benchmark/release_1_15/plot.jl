# Plot saved solver outputs independently of the timed processes.
ENV["GKSwstype"] = "100"
using Plots, DelimitedFiles

function figures(dir)
    mesh = readdlm(joinpath(dir,"mesh.csv"),',',Float64;skipstart=1)
    edges(cols) = vec(permutedims(hcat(mesh[:,cols],fill(NaN,size(mesh,1)))))
    p = plot(edges([1,3,5,1]),edges([2,4,6,2]);color=:red,lw=0.55,
             xlabel="x (cm)",ylabel="y (cm)",aspect_ratio=:equal,legend=false,
             title="Loaded cross slot  •  $(size(mesh,1)) triangles",size=(760,760),dpi=180)
    plot!(p,[0,.861,.861,0,0],[0,0,.861,.861,0];color=:black,lw=1)
    savefig(p,joinpath(dir,"unit_cell.png"))

    data = readdlm(joinpath(dir,"filter_gsm.csv"),',';skipstart=1)
    hfss = readdlm(joinpath(@__DIR__,"../../docs/src/assets/hfss_loadedcross_bpf_full.csv"),
                   ',',Float64;skipstart=1)
    old,new = (Float64.(data[data[:,1].==v,2:4]) for v in ("v1.14.2","main"))
    @assert old[:,1]==new[:,1]==collect(1:0.1:20)
    for (label,col,hcol,ticks,pos) in (("Reflection",2,2,-35:5:0,:left),
                                       ("Transmission",3,4,-80:10:0,:bottom))
        p = plot(new[:,1],new[:,col];label="PSSFSS main (99555b7f)",color=:red,lw=2.5,
                 title="Loaded Cross Band-Pass Filter",xlabel="Frequency (GHz)",
                 ylabel="$label Coefficient (dB)",xticks=0:2:20,yticks=ticks,
                 xlims=(-0.1,20.1),ylims=(first(ticks),0.1),legend=pos,
                 size=(920,560),dpi=180,framestyle=:box)
        plot!(p,hfss[:,1],hfss[:,hcol];label="HFSS",color=:blue,ls=:dash,lw=1.8)
        scatter!(p,old[1:5:end,1],old[1:5:end,col];label="PSSFSS v1.14.2 (every fifth point)",
                 markercolor=:white,markerstrokecolor=:purple,markersize=3)
        savefig(p,joinpath(dir,lowercase(label)*".png"))
    end
end
figures(isempty(ARGS) ? joinpath(@__DIR__,"results") : only(ARGS))
