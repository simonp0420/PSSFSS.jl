# Single-sheet cases adapted from loewner-sweep-experiments/examples_pssfss.
# s is the layer immediately before the sheet in the local dielectric stack.

function symmetric_strip(ny; θ=0.0, class='J', fufp=true)
    period = 11.802852677165355 # inches
    ly = period / 2
    lx = ly / 10
    sheet = rectstrip(; Px=lx, Py=period, Lx=lx, Ly=ly, Nx=round(Int, ny / 10),
                      Ny=ny, units=inch, class, fufp)
    return (; sheet, layers=[Layer(), Layer()], s=1, GHz=0.5, θ, ϕ=0.0)
end

function absorber_disk(; ntri=800, class='J', fufp=false)
    # Isolate the 400 Ω/square disk and its two adjacent dielectric slabs.
    # Terminate the slabs in air, omitting the square array and ground plane.
    sheet = polyring(; units=mm, sides=40, a=[0.0], b=[9.0], s1=[20, 0], s2=[0, 20],
                     ntri, class, fufp, Zsheet=class == 'J' ? 400.0 : 0.0)
    slab() = Layer(width=4mm, ϵᵣ=2.9, tanδ=0.1)
    return (; sheet, layers=[Layer(), slab(), slab(), Layer()], s=2, GHz=5.0, θ=0.0, ϕ=0.0)
end

function jerusalem_wang_werner(; class='M', ntri=800)
    P = 2.5
    sheet = jerusalemcross(; class, P, w=P/8, L1=3P/4, L2=P/8, A=P/2,
                           B=P/16, ntri, units=cm)
    layers = [Layer(), Layer(ϵᵣ=2.0, tanδ=0.05, width=0.02cm), Layer()]
    return (; sheet, layers, s=1, GHz=5.0, θ=45.0, ϕ=1.0)
end

function split_ring()
    radii = [3.7, 4.25, 4.8]
    sheet = splitring(; class='M', units=mm, sides=42, ntri=450,
                      a=radii .- 0.15, b=radii .+ 0.15, s1=[10.8, 0], s2=[0, 10.8],
                      gapwidth=fill(0.3, 3), gapcenter=[-90, 90, -90])
    layers = [Layer(), Layer(ϵᵣ=10.2, tanδ=0.0023, width=0.13mm), Layer()]
    return (; sheet, layers, s=1, GHz=5.0, θ=0.0, ϕ=0.0)
end

const CASES = (
    strip_30 = () -> symmetric_strip(30),
    strip_60 = () -> symmetric_strip(60),
    strip_100 = () -> symmetric_strip(100),
    strip_100_oblique = () -> symmetric_strip(100; θ=45.0),
    absorber_disk = absorber_disk,
    jerusalem = jerusalem_wang_werner,
    split_ring = split_ring,
)
