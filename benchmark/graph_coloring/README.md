# Matrix assembly benchmarks

The [design history](DESIGN.md) explains why the solver colors source
faces, how it handles periodic RWGs and when it stores interaction blocks.
For the direct comparison of A and F, see the [large-mesh results](results/large_28.md).

The five reports cover [A, the basis-function baseline](results/basis_function.md),
[B, unique face pairs with locking](results/face_locking.md),
[C, source faces with locking](results/source_face_locking.md),
[D, colored source faces](results/colored.md), and
[E, colored source faces with on-demand blocks](results/on_demand.md).
Use **assembly time** to compare loop
implementations. Use **full fill time** to see how much the change matters
when spatial integrals must also be recomputed. Neither includes a solve.

**F uses an adaptive threshold for both Z and Y.** With `fufp=true` and
`nface² / nufp ≥ 4`, it precomputes one 3×3 block per unique face pair (D).
Otherwise it evaluates each block on demand (E). The threshold affects only
block storage and evaluation. Both paths reuse the available spatial and
spectral integrals. The [Jerusalem-cross sweep](results/jerusalem_sweep.md)
motivated the cutoff, which is a heuristic across thread counts and meshes.

For the 2,990-RWG strip at normal incidence, baseline assembly took 860.0 ms on
one thread and 96.4 ms on 28 threads (8.92× speedup). At 28 threads
assembly accounted for about half of the 191.4 ms full fill. The disk
spent only 25.8 ms of 691.0 ms in assembly at that thread count. The strip
is therefore the more sensitive test of how a faster assembly loop affects
full fill time. A sweep that reuses spatial integrals may give different
proportions.

## Cases

These single-frequency cases come from the geometry definitions in
`loewner-sweep-experiments/examples_pssfss`. Counts below are from the
baseline meshes. Angles are in degrees.

| Case | Fill | GHz | θ, ϕ | Faces | RWGs | Face pairs evaluated | Purpose |
|:---|:---|---:|:---|---:|---:|---:|:---|
| strip_30 | Z | 0.5 | 0, 0 | 180 | 267 | 1,180 | Small periodic strip |
| strip_60 | Z | 0.5 | 0, 0 | 720 | 1,074 | 5,236 | Original symmetric strip |
| strip_100 | Z | 0.5 | 0, 0 | 2,000 | 2,990 | 15,124 | Similar RWG count to the paper's sphere |
| strip_100_oblique | Z | 0.5 | 45, 0 | 2,000 | 2,990 | 15,124 | Nonzero phase across the periodic strip boundary |
| absorber_disk | Z | 5 | 0, 0 | 858 | 1,248 | 736,164 | Unstructured disk with 400 Ω/square loading |
| jerusalem | Y | 5 | 45, 1 | 714 | 961 | 313,788 | Structured Jerusalem-cross aperture |
| split_ring | Y | 5 | 0, 0 | 510 | 508 | 260,100 | Three split-ring apertures |

The disk keeps the adjacent 4 mm dielectric slabs with air outside them.
The other array and the ground plane are omitted. The disk and split rings
evaluate all face pairs. The other cases use PSSFSS's unique-face-pair search.

## Large-mesh comparison

The [large-mesh results](results/large_28.md) compare the basis-function
fill (A) with the adaptive colored fill (F) at 28 threads on the same machine
as the baseline. The structured strip uses 12 × 125 rectangles (3,000 faces).
The unstructured 40-sided disk uses `ntri=3000` (3,215 faces). Both use the
frequencies, dielectric stacks and normal incidence of the original cases.
The J disk has a 400 Ω/square load. The M disk is an aperture with the same
mesh. Both geometries run with `fufp=true` and `fufp=false`.

F assembled the matrix faster in all 96 pairs. It completed the full fill
faster in 47 of 48 pairs with spatial integrals recomputed and all 48 with
them reused. The strip with `fufp=true` needed only 22,908 unique pairs
out of 9 million. All 10,336,225 disk pairs were unique with either setting.
Where every pair was unique, spatial integration took 95–97% of F's full
fill time when recomputed. This explains why a fivefold or larger assembly
speedup yielded only a 1–5% reduction in full fill time in those cases.

The driver loads A's `FillZY.jl` from Git and uses the checked-out solver
for the second fill. Each pair shares its mesh, RWG data, integral buffers
and matrix storage. Both fills warm up before timing. Six pairs alternate
which fill runs first, discarding any pair with compilation. Each result
is checked against A's warm-up matrix outside the timer at a relative
Frobenius tolerance of 1e-12. The first six pairs recompute spatial integrals
on each call. A second six reuse them, as in a frequency sweep at fixed
phase and smoothing parameter. Both modes recompute spectral integrals.
The timings exclude meshing, RWG setup, unique-pair search and the solve.

Run from the project root with the benchmark scripts and a clean `src`
directory. The saved run used F from commit `01a755a3`. Choose fresh output names.

```powershell
$dir = "benchmark/graph_coloring"
$out = "$dir/results/large_repeat_28"
julia --startup-file=no --project=. --threads=28,0 "$dir/compare_large.jl" "$out.csv"
if ($LASTEXITCODE -ne 0) { throw "Large-mesh comparison failed" }
julia --startup-file=no --project=. "$dir/summarize_large.jl" "$out.md" "$out.csv"
```

## Reproduce the experiment

The baseline was run on 2026-12-16 on Windows with an Intel Core i7-14700
(28 logical processors), Julia 1.13.4 and PSSFSS 1.14.2. Each CSV records
the Git HEAD of the tested checkout. Use a clean, committed solver revision
for comparisons. The scripts require Julia 1.11 or newer for compilation
accounting and use the **root** PSSFSS environment.

Run from the repository root in PowerShell. Use a fresh output label for
each experiment. The runner refuses to overwrite raw measurements.

```powershell
julia --startup-file=no --project=. -e 'using Pkg; Pkg.instantiate()'
$dir = "benchmark/graph_coloring"
$label = "repeat"
$files = @()
foreach ($n in 1,2,4,8,14,20,28) {
    $file = "$dir/results/${label}_$n.csv"
    julia --startup-file=no --project=. --threads="$n,0" "$dir/run_benchmarks.jl" $file
    if ($LASTEXITCODE -ne 0) { throw "Benchmark failed at $n threads" }
    $files += $file
}
julia --startup-file=no --project=. "$dir/summarize.jl" "$dir/results/$label.md" @files
```

## Timing and checks

- A fresh process runs each thread count sequentially, with no interactive
  threads, one BLAS thread, and normal OS thread scheduling. Mesh generation,
  RWG setup and the unique-pair search occur before measurement.
- Each case runs once to warm up the full path. Any subsequent fill with
  nonzero Julia compilation time is discarded. Five accepted samples are
  retained. Each computes the spatial and spectral integrals anew, using
  previously allocated integral arrays. Garbage collection is enabled.
- In C–F, `assembly_ms` covers all three phases below. Each sample includes
  the cost of allocating the face data and any local interaction table.
  The phase timers round to 0.001 ms. The runner checks their sum against
  the combined timer before saving a sample.
  - `face_setup_ms` covers vertices in meters, basis indices, signs and phases.
  - `precompute_ms` covers table construction in C and D when `fufp=true`.
    E skips it for every mesh. F uses the threshold above.
  - `global_fill_ms` covers the source-face loop, including any on-demand
    block calculations. C buffers contributions and locks matrix updates.
    D–F write directly to disjoint columns within each color and wait for
    all tasks in that color before starting the next.
- D–F construct the color groups once in `setup_rwg`. Before timing fills,
  the runner checks face coverage and both support faces of every RWG,
  including periodic pairs. It independently times the same coloring
  algorithm five times per configuration. `coloring_us` is in microseconds
  and excluded from fill time. `color_sizes` lists the group populations
  in processing order.
- C–F record the Git blob ID for `src/FillZY.jl`. D–F also record the
  ID for `src/RWG.jl`. These identify the files even when they differ from HEAD.
- The assembly, spatial and spectral columns come from PSSFSS's in-memory
  log messages, rounded to 0.1 ms except for assembly in D–F (0.001 ms).
  Treat speedups for very short fills
  cautiously. Full fill time is measured independently with `@timed` and
  also includes matrix clearing, modal setup and logging. GC time overlaps
  the measured work.
- After each timed fill the entire matrix is compared with that case's warm-up
  matrix at relative tolerance 1e-12 in A–C and with `isequal` in D–F.
  The summary checks sample counts, case
  settings and Frobenius norms across thread counts. The norms are a quick
  consistency check. Comparing implementations will still require comparing
  the actual matrices.

## Paired Jerusalem-cross check

Run this experiment from the repository root with commits `9c662cc8` (D)
and `45872044` (E) in Git history. It loads their versions of `FillZY.jl`
in separate Julia modules, so the comparison remains D versus E even on F.
Both implementations use the same mesh and cached spatial integrals.
Ten pairs alternate execution order, discarding any pair with compilation.
Times cover assembly alone. The byte counts measure Julia allocations for
each entire warmed fill, including spectral integration. Peak resident
memory may differ because of object lifetimes and garbage collection.

```powershell
$dir = "benchmark/graph_coloring"
foreach ($n in 1,8,28) {
    julia --startup-file=no --project=. --threads="$n,0" "$dir/compare_blocks.jl" "$dir/results/repeat_cross_$n.csv"
    if ($LASTEXITCODE -ne 0) { throw "Paired check failed at $n threads" }
}
```

## Jerusalem-cross mesh sweep

The [J/M comparison](results/jerusalem_sweep.md) repeats the paired check
with both current classes over nine requested mesh sizes. The default
`jerusalem_wang_werner()` still uses the original M-type case and `ntri=800`.
For each mesh the sweep verifies the geometry and reuses its RWG numbering,
UFP map and coloring between classes. It alternates the first class across
mesh sizes. J uses `fillz` and M uses `filly`. Each class has its own sheet
and integral buffers. Every measured matrix must agree with D for that
class and mesh to a relative Frobenius tolerance of 1e-12.

Run from the root with the same Git history as the paired check. The
summary command produces the numerical tables for a new run.

```powershell
$dir = "benchmark/graph_coloring"
$files = @()
foreach ($n in 1,8,28) {
    $file = "$dir/results/repeat_sweep_$n.csv"
    julia --startup-file=no --project=. --threads="$n,0" "$dir/compare_blocks.jl" --sweep $file
    if ($LASTEXITCODE -ne 0) { throw "Sweep failed at $n threads" }
    $files += $file
}
julia --startup-file=no --project=. "$dir/summarize_cross.jl" "$dir/results/repeat_sweep.md" @files
```
