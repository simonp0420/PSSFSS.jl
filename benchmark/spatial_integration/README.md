# Spatial integration benchmarks

## Comparing a working tree with a Git revision

Use [regression.jl](regression.jl) for direct integration and matrix fills and [sweeps.jl](sweeps.jl) for complete interpolated sweeps. Both accept `--ref REV` before the output path. The default is `HEAD`, useful for testing uncommitted edits. A commit ID, branch, tag or revision such as `HEAD~1` works. Use the same resolved commit for all runs in a report.

Run from the project root with the Julia project instantiated. This example uses a new directory and compares oblique and normal incidence.

```powershell
$d = "benchmark/spatial_integration"
$r = "$d/results/local"
New-Item -ItemType Directory -Path $r -ErrorAction Stop
$ref = git rev-parse --verify HEAD
julia --startup-file=no --project=. --threads=28,0 "$d/regression.jl" --ref $ref "$r/fills.csv" disk_xy disk_normal rings_xy
if ($LASTEXITCODE) { throw "Fill comparison failed" }
julia --startup-file=no --project=. --threads=28,0 "$d/sweeps.jl" --ref $ref "$r/sweeps.csv" disk_858_xy disk_858_normal rings_xy
if ($LASTEXITCODE) { throw "Sweep comparison failed" }
julia --startup-file=no --project=. "$d/summarize_regression.jl" "$r/fills.csv" "$r/sweeps.csv"
```

Choose any [cases](#cases). For the largest disks, insert `--large` after the revision to time only full fills. Sweeps use 4?6 GHz regardless of case, so choose a mesh appropriate for that band. The [report](summarize_regression.jl) accepts one or more CSV files, including subsets and different thread counts. It prints Markdown. Supply one run per case, thread count and mode.

The reference loads PGF and Zint from Git. The candidate uses the working tree. Both use the same current mesh types, spectral routines, assembly and analysis driver. This isolates spatial changes and requires compatible Julia interfaces across revisions. Changes to imports or the driver structure may require updating the loader. These are strict regression checks for changes expected to preserve every bit. The [measurement protocol](#final-comparison) applies to both paths. Each CSV records the resolved reference commit and candidate PGF, Zint, FillZY and PSSFSS source hashes. Keep the checkout unchanged during a run.

## Reproducing the historical study

The intermediate experiments reconstruct specific source versions and check their hashes. Future edits, even formatting, may invalidate them. To repeat the study without disturbing ongoing work, use the commit that first added the final report. Run these commands from the repository root with the full history available.

```powershell
$study = git log -1 --diff-filter=A --format=%H -- benchmark/spatial_integration/results/a_g2.md
if (!$study) { throw "Study commit unavailable" }
git worktree add --detach ../PSSFSS-spatial-study $study
if ($LASTEXITCODE) { throw "Could not create study worktree" }
Set-Location ../PSSFSS-spatial-study
julia --startup-file=no --project=. -e 'using Pkg; Pkg.instantiate()'
```

Use Julia 1.13.4 and follow the instructions in that worktree. The CSVs retain the original measurements. New timings depend on the machine and installed dependencies. The historical G2 source hash predates six added docstrings. The historical comparison checks the original hash after removing those docstrings. The final report accepts either measured or documented G2.

## Distance calculation

[Results](results/distance.md) ? [Generated square roots](results/distance_simd.txt) ? [Driver](distance.jl)

Compare G2 (with scaled-norm fallback) to G4 (direct square root) in the study worktree. Both kernels are loaded in private modules using the same Zint and FillZY sources. The [archived loop](g2_loop.jl) restores the exact documented G2 source. The driver checks the source against the checkout and records both PGF hashes. Six alternating pairs per mode use the same timing and byte checks as the final comparison below. Run sequentially in a fresh output directory.

```powershell
$d = "benchmark/spatial_integration"
$r = "$d/results/repeat_distance"
New-Item -ItemType Directory -Path $r -ErrorAction Stop
$cases = "disk_xy","disk_x","disk_normal","skew","strip_xy","strip_normal","rings_xy","cross"
julia --startup-file=no --project=. --threads=1,0 "$d/distance.jl" --simd "$r/distance_simd.txt"
if ($LASTEXITCODE) { throw "Code inspection failed" }
foreach ($n in 28,8,1) {
    $names = $cases
    if ($n -eq 28) { $names = $cases+"disk_858_xy"+"disk_858_normal" }
    julia --startup-file=no --project=. --threads="$n,0" "$d/distance.jl" "$r/distance_$n.csv" @names
    if ($LASTEXITCODE) { throw "Failed comparison at $n threads" }
}
julia --startup-file=no --project=. --threads=28,0 "$d/distance.jl" --large "$r/large_distance_28.csv" large_xy large_normal
if ($LASTEXITCODE) { throw "Large comparison failed" }
julia --startup-file=no --project=. "$d/summarize_distance.jl" $r
if ($LASTEXITCODE) { throw "Report failed" }
julia --startup-file=no --project=. --threads=28,0 "$d/verify_distance.jl" --ref 10126d637d1fdc132033c07e3b413696191c0240
```

The [production check](verify_distance.jl) prints the compiled square roots and checks oblique and normal disk sweeps and an oblique split-ring sweep against A. Its single pair per case is for verification only.

## Final comparison

[Paired A/G2 results](results/a_g2.md) · [Interpretation](DESIGN.md#final-comparison)

The original A/G2 comparison predates G4. For an exact repeat, restore G2 **only in the clean, detached study worktree** described above. From that worktree's root, run the following in Julia with `--project=.`. The last line replaces its G4 source with the verified G2 source. Exit Julia before benchmarking.

```julia
include("benchmark/spatial_integration/distance.jl")
@assert Distance.M.current_pgf == Distance.g4
write("src/PGF.jl", Distance.M.g2_source)
```

Run sequentially from that worktree with Julia 1.13.4 and revision `10126d637d1fdc132033c07e3b413696191c0240` available in local Git history. Use a new directory for each run.

```powershell
$d = "benchmark/spatial_integration"
$r = "$d/results/repeat_final"
$ref = "10126d637d1fdc132033c07e3b413696191c0240"
New-Item -ItemType Directory -Path $r -ErrorAction Stop
$cases = "disk_xy","disk_x","disk_normal","skew","strip_xy","strip_normal","rings_xy","cross"
foreach ($n in 28,8,1) {
    $names = $cases
    if ($n -eq 28) { $names = $cases+"disk_858_xy"+"disk_858_normal" }
    julia --startup-file=no --project=. --threads="$n,0" "$d/regression.jl" --ref $ref "$r/a_g2_$n.csv" @names
    if ($LASTEXITCODE) { throw "Failed comparison at $n threads" }
}
julia --startup-file=no --project=. --threads=28,0 "$d/regression.jl" --ref $ref --large "$r/large_a_g2_28.csv" large_xy large_normal
if ($LASTEXITCODE) { throw "Failed large comparison" }
julia --startup-file=no --project=. --threads=28,0 "$d/sweeps.jl" --ref $ref "$r/sweeps_a_g2_28.csv"
if ($LASTEXITCODE) { throw "Failed sweep comparison" }
julia --startup-file=no --project=. "$d/summarize_final.jl" $r
```

[Single-frequency runs](regression.jl) use the same prepared mesh, RWG data and output storage for both implementations. A loads the original spatial routines and their fill callers from Git into private modules. G2 uses the working solver. Both use the same graph-colored assembly. Each direct call computes all integrals. Each full fill invalidates the spatial cache. Every call checks the eight arrays against A's warm-up bytes. Full calls also check every Z or Y entry. The largest disks use full fills only, with internal spatial timing. Raw runs cover [one](results/a_g2_1.csv), [eight](results/a_g2_8.csv), [28](results/a_g2_28.csv) and [large 28-thread](results/large_a_g2_28.csv) cases.

[Sweep runs](sweeps.jl) time the complete `analyze` call with `fastsweep=true`, fixed scan angles and a fresh copy of the same sheet per call. A uses the original driver with its fill functions bound to A. G2 calls the project driver. Timing includes RWG setup, matrix fills, solves, cascading and interpolation. Mesh construction, copying the input sheet and verification are outside the timer. Logging stays in memory and result-file output is disabled. The [raw sweep data](results/sweeps_a_g2_28.csv) record the GHz values in analysis order, spatial recomputation count and cumulative logged spatial time.

Each sweep checks the frequency sequence, all four GSM blocks at all 101 outputs and the final eight spatial arrays against A. Before timing, a separate replay compares every Z or Y matrix and all eight spatial arrays byte for byte at every frequency selected by the interpolator. A and G2 maintain independent sheet caches during this replay. The replay assumes a single sheet.

Both drivers warm both variants, alternate which runs first, keep GC enabled and reject a pair if either call reports compilation. Six accepted pairs give each variant three first starts. One BLAS thread is used throughout. The [summary](summarize_final.jl) checks source and environment identifiers, pair order and counts before reporting medians.

## Earlier experiments

[F2 profile](results/profile_f2.txt) · [F2/G comparison](results/quadrature.md) · [Design decisions](DESIGN.md)

## Spatial kernel and batched quadrature

Run from the project root with Julia 1.13.4, the root project and the original Git reference in history. Choose a new output directory. Run each step sequentially.

```powershell
$d = "benchmark/spatial_integration"
$r = "$d/results/repeat_quadrature"
New-Item -ItemType Directory -Path $r -ErrorAction Stop
julia --startup-file=no --project=. --threads=1,0 "$d/profile_f2.jl" "$r/profile_f2.txt"
if ($LASTEXITCODE) { throw "Profile failed" }
$cases = "disk_xy","disk_x","disk_normal","skew","strip_xy","strip_normal","rings_xy","cross"
foreach ($n in 28,8,1) {
    $names = $cases
    if ($n -eq 28) { $names = $cases + "disk_858_xy" + "disk_858_normal" }
    julia --startup-file=no --project=. --threads="$n,0" "$d/quadrature.jl" "$r/quadrature_$n.csv" @names
    if ($LASTEXITCODE) { throw "Comparison failed at $n threads" }
}
julia --startup-file=no --project=. --threads=28,0 "$d/quadrature.jl" --large "$r/large_quadrature_28.csv" large_xy large_normal
if ($LASTEXITCODE) { throw "Large comparison failed" }
julia --startup-file=no --project=. "$d/summarize_quadrature.jl" "$r/quadrature.md" "$r/quadrature_1.csv" "$r/quadrature_8.csv" "$r/quadrature_28.csv" "$r/large_quadrature_28.csv"
if ($LASTEXITCODE) { throw "Summary failed" }
julia --startup-file=no --project=. --threads=28,0 "$d/verify_quadrature.jl"
```

The [profile driver](profile_f2.jl) samples 16 warmed calls per case on one thread. The recorded profile used F2 before the solver edits. Repeats reconstruct F2 from the [archived loop](f2_loop.jl) and verify its full PGF source against the original Git blob. The comparison and earlier scheduling drivers also use this reconstruction. Profile samples never enter the timings.

The [comparison driver](quadrature.jl) uses F2 as the reference, G1 for scratch reuse, G2 for scratch reuse and vectorized distances, and G3 for [batched quadrature](batched.jl) on top of G2. The G2 module uses the archived distance loop. All variants share the same input and storage. Each mode uses four rounds starting with F2, G1, G3, G2 and rotating the variant labels by one each round. Each variant occupies each position once and follows every other variant once. Any compilation discards the complete round. After warm-up every call checks the bytes of all eight spatial arrays and every full fill checks the entire Z or Y matrix. GC remains enabled and BLAS uses one thread.

The [1](results/quadrature_1.csv), [8](results/quadrature_8.csv) and [28](results/quadrature_28.csv) thread runs time direct integration with preallocated outputs and then full fills with invalidated spatial caches. The [large disks](results/large_quadrature_28.csv) use only fresh full fills with internal spatial timers. Direct times include lattice construction. Matrix checks, meshing, pair search and solve are excluded. The [independent checks](verify_quadrature.jl) exercise ring sums, all seven point results, extraction modes and buffer reuse against F2.

[Chunk sweep](results/chunks.md) · [D2/F1/F2 comparison](results/schedule.md) · [Design decisions](DESIGN.md)

## Scheduling spatial integration

Run from the project root with Julia 1.13.4. The [scheduling driver](scheduling.jl) varies only the scheduling of the spatial face-pair loop. It uses one BLAS thread. Separate Julia processes run sequentially with zero interactive threads. Choose a fresh directory. The measurements used active D2 and loaded both candidates in memory. Repeats reconstruct D2, F1 and F2 in memory. The driver verifies D2's Git blob and the exact F2 source.

```powershell
$d = "benchmark/spatial_integration"
$r = "$d/results/repeat_schedule"
New-Item -ItemType Directory -Path $r -ErrorAction Stop
foreach ($n in 28,8,1) {
    $names = "disk_xy","disk_normal","strip_xy","strip_normal"
    if ($n -gt 1) { $names += "rings_xy"; $names += "cross" }
    if ($n -eq 28) { $names += "disk_858_xy"; $names += "disk_858_normal" }
    julia --startup-file=no --project=. --threads="$n,0" "$d/scheduling.jl" 0 "$r/chunks_$n.csv" @names
    if ($LASTEXITCODE) { throw "Sweep failed at $n threads" }
}
julia --startup-file=no --project=. "$d/summarize_chunks.jl" "$r/chunks.md" "$r/chunks_1.csv" "$r/chunks_8.csv" "$r/chunks_28.csv"
if ($LASTEXITCODE) { throw "Sweep summary failed" }
$cases = "disk_xy","disk_x","disk_normal","skew","strip_xy","strip_normal","rings_xy","cross"
foreach ($n in 28,8,1) {
    $names = $cases
    if ($n -eq 28) { $names = $cases + "disk_858_xy" + "disk_858_normal" }
    julia --startup-file=no --project=. --threads="$n,0" "$d/scheduling.jl" 32 "$r/schedule_$n.csv" @names
    if ($LASTEXITCODE) { throw "Comparison failed at $n threads" }
}
julia --startup-file=no --project=. --threads=28,0 "$d/scheduling.jl" 32 --large "$r/large_schedule_28.csv" large_xy large_normal
if ($LASTEXITCODE) { throw "Large comparison failed" }
julia --startup-file=no --project=. "$d/summarize_pairs.jl" "$r/schedule.md" "$r/schedule_1.csv" "$r/schedule_8.csv" "$r/schedule_28.csv" "$r/large_schedule_28.csv"
```

The first argument 0 selects the dynamic sweep. The requested chunk count is the factor times Julia's worker count. The trial reads the factor once per fill. Every setting warms the full and direct paths and checks all spatial arrays and the full matrix against D2. Six timed rounds use a balanced Latin square so each factor occupies each position once. Each direct sample checks all eight arrays outside the timer. Raw samples include allocation bytes and GC milliseconds for [1](results/chunks_1.csv), [8](results/chunks_8.csv) and [28](results/chunks_28.csv) threads.

The argument 32 selects a separate fixed-code comparison of D2 (dynamic 2), F1 (dynamic 32) and F2 (greedy 32 with contiguous chunks). The driver uses all six orderings for direct calls and again for full fills. The [large disk](results/large_schedule_28.csv) uses three cyclic orders for fresh full fills only. The spatial column is the rounded timer within each full call. Every matrix and spatial output must match D2 byte for byte. Compilation invalidates a complete round in both experiments. The reference and zint columns identify D2 and F2, respectively. See raw comparisons at [1](results/schedule_1.csv), [8](results/schedule_8.csv) and [28](results/schedule_28.csv) threads.

[D2/E comparison](results/geometry.md) · [Design decisions](DESIGN.md)

## Comparing face geometry precomputation

Run sequentially from the project root with Julia 1.13.4. Use the original reference commit in Git history and the grouped lattice implementation. [compare.jl](compare.jl) checks both Zint files against their measured Git blob IDs. During the recorded runs E was the active solver and the driver loaded D2 in memory. For repeats the driver loads D2 and [the archived E source](Zint_E.jl) in memory. Each variant uses the same mesh, pair map, output buffers, spectral code and assembly. The geometry construction time and allocations are part of E's measurements.

Each case warms both variants. Six pairs alternate which runs first, starting with D2. The driver rejects an entire pair if either call includes compilation. It verifies all eight spatial arrays against the D2 warm-up bytes outside the timer. Full fills invalidate the spatial cache and additionally check every matrix byte. GC stays enabled and BLAS uses one thread. The large disks run full fills only, with the production spatial timer included in the CSV. The other cases also measure direct calls separately. Internal log times have coarser resolution than direct timings.

```powershell
$d = "benchmark/spatial_integration"
$r = "$d/results/repeat_geometry"
New-Item -ItemType Directory -Path $r -ErrorAction Stop
$cases = "disk_xy","disk_x","disk_normal","skew","strip_xy","strip_normal","rings_xy","cross"
foreach ($n in 28,8,1) {
    $names = $cases
    if ($n -eq 28) { $names = $cases + "disk_858_xy" + "disk_858_normal" }
    julia --startup-file=no --project=. --threads="$n,0" "$d/compare.jl" --geometry "$r/geometry_$n.csv" @names
    if ($LASTEXITCODE) { throw "Comparison failed at $n threads" }
}
julia --startup-file=no --project=. --threads=28,0 "$d/compare.jl" --geometry --large "$r/large_geometry_28.csv" large_xy large_normal
if ($LASTEXITCODE) { throw "Large comparison failed" }
julia --startup-file=no --project=. "$d/summarize_geometry.jl" "$r/geometry.md" "$r/geometry_1.csv" "$r/geometry_8.csv" "$r/geometry_28.csv" "$r/large_geometry_28.csv"
```

Raw samples at [1](results/geometry_1.csv), [8](results/geometry_8.csv) and [28](results/geometry_28.csv) threads and the [large disks](results/large_geometry_28.csv) include both Zint blob IDs. The summary distinguishes the ratio of medians from the median of paired time reductions. This matters for small effects when system speed varies between rounds.

[C/D1/D2 results](results/accum.md) · [Output clearing](results/clearing.csv) · [Design decisions](DESIGN.md)

## Comparing local sums and output initialization

Use Julia 1.13.4 from the root project. The driver reconstructs C from the original Git revision and verifies the Zint blob from the previous benchmark. C, D1 and D2 use the same grouped PGF implementation. D1 combines C's allocation and clearing code with D2's pair loop. In these CSVs the reference column identifies C's Zint blob and the pgf and zint columns identify the tested D2 files.

The comparison follows the ordering and timing protocol below with C, D1 and D2 taking the places of A, B and C. Each sample reuses resident output arrays. The large disk uses the internal spatial timer during full fills. All direct and full calls check all eight spatial outputs against C. Full calls also compare every matrix byte. Run the commands sequentially. The large disk needs several GB of free memory.

```powershell
$d = "benchmark/spatial_integration"
$r = "$d/results/repeat_accum"
New-Item -ItemType Directory -Path $r -ErrorAction Stop
$cases = "disk_xy","disk_x","disk_normal","skew","strip_xy","strip_normal","rings_xy","cross"
foreach ($n in 28,8,1) {
    $names = $cases
    if ($n -eq 28) { $names = $cases + "disk_858_xy" + "disk_858_normal" }
    julia --startup-file=no --project=. --threads="$n,0" "$d/compare.jl" --accum "$r/accum_$n.csv" @names
    if ($LASTEXITCODE) { throw "Comparison failed at $n threads" }
}
julia --startup-file=no --project=. --threads=28,0 "$d/compare.jl" --accum --large "$r/large_accum_28.csv" large_xy large_normal
if ($LASTEXITCODE) { throw "Large comparison failed" }
julia --startup-file=no --project=. "$d/summarize_pairs.jl" "$r/accum.md" "$r/accum_1.csv" "$r/accum_8.csv" "$r/accum_28.csv" "$r/large_accum_28.csv"
if ($LASTEXITCODE) { throw "Summary failed" }
julia --startup-file=no --project=. --threads=28,0 "$d/buffers.jl" "$r/clearing.csv"
```

[buffers.jl](buffers.jl) separately checks D1, D2, E, F2 and G2 against C using fresh and NaN-filled arrays on an oblique disk and a normal strip, with both settings of `closed`. It also repeats the active solver on a four-pair mesh. It then times only the original serial initialization on previously allocated arrays of four sizes. Each of nine compilation-free samples starts with NaNs and ends with a check for zero bytes and unchanged array identity. Preparation and verification are outside the timer. Cache state differs from an actual fill, so the isolated times estimate the cost of clearing and should not be subtracted from full-fill times.

[A/B/C comparison](results/grouped.md) · [First table traversal](results/paired.md) · [Design decisions](DESIGN.md)

## Comparing translations and phases

Use the current checkout with the reference commit in Git history. [compare.jl](compare.jl) loads A from Git. It reconstructs B in memory by replacing the translation expression in A with an ordered table lookup and building that table in each fresh fill. B still iterates over lattice indices to form the phases. The original C runs used the checked-out solver. The driver now reconstructs C's Zint and reconstructs its original PGF from the archived F2 loop. All variants use the same mesh, RWG map, spectral routines, assembly and storage. The CSV records A's commit and C's PGF and Zint blob IDs.

From the project root, choose a new directory and run each process sequentially.

```powershell
$d = "benchmark/spatial_integration"
$r = "$d/results/repeat_grouped"
New-Item -ItemType Directory -Path $r -ErrorAction Stop
$cases = "disk_xy","disk_x","disk_normal","skew","strip_xy","strip_normal","rings_xy","cross"
foreach ($n in 28,8,1) {
    $names = $cases
    if ($n -eq 28) { $names = $cases + "disk_858_xy" + "disk_858_normal" }
    julia --startup-file=no --project=. --threads="$n,0" "$d/compare.jl" "$r/grouped_$n.csv" @names
    if ($LASTEXITCODE) { throw "Comparison failed at $n threads" }
}
julia --startup-file=no --project=. --threads=28,0 "$d/compare.jl" --large "$r/large_grouped_28.csv" large_xy large_normal
if ($LASTEXITCODE) { throw "Large comparison failed" }
julia --startup-file=no --project=. "$d/summarize_pairs.jl" "$r/grouped.md" "$r/grouped_1.csv" "$r/grouped_8.csv" "$r/grouped_28.csv" "$r/large_grouped_28.csv"
```

Each case warms all three fills. Six rounds use ABC, CBA, BCA, ACB, CAB and BAC, first with direct integration and then with fresh full fills. The production-scale run uses only full fills and cycles ABC, BCA and CAB to balance positions. Its spatial timer includes all per-fill table construction. Every trial compares the entire spatial output to A's warm-up bytes outside the timer. Full trials also compare all matrix bytes. Any compilation discards the whole round. GC stays enabled and BLAS uses one thread. Rows appear in execution order. Each mode records elapsed and GC milliseconds, plus allocation bytes for direct calls or internal spatial milliseconds for full calls.

The two comparisons are separate runs. Compare variants within each run to limit the effects of system load and clock variation. To reproduce the first traversal, follow the loop substitution in [DESIGN.md](DESIGN.md) in a separate checkout, omit the large cases and omit their CSV from the summary command.

## Original baseline

[Baseline medians and convergence](results/baseline.md) · [Design notes](DESIGN.md) · [Profile](results/rings.txt) · [Kernel samples](results/kernels.csv)

Revision A measures the unchanged direct lattice summation. For the commands below use the benchmark directory with solver sources from commit `10126d637d1fdc132033c07e3b413696191c0240`. The standalone baseline and kernel scripts time the active solver. The ring diagnostics load A from Git. Use Julia 1.13.4 with the root project. Run sequentially from the repository root. The original measurements used Windows on an i7-14700 with one BLAS thread. The large cases need several GB of free memory, including about 1.6 GB for reference copies alone. Scripts reject existing output paths.

```powershell
$d = "benchmark/spatial_integration"
$r = "$d/results/repeat"
New-Item -ItemType Directory -Path $r -ErrorAction Stop
foreach ($n in 28,8,1) {
    julia --startup-file=no --project=. --threads="$n,0" "$d/baseline.jl" "$r/baseline_$n.csv"
    if ($LASTEXITCODE) { throw "Failed at $n threads" }
}
julia --startup-file=no --project=. --threads=1,0 "$d/diagnostics.jl" "$r/rings"
if ($LASTEXITCODE) { throw "Diagnostics failed" }
julia --startup-file=no --project=. --threads=28,0 "$d/baseline.jl" "$r/disks_28.csv" disk_858_xy disk_858_normal large_xy large_normal
if ($LASTEXITCODE) { throw "Disk run failed" }
julia --startup-file=no --project=. --threads=1,0 "$d/kernels.jl" "$r/kernels.csv"
if ($LASTEXITCODE) { throw "Kernel run failed" }
julia --startup-file=no --project=. "$d/summarize.jl" "$r/baseline.md" "$r/rings.csv" "$r/baseline_1.csv" "$r/baseline_8.csv" "$r/baseline_28.csv" "$r/disks_28.csv"
```

## Cases

The [assembly benchmark](../graph_coloring/run_benchmarks.jl) supplies the setup and full-fill timing helpers. Its [mesh definitions](../graph_coloring/test_cases.jl) supply all geometries except the skew lattice. Angles are in degrees. The smoothing parameter follows the assembly study, half the larger reciprocal lattice vector magnitude. CSVs record its local value and both phase shifts in radians.

| Names | Mesh and excitation |
|:---|:---|
| disk_xy, disk_x, disk_normal | 194-face loaded J disk at 5 GHz. Angles (45,30), (45,0), (0,0) |
| skew | J disk at 5 GHz, (60,35), lattice vectors (20,0) and (6,20) mm |
| strip_xy, strip_normal | 2,000-face periodic J strip at 0.5 GHz, (45,30) and (0,0), translated pairs shared |
| rings_xy | M split rings at 5 GHz, (30,65) |
| cross | M Jerusalem cross at 5 GHz, (45,1) |
| disk_858_xy, disk_858_normal | Original 858-face loaded disk, (45,30) and (0,0) |
| large_xy, large_normal | 3,215-face loaded disk, (45,30) and (0,0) |

## Reading the data

- [1](results/baseline_1.csv), [8](results/baseline_8.csv) and [28](results/baseline_28.csv) threads cover the first eight cases. [Larger disks](results/disks_28.csv) use 28 threads. To select a subset, append case names to the baseline command.
- Each case warms the complete fill and direct integration before timing. Five direct calls precede five fresh full fills. Both reuse allocated arrays. GC remains enabled. Each mode skips any call with nonzero Julia compilation time. Attempt numbers include discarded calls.
- Direct time covers the entire production `filljk!`, including output initialization. Bytes are Julia allocations in that call. Full time covers `fillz` or `filly` with the spatial cache invalidated on every call. Internal phase times come from the solver log and have limited resolution. Use direct times for spatial speedups. GC time overlaps elapsed time. Mesh creation, RWG setup, pair search, checks and linear solution are excluded.
- The last nine columns are SHA-256 digests of the reference arrays in native storage order. Direct samples check all eight arrays against reference bytes. Full samples additionally check the complete matrix. The summary checks case parameters and reference digests across runs. Compare digests on the same platform and software stack. For a candidate change, run the pinned baseline and candidate on identical inputs and compare their actual outputs byte for byte.
- [Ring counts](results/rings.csv) come from a separate single-threaded pass. The diagnostic script instruments a private copy of the baseline loop in memory and checks the eight arrays against production. Its source matching is specific to revision A. The flat profile samples five warmed, unmodified direct calls per disk phase and omits lines with fewer than ten samples.
- The single-thread kernel driver times batches of `jksums` and ring 7 alone, each on the first quadrature point from every representative pair. Values include output stores. These are controlled comparisons of the same point set, not averages over all seven points. Kernel checks compare complete batches against warm-up bytes.
