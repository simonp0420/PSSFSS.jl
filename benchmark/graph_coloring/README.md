# Matrix assembly benchmarks

The three reports cover [A, the basis-function baseline](results/basis_function.md),
[B, unique face pairs with locking](results/face_locking.md), and
[C, source faces with locking](results/source_face_locking.md).
Use **assembly time** to compare loop
implementations. Use **full fill time** to see how much the change matters
when spatial integrals must also be recomputed. Neither includes a solve.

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
- In C, `assembly_ms` covers all three phases below. Each sample includes
  the cost of allocating the face data and any local interaction table.
  The phase timers round to 0.001 ms. The runner checks their sum against
  the combined timer before saving a sample.
  - `face_setup_ms` covers vertices in meters, basis indices, signs and phases.
  - `precompute_ms` covers the 3×3 blocks for unique face pairs with
    `fufp=true`. With `fufp=false` this phase skips table construction.
  - `global_fill_ms` covers the source-face loop, including any on-demand
    block calculations, contribution buffering and locked matrix updates.
- For C, `fillzy_blob` is the output of `git hash-object src/FillZY.jl`.
  This identifies the exact solver file even when it differs from Git HEAD.
- The assembly, spatial and spectral columns come from PSSFSS's in-memory
  log messages, rounded to 0.1 ms. Treat speedups for very short fills
  cautiously. Full fill time is measured independently with `@timed` and
  also includes matrix clearing, modal setup and logging. GC time overlaps
  the measured work. All timing columns are in milliseconds.
- After each timed fill the entire matrix is compared with that case's warm-up
  matrix at relative tolerance 1e-12. The summary checks sample counts, case
  settings and Frobenius norms across thread counts. The norms are a quick
  consistency check. Comparing implementations will still require comparing
  the actual matrices.
