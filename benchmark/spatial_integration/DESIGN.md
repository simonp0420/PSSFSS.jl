# Spatial integration study

## A — Direct summation

Solver commit `10126d637d1fdc132033c07e3b413696191c0240` is the reference. The [measurement protocol](README.md) reproduces the [results](results/baseline.md). No solver changes are part of this baseline.

Both current classes call [filljk!](../../src/Zint.jl) with singularity extraction enabled. Every unique ordered pair owns eight outputs. An iteration integrates the source triangle at seven points against the observation centroid and evaluates analytic singular integrals along three edges. The parallel loop has no competing matrix updates. Assembly coloring addresses a different stage.

The two [full fills](../../src/FillZY.jl) reuse spatial integrals while the phases and smoothing parameter remain unchanged within the solver's cache rules. At fixed oblique angles the phase generally changes with frequency. A rationally interpolated sweep incurs these costs at the frequencies actually analyzed. For a typical 101-point request the user's estimate is about 10–50 analyses. At normal incidence with fixed smoothing the first analysis generally pays the spatial cost once. These single-frequency measurements do not estimate solve or sweep time.

## What the baseline establishes

The [one-thread profile](results/rings.txt) locates the cost inside [PGF.jl](../../src/PGF.jl). On the 194-face disk the following counts include callees. Nested rows overlap.

| Sampled frame | Two nonzero phases | Normal |
|:---|---:|---:|
| All snapshots | 775 | 523 |
| jksums | 765 | 519 |
| Call to _jkring (line 78) | 697 | 453 |
| Loop computing distances (line 96) | 144 | 194 |
| Oblique reduction loop (line 111) | 441 | — |
| Normal reduction loop (line 102) | — | 133 |

The line containing the oblique sine/cosine evaluation (113) appears in 317 samples. Inlining and SIMD instruction scheduling limit line-level attribution. The counts support testing phase precomputation. They cannot predict the speedup from removing a specific operation.

The disk at (45°,30°) averaged 219.78 noncentral terms per sum, compared with 236.69 at (45°,0°) and 258.57 at normal incidence. Each ring r has 8r terms, so a call terminating at R evaluates 4R(R+1) noncentral terms. The oblique strip averaged 454.89 terms and reached ring 13. Count both pairs and terms when interpreting throughput. The six-ring minimum alone underestimates actual work on these meshes.

## Fixed-work comparison

The [single-thread kernel samples](results/kernels.csv) separate changes in convergence from the cost of a ring. Times below are median nanoseconds per call on the first quadrature point of each pair. Ring 7 always includes 56 lattice points.

| Case | Complete jksums | Ring 7 only |
|:---|---:|---:|
| disk_xy | 1181 | 287 |
| disk_x | 1334 | 283 |
| disk_normal | 825 | 171 |
| strip_xy | 2442 | 268 |
| strip_normal | 1394 | 146 |

The two oblique disk orientations had similar ring costs despite different convergence counts. Both use the complex phase path even when one phase vanishes. The 3,215-face disk took 12.58 s obliquely and 8.92 s normally for a direct call on 28 threads. In separate full fills, spatial integration accounted for 96.6% and 95.9% respectively. The strip with translated pairs shared spent just 27.0% of its oblique fill in spatial integration.

## B — Translation table

For each fresh fill, B enumerates the 65 rings once to store the scaled translations in the original order. Ring r starts after 4r(r−1) entries. The 17,160 two-component shifts occupy 274,560 bytes. The [comparison driver](compare.jl) keeps this separate experiment executable by substituting the lookup into the pinned reference. B still enumerates (m,n) while evaluating each ring to compute its phase arguments. This isolates the translation arithmetic.

## C — Translation and phase tables

[SpatialLattice](../../src/PGF.jl) stores the same shifts. At oblique incidence it also stores sine and cosine components of −(mψ₁ + nψ₂) from the original `sincos_fast`, bringing the payload to 549,120 bytes. The normal path uses empty phase vectors. Both paths traverse the table directly, so the B/C comparison includes the benefit of eliminating repeated index enumeration. The normal path also skips forming unused phase arguments.

The table belongs to one [filljk!](../../src/Zint.jl) call. All workers read it and retain private distance scratch space. Neither the sheet nor any global cache needs new invalidation logic. The public single-point `jksums` continues to compute terms on demand. Both paths share the central extraction, ring convergence logic and reductions. The original quadrature, precision, lattice ordering and stopping criteria remain in effect.

### Two rejected implementations

1. The first lookup used a separate inline helper for phase access. The initial two-phase disk failed byte comparison on J before any samples were retained. On Julia 1.13.4 the compiled oblique loop lost its vector reductions. Moving the choice between the table and direct calculation into the SIMD loop restored the vector reductions and passed the byte checks. No tolerance was introduced.
2. The [first complete comparison](results/paired.md) used the loop below in place of the grouped loop and its two comment lines in `_jkring` (PGF blob `d6b6e064e05ee8b6e66957c36f18ee7a61f9ebf3`). C improved the oblique disk but regressed at normal incidence. On 858 faces at 28 threads, median direct times were 882/854/596 ms for A/B/C obliquely and 616/582/665 ms normally.

```julia
    @inbounds for i in 1:8r
        distances[i] = norm(x - lattice.shifts[offset + i])
    end
```

The [second comparison](results/grouped.md) uses groups of eight independent distances. Every ring contains exactly 8r points, so there is no remainder. A fixed-size inner loop permits unrolling without changing the norm expression or the order of floating-point reductions. We reran A and B alongside C to account for variation between sessions. The [raw files](results/) preserve execution order, allocation counts and GC times.

### Decision

Keep the grouped C implementation. Across 26 case/thread combinations C won all 156 direct integration comparisons against A. At 28 threads oblique direct speedups ranged from 1.79× to 1.91×. Translation precomputation alone yielded 1.03× to 1.09× on those oblique cases. These ratios use matched medians from the second run.

The [3,215-face disk](results/large_grouped_28.csv) used three full-fill rounds per incidence at 28 threads. Median seconds are shown below. Spatial times came from the internal timer and include table creation.

| Incidence | A spatial | B spatial | C spatial | A full | B full | C full |
|:---|---:|---:|---:|---:|---:|---:|
| 45°, 30° | 13.158 | 12.300 | 7.121 | 13.614 | 12.726 | 7.576 |
| Normal | 8.849 | 8.448 | 7.469 | 9.212 | 8.798 | 7.809 |

Full fills also include spectral work and assembly. For the highly repetitive normal strip at 28 threads the direct median fell from 21.70 to 19.09 ms, but the full median rose from 93.38 to 94.04 ms with three wins in six trials. There is no clear overall gain in that case. Cached fills bypass the changed routine entirely.

## D1 and D2 — Local sums and output storage

The [paired results](results/accum.md) compare against grouped C in the same processes. C's Zint blob is `d9a251c2b17dd4f9f44440504a770895bd0ba29a`. The driver verifies the reconstruction before timing. The [protocol](README.md) describes the reference and the run order.

D1 initializes six complex quadrature sums, a two-component vector and a real scalar inside each independent pair iteration. It stores the six moments after quadrature and both analytic results after extraction. The three-edge loop uses ordinary ordered addition to avoid authorizing reassociation of the local sums. D1 keeps C's serial initialization to isolate the effect of changing the pair loop.

D2 drops the initialization. It reuses every correctly sized vector and uses `similar` to allocate uninitialized storage on size changes. Every iteration assigns all eight values. If extraction is disabled for a nonself pair the two analytic values are explicitly stored as zero. [Buffer checks](buffers.jl) compare both variants against C for both extraction modes, with fresh and NaN-filled storage. [Unit tests](../../test/Zint_test.jl) also verify array identity on reuse.

### Measurements and decision

We retained D2 for the unconditional writes and removal of redundant initialization. D1 alone showed no consistent speedup. D2 improved the median direct time over C in 18 of 26 case/thread combinations. The largest slowdown was the eight-thread normal strip (23.99 to 25.87 ms). On the eight-thread cross D2 lost all six direct comparisons but won five full fills. The short runs give mixed evidence for small differences.

The [large disk](results/large_accum_28.csv) used three cyclic full fills per variant at 28 threads. Values are median seconds. The spatial column comes from the solver's timer in each full fill.

| Incidence | C spatial | D1 spatial | D2 spatial | C full | D1 full | D2 full |
|:---|---:|---:|---:|---:|---:|---:|
| 45°, 30° | 6.627 | 6.616 | 6.454 | 7.047 | 7.030 | 6.879 |
| Normal | 7.274 | 7.263 | 7.288 | 7.633 | 7.611 | 7.628 |

D2 finished first in all three oblique rounds. The median full time fell by 2.4% relative to C. The normal difference was below 0.1% and D2 beat C once. Use these matched timings for D's effect because absolute C times changed between benchmark sessions.

The [isolated clearing pass](results/clearing.csv) took median times of 0.021, 0.085, 4.38 and 69.47 ms for 15,124, 37,636, 736,164 and 10,336,225 pairs respectively. At 120 bytes per pair the largest pass writes 1,240,347,000 bytes. This is avoided write traffic, with unchanged persistent storage. Its isolated cost is about 1% of the large spatial time. The three full-fill rounds cannot establish how much of the remaining difference came from cache effects or run-to-run variation.

## E — Precomputed face geometry

**We chose D2 as the reference for F.** The [comparison](results/geometry.md) found small, inconsistent changes on the priority oblique workloads. E finished first in 93 of 156 direct pairs and 82 of 168 full-fill pairs. All 648 calls passed the byte checks. The samples compare fresh fills and exclude the solve.

The [archived E implementation](Zint_E.jl) builds two arrays before launching the parallel loop. Each source record holds three vertices, seven quadrature points, three unit edge tangents, three outward normals and twice the area. That occupies 264 bytes per face. Observation centroids use a separate contiguous array of 16 bytes per face so reading a centroid does not require loading the full source record. All tasks read these arrays. The payload is 900,200 bytes on 3,215 faces and 560,000 bytes on 2,000 faces. The storage lasts one fresh fill and adds no persistent cache.

The source point is formed in local coordinates before subtraction and scaling, exactly as in D2. The projected edge length stays inside the pair loop as `lp - lm` because substituting a precomputed length could change rounding at the edge-extension threshold. The lattice sums, convergence test, integration and reduction order are unchanged.

The [3,215-face disk](results/large_geometry_28.csv) used six alternating pairs at 28 threads. Times are median milliseconds. The spatial times come from the internal timer in the same full fills.

| Incidence | D2 spatial | E spatial | D2 full | E full | E full wins |
|:---|---:|---:|---:|---:|---:|
| 45°, 30° | 6768.0 | 6794.5 | 7193.78 | 7225.33 | 1/6 |
| Normal | 7652.5 | 7619.5 | 8017.61 | 7969.78 | 4/6 |

On the 858-face oblique disk at 28 threads E won all six full fills (431.39 to 424.66 ms), but direct integration was nearly tied (384.86 to 384.32 ms, three wins). The small gain did not carry over to the larger oblique disk. The extra allocation and setup therefore lack a consistent payoff. Further investigation should focus on the lattice kernel, which still runs seven times per representative pair.

## F — Spatial task scheduling

**Keep F2.** Change only the spatial loop in [filljk!](../../src/Zint.jl). Each pair retains exclusive ownership of its outputs and its original arithmetic. Spectral integration and matrix assembly retain their existing schedulers.

The [dynamic sweep](results/chunks.md) tested 1, 2, 4, 8, 16 and 32 chunks per Julia worker on the i7-14700. D2 requests two. With 28 threads the median at 32 was lower than at two in all eight cases and lowest of the six settings in six cases. The oblique strip favored 16 and the 858-face oblique disk favored eight. One-thread results were mixed. The choice of 32 is a tuning decision for this workload and machine. We did not measure larger counts or pin threads to processor cores.

### Why use a greedy scheduler?

Smaller chunks give faster workers more opportunities to take additional pairs before the loop ends. Pair costs also vary with the number of lattice rings. These effects are plausible explanations for the timing differences. The experiment did not separately measure their contributions.

F1 uses 32 dynamic chunks per worker. Each task can require its own distance and phase scratch arrays. F2 requests the same number of chunks, with one greedy task per worker taking consecutive ranges from a shared queue. This keeps nearby pair indices together and allows each task to reuse its scratch space across chunks. Task counts describe requested parallelism, without binding tasks to particular cores.

For the 858-face oblique disk at 28 threads, median allocations per direct call were 1.09 MB (D2), 9.16 MB (F1) and 1.21 MB (F2). Median times were 482.56, 446.64 and 439.68 ms. F1 sometimes ran faster than F2, including on the split rings at 28 threads. F2 retained the benefits of finer scheduling with substantially less allocation than F1.

### Independent comparison

In the [fixed-code runs](results/schedule.md), F2 beat D2 in 106 of 108 direct pairs at eight and 28 threads. Its direct median improved in all 18 of those case/thread combinations. One thread showed little systematic change. The normal strip at one thread rose from 125.03 to 127.39 ms.

The [large disk](results/large_schedule_28.csv) used three cyclic full-fill rounds at 28 threads. Times below are median seconds. The internal spatial timer includes table setup and scheduling.

| Incidence | D2 spatial | F1 spatial | F2 spatial | D2 full | F1 full | F2 full |
|:---|---:|---:|---:|---:|---:|---:|
| 45°, 30° | 6.538 | 6.258 | 6.254 | 6.970 | 6.734 | 6.697 |
| Normal | 7.204 | 7.084 | 7.041 | 7.565 | 7.471 | 7.430 |

F2 beat D2 in all six large full-fill pairs. Three rounds per incidence provide limited precision for small differences. The [driver](scheduling.jl) checked every spatial output against D2 in 648 timed sweep calls and 954 timed comparison calls. All full matrices were checked byte for byte as well. The [buffer checks](buffers.jl) include a four-pair case with more workers than pairs and both extraction modes.

## G — Distance calculations and quadrature batching

### F2 profile

The [profile](results/profile_f2.txt) sampled 16 warmed spatial calls on one thread per case before the G edits. Counts below are inclusive samples at source lines in F2. The rows overlap. Inlining and instruction scheduling limit line-level attribution.

| Frame | Two-phase disk | Normal disk | Two-phase strip |
|:---|---:|---:|---:|
| All snapshots | 1309 | 1428 | 1030 |
| jksums, line 85 | 1285 | 1400 | 1014 |
| Call to _jkring, line 107 | 1095 | 1210 | 866 |
| Task-local lookup, line 125 | 174 | 215 | 64 |
| Distances, line 129 | 483 | 574 | 464 |
| Call to _sumring, line 131 | 378 | 375 | 301 |

With translations and phases already tabulated, the repeated distance calculation was the largest sampled line in the ring routine on all three inputs. This motivated two changes before trying the seven-point batch.

### Experiments

1. **G1** retrieves the task-local distance array once per spatial sum and passes it to the successive ring calls. No scratch buffer is shared between tasks. The original single-point path with explicit lattice vectors still constructs angles on demand.
2. **G2** also moves the scaled-norm fallback outside the loop over lattice displacements. Each distance uses the square root of the sum of the two squared components. A Boolean reduction flags any zero or nonfinite distance. In that case the entire ring is recomputed with the original StaticArrays norm before summation. This preserves the scaled path when squaring underflows or overflows. The common loop has no per-point fallback branch. Julia 1.13.4 emitted four-wide Float64 square roots on the test CPU. The loop uses ordinary floating-point arithmetic and keeps the original J/K reductions unchanged.
3. **G3** also visits rings in the outer loop and the seven quadrature points in the inner loop. The [batch routine](batched.jl) tracks seven independent complex J/K sums. A seven-bit mask drops each point as soon as its own original convergence check succeeds. Points retain the original central extraction, ring order, minimum and maximum ring counts, tolerance and quadrature weighting order. The trial uses G2's vectorization over lattice points within each ring and reuses one scratch array for the batch.

The [driver](quadrature.jl) derives G1 and G3 in memory. It verifies F2 and G2 against their full source blob IDs. The [point tests](verify_quadrature.jl) compare individual sums before applying the quadrature weights, spanning all 65 rings and four phase combinations. The [PGF tests](../../test/PGF_test.jl) also exercise finite norms at component scales of 1e−200 and 1e200.

### Decision

**G2 was selected over G1 and G3.** In the [four-way comparison](results/quadrature.md), G2 beat F2 in 104 of 104 direct spatial pairs and 105 of 112 full-fill pairs. G3 beat G2 in 48 of 104 direct pairs and 55 of 112 full-fill pairs. These counts include one, eight and 28 threads. All 864 timed calls matched F2 byte for byte. Verification separately compared individual rings and quadrature points, including two-phase, one-phase and zero-phase inputs.

The [3,215-face disk](results/large_quadrature_28.csv) used four balanced rounds at 28 threads. Times are median seconds. Spatial times come from the timer inside each fresh full fill.

| Measurement | F2 | G1 | G2 | G3 | F2/G2 |
|:---|---:|---:|---:|---:|---:|
| Oblique spatial | 6.282 | 5.982 | 4.342 | 4.355 | 1.447× |
| Oblique full | 6.739 | 6.439 | 4.822 | 4.813 | 1.397× |
| Normal spatial | 7.024 | 6.610 | 4.631 | 4.807 | 1.517× |
| Normal full | 7.416 | 6.999 | 5.022 | 5.202 | 1.477× |

Reusing scratch storage reduced the oblique spatial median by about 5%. The distance loop delivered the larger gain. Batching saved another 9 ms in the oblique full-fill median but lost 13 ms on its spatial component and lost all four normal full fills against G2. This implementation still evaluates the distances, exponentials and reductions separately at each active point. The extra bookkeeping did not provide a consistent benefit. The conclusion is specific to this ring-major implementation and these measurements.

## Final comparison

**G2 was the candidate for the cumulative comparison against A.** The [paired comparison](results/a_g2.md) measures the cumulative gain over A with graph-colored assembly held fixed. Over one, eight and 28 threads, G2 won 156 of 156 direct pairs and 166 of 168 full-fill pairs. All 648 timed calls matched A byte for byte on the eight spatial arrays. All 336 full calls also matched the complete Z or Y matrix. Both timing losses occurred on the normal strip at 28 threads, where face-pair reuse leaves relatively little spatial work. Its median full-fill gain of 1.04× is small enough to treat cautiously.

On the 3,215-face oblique disk at 28 threads, the median time for a fresh full fill fell from 12.840 to 4.816 s (2.67×). The internal spatial timer fell from 12.408 to 4.335 s, about 97% and 90% of the respective totals. At normal incidence the full fill fell from 9.160 to 5.051 s (1.81×). These large cases measure one fresh matrix each time. The sweep comparison uses smaller meshes to include the costs of setup, factorization, solution and interpolation over repeated runs.

The 858-face disk shows how the gain changes with scope. At 45° elevation and 30° azimuth, G2 sped up direct integration by 2.95× and the full fill by 2.65× at 5 GHz. Direct allocation rose from about 541 to 821 kB per call. The complete 4–6 GHz sweep took 6.106 s with G2 versus 10.899 s with A (1.79×). Of 101 requested points, rational interpolation selected eight, slightly below the typical 10–50 range. The oblique disk saved 4.793 s over eight integrations. The normal disk selected the same frequencies but integrated only once, saving 0.271 s overall (1.07×). The oblique magnetic split ring required 14 analyses and 14 integrations, saving 3.186 s (2.30×). The sweep savings depend on both the number of spatial recomputations and the time spent solving the system.

G2 won all 18 sweep pairs. The selected frequency order, final arrays and all four complex scattering blocks at every requested frequency matched A exactly for all 36 timed sweeps. Separate replays checked all eight arrays and the complete matrix at each of the 30 analyzed frequencies across the three cases. This tests equivalence through interpolation. It does not measure the interpolation error against an exhaustive sweep.

## G4 ? Simplified distance calculation

**Use G4 in production.** The tabulated ring method now evaluates `sqrt(dx * dx + dy * dy)` directly. This assumes the scaled displacements in practical FSS geometries are within the range where the squared norm is representable. Inputs such as 1e?200 or 1e200 can give zero or infinity even when the mathematical distance is finite. Support for such artificial scales was explicitly dropped. No tolerance was introduced for realistic inputs, including low-amplitude contributions. The original method taking explicit lattice vectors still uses `norm`.

The [G2/G4 comparison](results/distance.md) isolates the removal of the Boolean reduction and fallback loop. Both versions generated [four-wide Float64 square roots](results/distance_simd.txt) on the test CPU. Across one, eight and 28 threads, G4 won 146 of 156 direct pairs and 136 of 168 full-fill pairs. All 648 timed calls matched the eight G2 spatial arrays byte for byte. The 336 full calls also matched the complete matrices.

At 28 threads G4 won all six fresh fills of each 3,215-face disk. The oblique median fell from 4.776 to 4.520 s (5.4% less time) and the normal median from 5.208 to 4.909 s (5.7% less). Improvements varied with the spatial share. On the normal strip the spatial median fell from 8.0 to 7.5 ms while the full-fill median rose from 77.2 to 86.0 ms. These comparisons measure fresh fills. The earlier A/G2 sweep timings remain specific to G2.

## Acceptance

Require identical bits for all J and K integrals and their moments, both components of the analytic vector integral, the analytic scalar integral and every Z or Y matrix entry. Preserve signed zeros and inspect real and imaginary components independently on any failure. A global norm can mask low-amplitude differences. Investigate the first discrepancy before considering a different criterion.

Repeated baseline results establish reproducibility. They do not independently establish physical accuracy. Keep the existing [integration tests](../../test/Zint_test.jl) and [Green's function tests](../../test/PGF_test.jl) as independent checks. Changes to the quadrature, convergence, singularity extraction, precision or interpolation are outside this phase.
