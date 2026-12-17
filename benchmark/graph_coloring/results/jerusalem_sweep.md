# Jerusalem cross: J and M on matched meshes

2026-12-16 · Intel Core i7-14700 · Windows · Julia 1.13.4

**J and M favored the same method in 25 of 27 mesh and thread-count
combinations**, judged by median assembly time. The exceptions were
`ntri=675` at eight threads and `ntri=125` at 28 threads. The second
exception involved times below 0.3 ms.

At the original `ntri=800` (714 faces, 961 RWGs), [E, on demand](on_demand.md)
won 27 of 30 J pairs and 28 of 30 M pairs against [D, precomputed](colored.md).
E reduced allocations per warmed fill by about 45.2 MB in both classes.
At 28 threads, assembly fell from 8.073 to 3.673 ms for J and from
8.005 to 4.009 ms for M. These timings exclude integral evaluation.

## Choosing a strategy

- At 1.49× and 1.62× compression, E had the lower median for both classes
  at every thread count. At 37.57× and 82.55×, D had the lower median throughout.
- At 2.41×, D won nine of ten pairs per class with one thread. With eight
  threads, E won nine J pairs and eight M pairs. Results between 3× and 5×
  varied with mesh and thread count. Some medians and paired win counts
  favor different methods, so a precise universal cutoff is unsupported.
- Compression is not monotonic in the requested triangle count. For example,
  raising `ntri` from 450 to 550 to 675 gave 3.44×, 37.57× and 3.39×.
  The structured mesher rounds the number of subdivisions between required
  coordinates, changing how often triangle pairs repeat by translation.
  Use measured UFP counts for selection. Mesh size and reuse both changed
  in this experiment, so the results cannot separate their individual effects.

## Protocol

The [sweep](../README.md#jerusalem-cross-mesh-sweep) kept dimensions,
dielectric stack, frequency (5 GHz) and incidence (θ = 45°, ϕ = 1°) fixed.
It tested J with `fillz` and M with `filly` on the same geometry and RWG map.
Each of the 540 accepted D/E pairs used cached spatial integrals and alternated
which method ran first. Pairs with compilation were excluded. Every measured
matrix agreed with its own class and mesh's D reference at relative Frobenius
tolerance 10⁻¹². The allocation counts cover whole warmed fills and do not
measure peak RAM.

The D source is commit `9c662cc8`. E used `src/FillZY.jl` blob
`decbc3a439899c8c22550e82462be2993eaa92a8`. Raw pairs are available for
[1 thread](jerusalem_sweep_1.csv), [8 threads](jerusalem_sweep_8.csv) and
[28 threads](jerusalem_sweep_28.csv).

## Meshes and ratios

Compression is the number of ordered face pairs per unique face pair. Table MB is the payload of D's 3×3 blocks (144 bytes per unique pair). Each timing ratio divides the median assembly time for E by the median for D. Values below 1 favor on-demand evaluation. Column numbers are thread counts.

| ntri | Faces | RWGs | UFPs | Compression | Table MB | J 1 | M 1 | J 8 | M 8 | J 28 | M 28 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 350 | 394 | 509 | 104476 | 1.49 | 15.04 | 0.87 | 0.89 | 0.52 | 0.65 | 0.56 | 0.47 |
| 800 | 714 | 961 | 313788 | 1.62 | 45.19 | 0.87 | 0.91 | 0.54 | 0.58 | 0.45 | 0.50 |
| 200 | 168 | 192 | 11708 | 2.41 | 1.69 | 1.26 | 1.24 | 0.79 | 0.71 | 0.49 | 0.44 |
| 675 | 608 | 804 | 109180 | 3.39 | 15.72 | 1.15 | 1.18 | 0.79 | 1.03 | 1.11 | 1.25 |
| 450 | 480 | 636 | 67036 | 3.44 | 9.65 | 1.44 | 1.58 | 1.54 | 1.35 | 0.89 | 0.98 |
| 1075 | 1128 | 1560 | 302236 | 4.21 | 43.52 | 1.60 | 1.71 | 1.18 | 1.11 | 0.87 | 0.88 |
| 125 | 136 | 156 | 1828 | 10.12 | 0.26 | 2.44 | 2.67 | 1.84 | 1.31 | 0.72 | 1.05 |
| 550 | 544 | 720 | 7876 | 37.57 | 1.13 | 3.40 | 3.49 | 2.15 | 3.20 | 1.71 | 1.64 |
| 1200 | 1224 | 1692 | 18148 | 82.55 | 2.61 | 3.19 | 3.51 | 3.11 | 3.22 | 2.27 | 2.51 |

## Paired results

D and E times are medians in milliseconds. Wins count how often E finished assembly faster in ten pairs. Saved MB is the median reduction in allocated bytes for the entire warmed fill, in decimal megabytes.

### 1 thread

| ntri | J D | J E | J wins | J saved MB | M D | M E | M wins | M saved MB |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 350 | 8.034 | 7.004 | 8 | 15.046 | 8.150 | 7.264 | 8 | 15.046 |
| 800 | 28.510 | 24.672 | 9 | 45.187 | 27.548 | 24.940 | 8 | 45.187 |
| 200 | 0.969 | 1.221 | 1 | 1.688 | 1.006 | 1.252 | 1 | 1.688 |
| 675 | 14.262 | 16.456 | 0 | 15.724 | 14.846 | 17.529 | 0 | 15.724 |
| 450 | 7.364 | 10.593 | 0 | 9.655 | 6.551 | 10.357 | 1 | 9.655 |
| 1075 | 37.008 | 59.107 | 0 | 43.524 | 37.875 | 64.591 | 0 | 43.524 |
| 125 | 0.327 | 0.798 | 0 | 0.265 | 0.301 | 0.806 | 0 | 0.265 |
| 550 | 3.662 | 12.469 | 0 | 1.136 | 3.774 | 13.181 | 0 | 1.136 |
| 1200 | 20.804 | 66.438 | 1 | 2.615 | 19.609 | 68.773 | 0 | 2.615 |

### 8 threads

| ntri | J D | J E | J wins | J saved MB | M D | M E | M wins | M saved MB |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 350 | 2.241 | 1.171 | 8 | 15.055 | 2.118 | 1.383 | 7 | 15.054 |
| 800 | 7.460 | 4.022 | 10 | 45.196 | 7.580 | 4.433 | 10 | 45.195 |
| 200 | 0.347 | 0.275 | 9 | 1.696 | 0.451 | 0.320 | 8 | 1.696 |
| 675 | 3.394 | 2.692 | 4 | 15.732 | 2.795 | 2.877 | 5 | 15.732 |
| 450 | 1.294 | 1.997 | 4 | 9.664 | 1.585 | 2.145 | 4 | 9.663 |
| 1075 | 11.094 | 13.055 | 2 | 43.532 | 10.407 | 11.582 | 3 | 43.532 |
| 125 | 0.134 | 0.246 | 2 | 0.274 | 0.159 | 0.207 | 2 | 0.273 |
| 550 | 0.932 | 2.003 | 2 | 1.145 | 0.718 | 2.293 | 0 | 1.144 |
| 1200 | 4.732 | 14.715 | 0 | 2.624 | 3.819 | 12.290 | 0 | 2.623 |

### 28 threads

| ntri | J D | J E | J wins | J saved MB | M D | M E | M wins | M saved MB |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 350 | 2.421 | 1.347 | 8 | 15.080 | 2.603 | 1.215 | 10 | 15.077 |
| 800 | 8.073 | 3.673 | 8 | 45.221 | 8.005 | 4.009 | 10 | 45.218 |
| 200 | 0.629 | 0.309 | 9 | 1.720 | 0.629 | 0.279 | 10 | 1.719 |
| 675 | 2.329 | 2.580 | 4 | 15.757 | 2.008 | 2.510 | 2 | 15.755 |
| 450 | 1.677 | 1.487 | 4 | 9.688 | 1.522 | 1.492 | 6 | 9.686 |
| 1075 | 9.915 | 8.668 | 7 | 43.557 | 10.494 | 9.216 | 7 | 43.555 |
| 125 | 0.249 | 0.179 | 8 | 0.297 | 0.246 | 0.258 | 4 | 0.296 |
| 550 | 0.952 | 1.631 | 1 | 1.169 | 0.968 | 1.589 | 0 | 1.167 |
| 1200 | 3.470 | 7.881 | 0 | 2.649 | 2.772 | 6.961 | 0 | 2.646 |
