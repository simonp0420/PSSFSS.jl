# E — Colored assembly with on-demand local interactions

2026-12-16 · Intel Core i7-14700 · Windows · [Benchmark protocol](../README.md)

**Precomputation paid off for the strips.** On the large strip at 28 threads,
E took 21.191 ms versus 8.810 ms for [D](colored.md). E avoided a 2.18 MB
table but evaluated four million local blocks instead of 15,124. On the
Jerusalem cross E avoided a 45.19 MB table with little difference in the
standard 28-thread assembly medians. The paired trials below show a larger
advantage for E on that mesh.

## D versus E

Both versions keep the same UFP search, spatial and spectral integrals,
face colors and update order. E evaluates each local block using the actual
pair's vertices. The compression column gives physical face pairs per UFP.
Table MB is the array payload avoided by E, computed as 144 bytes per UFP
when D precomputes. Times are median assembly milliseconds, including table
construction in D.

| Case | Compression | Table MB | D, 1 thread | E, 1 thread | D, 28 threads | E, 28 threads |
|:---|---:|---:|---:|---:|---:|---:|
| strip_30 | 27.46 | 0.17 | 0.492 | 1.422 | 0.206 | 0.440 |
| strip_60 | 99.01 | 0.75 | 7.605 | 24.024 | 1.099 | 2.843 |
| strip_100 | 264.48 | 2.18 | 51.725 | 179.273 | 8.810 | 21.191 |
| strip_100_oblique | 264.48 | 2.18 | 54.074 | 176.061 | 10.270 | 21.380 |
| absorber_disk | 1.00 | 0 | 34.100 | 33.356 | 7.006 | 6.018 |
| jerusalem | 1.62 | 45.19 | 26.250 | 28.862 | 4.846 | 4.752 |
| split_ring | 1.00 | 0 | 10.766 | 11.063 | 2.366 | 2.578 |

### Assembly time ratio by thread count

E time divided by D time. Values above 1 favor precomputation. D and E
already use on-demand blocks for the disk and split ring. Their differences
illustrate variability between separate five-sample runs. The benchmark
set has no compression ratios between 1.62 and 27.46, so it cannot locate
a general crossover threshold.

| Case | 1 | 2 | 4 | 8 | 14 | 20 | 28 |
|:---|---:|---:|---:|---:|---:|---:|---:|
| strip_30 | 2.89× | 2.90× | 2.28× | 3.10× | 1.28× | 1.72× | 2.14× |
| strip_60 | 3.16× | 3.49× | 4.12× | 3.94× | 2.63× | 3.06× | 2.59× |
| strip_100 | 3.47× | 3.51× | 3.35× | 3.24× | 2.48× | 2.16× | 2.41× |
| strip_100_oblique | 3.26× | 3.66× | 3.34× | 3.59× | 2.76× | 2.70× | 2.08× |
| absorber_disk | 0.98× | 1.03× | 1.04× | 1.09× | 0.96× | 1.03× | 0.86× |
| jerusalem | 1.10× | 0.88× | 0.73× | 0.90× | 0.94× | 1.08× | 0.98× |
| split_ring | 1.03× | 0.84× | 1.28× | 1.28× | 0.91× | 1.11× | 1.09× |

## Paired Jerusalem-cross check

[compare_blocks.jl](../compare_blocks.jl) ran ten pairs per thread count,
alternating D-first and E-first. Both methods shared the same mesh and
cached spatial integrals in one process per thread count. Each matrix
agreed with the D reference to a relative Frobenius tolerance of 10⁻¹².
Assembly times and whole-fill allocation sizes are medians. The last
column is the median of the paired allocation differences in decimal MB.

| Threads | D (ms) | E (ms) | E faster out of 10 | D allocated MB | E allocated MB | Saved MB |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 31.680 | 27.654 | 10 | 78.49 | 33.30 | 45.19 |
| 8 | 7.835 | 4.919 | 10 | 78.60 | 33.41 | 45.20 |
| 28 | 8.832 | 3.544 | 10 | 78.74 | 33.52 | 45.22 |

Julia's allocated byte counts include transient allocations. Peak resident
RAM was not measured. These paired runs and the standard suite use different
warm-up and integral reuse protocols. The magnitude of the timing difference
varied between them, particularly at 28 threads. The standard suite's full
fill times there were 454.4 ms for D and 473.9 ms for E, with integration
accounting for most of the time.

Raw pairs at [1 thread](paired_cross_1.csv), [8 threads](paired_cross_8.csv)
and [28 threads](paired_cross_28.csv).

## Verification and standard run details

All 245 accepted matrices exactly matched their respective warm-up matrices.
The precomputation timer read zero in every sample. At one and eight threads
all seven matrices passed entrywise comparison against the saved A references
with relative and absolute tolerances of 10⁻¹⁰. Maximum relative Frobenius
error was 9.92 × 10⁻¹⁷ or less. Both protocols discarded samples with Julia
compilation time.

PSSFSS `9c662cc872b0ed51ec57b03bbbce38ea8d931421` · Julia 1.13.4 · raptorlake · 5 samples per configuration

Git HEAD above is the base revision. Tested `src/FillZY.jl` blob `decbc3a439899c8c22550e82462be2993eaa92a8`.

Assembly includes face setup, local block precomputation and global assembly. For on-demand cases global assembly includes block evaluation. Phase medians need not sum to the median of the combined times.

Tested `src/RWG.jl` blob `55765a60915ff38c63973cd2ff20deb8966162cb`.

## Coloring at mesh setup

Coloring runs once per mesh. Times are medians of independent single-threaded coloring calls pooled across all runs and excluded from fills.

| Case | Faces per color | Coloring (μs) |
|:---|:---|---:|
| `strip_30` | 45 / 45 / 45 / 45 | 2.7 |
| `strip_60` | 180 / 180 / 180 / 180 | 11.4 |
| `strip_100` | 500 / 500 / 500 / 500 | 34.7 |
| `strip_100_oblique` | 500 / 500 / 500 / 500 | 28.8 |
| `absorber_disk` | 214 / 214 / 215 / 215 | 17.6 |
| `jerusalem` | 179 / 179 / 178 / 178 | 11.0 |
| `split_ring` | 128 / 128 / 127 / 127 | 10.7 |

Columns give the number of Julia worker threads. Speedup uses the one-thread median.

## Median assembly time (ms)

| Case | RWGs | 1 | 2 | 4 | 8 | 14 | 20 | 28 |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| `strip_30` | 267 | 1.422 | 0.784 | 0.396 | 0.403 | 0.214 | 0.330 | 0.440 |
| `strip_60` | 1074 | 24.024 | 12.194 | 7.828 | 5.624 | 3.422 | 3.444 | 2.843 |
| `strip_100` | 2990 | 179.273 | 86.114 | 54.297 | 35.709 | 27.017 | 23.694 | 21.191 |
| `strip_100_oblique` | 2990 | 176.061 | 89.261 | 54.345 | 36.054 | 26.608 | 26.412 | 21.380 |
| `absorber_disk` | 1248 | 33.356 | 17.116 | 10.548 | 8.862 | 6.898 | 7.597 | 6.018 |
| `jerusalem` | 961 | 28.862 | 13.192 | 7.888 | 5.696 | 5.079 | 5.604 | 4.752 |
| `split_ring` | 508 | 11.063 | 5.945 | 4.576 | 3.564 | 2.280 | 2.842 | 2.578 |

## Assembly speedup

| Case | RWGs | 1 | 2 | 4 | 8 | 14 | 20 | 28 |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| `strip_30` | 267 | 1.00× | 1.81× | 3.59× | 3.53× | 6.64× | 4.31× | 3.23× |
| `strip_60` | 1074 | 1.00× | 1.97× | 3.07× | 4.27× | 7.02× | 6.98× | 8.45× |
| `strip_100` | 2990 | 1.00× | 2.08× | 3.30× | 5.02× | 6.64× | 7.57× | 8.46× |
| `strip_100_oblique` | 2990 | 1.00× | 1.97× | 3.24× | 4.88× | 6.62× | 6.67× | 8.23× |
| `absorber_disk` | 1248 | 1.00× | 1.95× | 3.16× | 3.76× | 4.84× | 4.39× | 5.54× |
| `jerusalem` | 961 | 1.00× | 2.19× | 3.66× | 5.07× | 5.68× | 5.15× | 6.07× |
| `split_ring` | 508 | 1.00× | 1.86× | 2.42× | 3.10× | 4.85× | 3.89× | 4.29× |

## Median full fill time (ms)

| Case | RWGs | 1 | 2 | 4 | 8 | 14 | 20 | 28 |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| `strip_30` | 267 | 95.2 | 68.2 | 62.9 | 58.6 | 60.6 | 57.9 | 62.4 |
| `strip_60` | 1074 | 159.2 | 114.5 | 86.7 | 79.3 | 76.7 | 74.6 | 77.2 |
| `strip_100` | 2990 | 409.4 | 233.5 | 167.4 | 132.3 | 121.7 | 111.9 | 114.7 |
| `strip_100_oblique` | 2990 | 501.6 | 294.2 | 197.2 | 144.6 | 128.6 | 129.6 | 117.8 |
| `absorber_disk` | 1248 | 4177.3 | 2236.8 | 1322.5 | 877.7 | 793.0 | 707.1 | 680.8 |
| `jerusalem` | 961 | 2989.5 | 1503.5 | 915.8 | 629.6 | 544.1 | 491.8 | 473.9 |
| `split_ring` | 508 | 1569.5 | 840.4 | 501.6 | 338.5 | 306.4 | 292.3 | 266.6 |

## Median face setup (ms)

| Case | RWGs | 1 | 2 | 4 | 8 | 14 | 20 | 28 |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| `strip_30` | 267 | 0.009 | 0.007 | 0.006 | 0.008 | 0.007 | 0.008 | 0.009 |
| `strip_60` | 1074 | 0.028 | 0.025 | 0.026 | 0.025 | 0.025 | 0.031 | 0.044 |
| `strip_100` | 2990 | 0.074 | 0.062 | 0.070 | 0.065 | 0.080 | 0.085 | 0.077 |
| `strip_100_oblique` | 2990 | 0.063 | 0.065 | 0.085 | 0.084 | 0.092 | 0.100 | 0.085 |
| `absorber_disk` | 1248 | 0.073 | 0.071 | 0.082 | 0.101 | 0.095 | 0.110 | 0.107 |
| `jerusalem` | 961 | 0.043 | 0.047 | 0.038 | 0.072 | 0.064 | 0.084 | 0.058 |
| `split_ring` | 508 | 0.044 | 0.036 | 0.046 | 0.056 | 0.057 | 0.062 | 0.059 |

## Median local block precomputation (ms)

| Case | RWGs | 1 | 2 | 4 | 8 | 14 | 20 | 28 |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| `strip_30` | 267 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| `strip_60` | 1074 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| `strip_100` | 2990 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| `strip_100_oblique` | 2990 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| `absorber_disk` | 1248 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| `jerusalem` | 961 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| `split_ring` | 508 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |

## Median global matrix assembly (ms)

| Case | RWGs | 1 | 2 | 4 | 8 | 14 | 20 | 28 |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| `strip_30` | 267 | 1.402 | 0.777 | 0.389 | 0.395 | 0.206 | 0.322 | 0.431 |
| `strip_60` | 1074 | 23.997 | 12.166 | 7.798 | 5.599 | 3.397 | 3.410 | 2.799 |
| `strip_100` | 2990 | 179.191 | 86.060 | 54.235 | 35.643 | 26.916 | 23.608 | 21.116 |
| `strip_100_oblique` | 2990 | 176.005 | 89.196 | 54.211 | 35.983 | 26.445 | 26.262 | 21.295 |
| `absorber_disk` | 1248 | 33.276 | 17.034 | 10.463 | 8.761 | 6.800 | 7.489 | 5.913 |
| `jerusalem` | 961 | 28.830 | 13.129 | 7.851 | 5.661 | 4.998 | 5.517 | 4.703 |
| `split_ring` | 508 | 11.001 | 5.894 | 4.542 | 3.526 | 2.218 | 2.766 | 2.531 |
