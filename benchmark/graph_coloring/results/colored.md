# Graph-colored source-face assembly

2026-12-16 · Intel Core i7-14700 · Windows · [Benchmark protocol](../README.md)

For the 2,990-RWG strip at normal incidence, 28-thread assembly took
8.810 ms, **10.94× faster than the basis-function baseline**. The full fill
took 97.8 ms versus 191.4 ms. The colored loop retained C's local blocks,
replaced buffered and locked updates with direct writes, and waited between
colors. D's own speedup from one to 28 threads was 5.87× for assembly.

## Fastest observed assembly for each implementation

Each cell gives the lowest median in milliseconds with its thread count in
parentheses. The final column compares those minima. A is the [basis-function
loop](basis_function.md), B uses [locked unique face pairs](face_locking.md),
C uses [locked source faces](source_face_locking.md), and D uses colored
source faces. The comparisons include face setup and local block construction
where applicable. The A to D improvement includes all intervening changes.

| Case | A | B | C | D | A time / D time |
|:---|---:|---:|---:|---:|---:|
| strip_30 | 0.6 (28) | 4.6 (4) | 0.9 (1) | 0.13 (8) | 4.62× |
| strip_60 | 11.6 (28) | 76.5 (4) | 14.9 (1) | 1.099 (28) | 10.56× |
| strip_100 | 96.4 (28) | 585.9 (4) | 100.9 (1) | 8.81 (28) | 10.94× |
| strip_100_oblique | 99.6 (28) | 563.6 (4) | 110.8 (1) | 9.64 (14) | 10.33× |
| absorber_disk | 25.8 (28) | 78.3 (4) | 48.5 (1) | 7.006 (28) | 3.68× |
| jerusalem | 14.4 (28) | 31.4 (2) | 30.7 (1) | 4.846 (28) | 2.97× |
| split_ring | 5 (28) | 16.4 (2) | 14.2 (1) | 2.366 (28) | 2.11× |

## Comparison at 28 threads

Times are medians in milliseconds. Each speedup divides A's time by D's.
Recomputing spatial integrals dominates several full fills, so large assembly
gains can yield small changes in total time. These are separate five-sample
runs. Small differences may reflect timing variability, especially on the
smallest mesh where the baseline assembly timer rounds to 0.1 ms.

| Case | A assembly | D assembly | Assembly speedup | A full fill | D full fill | Full fill speedup |
|:---|---:|---:|---:|---:|---:|---:|
| strip_30 | 0.6 | 0.206 | 2.91× | 61.0 | 57.7 | 1.06× |
| strip_60 | 11.6 | 1.099 | 10.56× | 88.3 | 73.7 | 1.20× |
| strip_100 | 96.4 | 8.81 | 10.94× | 191.4 | 97.8 | 1.96× |
| strip_100_oblique | 99.6 | 10.27 | 9.70× | 198.7 | 111.0 | 1.79× |
| absorber_disk | 25.8 | 7.006 | 3.68× | 691.0 | 666.5 | 1.04× |
| jerusalem | 14.4 | 4.846 | 2.97× | 465.6 | 454.4 | 1.02× |
| split_ring | 5 | 2.366 | 2.11× | 265.4 | 258.5 | 1.03× |

## Verification

Every mesh passed the face coverage and RWG conflict checks. Each of 245
accepted fills was exactly equal under Julia's `isequal` to the warm-up
matrix for that case and thread count. At one and eight threads, every
entry passed `isapprox` against the saved A matrices with relative and
absolute tolerances of 10⁻¹⁰. Maximum relative Frobenius error was
1.08 × 10⁻¹⁶. Compilation time was excluded.

## Run details

PSSFSS `8f064b336c7914bf0a4b77c2fc70bc69f6ff02c4` · Julia 1.13.4 · raptorlake · 5 samples per configuration

Git HEAD above is the base revision. Tested `src/FillZY.jl` blob `01ed0348b2df37a2995b3fb465ecc3bcea7bdfd5`.

Assembly includes face setup, local block precomputation and global assembly. For on-demand cases global assembly includes block evaluation. Phase medians need not sum to the median of the combined times.

Tested `src/RWG.jl` blob `55765a60915ff38c63973cd2ff20deb8966162cb`.

## Coloring at mesh setup

Coloring runs once per mesh. Times are medians of independent single-threaded coloring calls pooled across all runs and excluded from fills.

| Case | Faces per color | Coloring (μs) |
|:---|:---|---:|
| `strip_30` | 45 / 45 / 45 / 45 | 2.4 |
| `strip_60` | 180 / 180 / 180 / 180 | 12.8 |
| `strip_100` | 500 / 500 / 500 / 500 | 33.9 |
| `strip_100_oblique` | 500 / 500 / 500 / 500 | 28.5 |
| `absorber_disk` | 214 / 214 / 215 / 215 | 16.8 |
| `jerusalem` | 179 / 179 / 178 / 178 | 11.8 |
| `split_ring` | 128 / 128 / 127 / 127 | 10.6 |

Columns give the number of Julia worker threads. Speedup uses the one-thread median.

## Median assembly time (ms)

| Case | RWGs | 1 | 2 | 4 | 8 | 14 | 20 | 28 |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| `strip_30` | 267 | 0.492 | 0.270 | 0.174 | 0.130 | 0.167 | 0.192 | 0.206 |
| `strip_60` | 1074 | 7.605 | 3.492 | 1.902 | 1.428 | 1.300 | 1.126 | 1.099 |
| `strip_100` | 2990 | 51.725 | 24.555 | 16.196 | 11.012 | 10.904 | 10.993 | 8.810 |
| `strip_100_oblique` | 2990 | 54.074 | 24.398 | 16.292 | 10.043 | 9.640 | 9.770 | 10.270 |
| `absorber_disk` | 1248 | 34.100 | 16.602 | 10.191 | 8.096 | 7.165 | 7.346 | 7.006 |
| `jerusalem` | 961 | 26.250 | 14.984 | 10.853 | 6.343 | 5.377 | 5.178 | 4.846 |
| `split_ring` | 508 | 10.766 | 7.096 | 3.577 | 2.783 | 2.512 | 2.570 | 2.366 |

## Assembly speedup

| Case | RWGs | 1 | 2 | 4 | 8 | 14 | 20 | 28 |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| `strip_30` | 267 | 1.00× | 1.82× | 2.83× | 3.78× | 2.95× | 2.56× | 2.39× |
| `strip_60` | 1074 | 1.00× | 2.18× | 4.00× | 5.33× | 5.85× | 6.75× | 6.92× |
| `strip_100` | 2990 | 1.00× | 2.11× | 3.19× | 4.70× | 4.74× | 4.71× | 5.87× |
| `strip_100_oblique` | 2990 | 1.00× | 2.22× | 3.32× | 5.38× | 5.61× | 5.53× | 5.27× |
| `absorber_disk` | 1248 | 1.00× | 2.05× | 3.35× | 4.21× | 4.76× | 4.64× | 4.87× |
| `jerusalem` | 961 | 1.00× | 1.75× | 2.42× | 4.14× | 4.88× | 5.07× | 5.42× |
| `split_ring` | 508 | 1.00× | 1.52× | 3.01× | 3.87× | 4.29× | 4.19× | 4.55× |

## Median full fill time (ms)

| Case | RWGs | 1 | 2 | 4 | 8 | 14 | 20 | 28 |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| `strip_30` | 267 | 94.4 | 70.3 | 61.2 | 60.4 | 56.8 | 59.5 | 57.7 |
| `strip_60` | 1074 | 141.6 | 92.9 | 74.6 | 71.5 | 72.1 | 73.2 | 73.7 |
| `strip_100` | 2990 | 286.6 | 169.4 | 125.8 | 112.3 | 102.4 | 97.6 | 97.8 |
| `strip_100_oblique` | 2990 | 403.6 | 211.3 | 162.7 | 115.6 | 109.2 | 103.1 | 111.0 |
| `absorber_disk` | 1248 | 4430.0 | 2096.9 | 1268.3 | 856.9 | 775.3 | 715.4 | 666.5 |
| `jerusalem` | 961 | 3090.2 | 1511.1 | 899.5 | 590.8 | 538.7 | 493.7 | 454.4 |
| `split_ring` | 508 | 1528.8 | 852.8 | 481.9 | 322.7 | 309.2 | 280.3 | 258.5 |

## Median face setup (ms)

| Case | RWGs | 1 | 2 | 4 | 8 | 14 | 20 | 28 |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| `strip_30` | 267 | 0.009 | 0.008 | 0.007 | 0.007 | 0.008 | 0.010 | 0.008 |
| `strip_60` | 1074 | 0.026 | 0.025 | 0.022 | 0.028 | 0.026 | 0.030 | 0.029 |
| `strip_100` | 2990 | 0.066 | 0.062 | 0.072 | 0.087 | 0.077 | 0.081 | 0.088 |
| `strip_100_oblique` | 2990 | 0.073 | 0.067 | 0.064 | 0.072 | 0.099 | 0.088 | 0.104 |
| `absorber_disk` | 1248 | 0.071 | 0.072 | 0.069 | 0.091 | 0.105 | 0.105 | 0.104 |
| `jerusalem` | 961 | 0.031 | 0.031 | 0.034 | 0.040 | 0.042 | 0.049 | 0.043 |
| `split_ring` | 508 | 0.045 | 0.045 | 0.048 | 0.061 | 0.063 | 0.065 | 0.071 |

## Median local block precomputation (ms)

| Case | RWGs | 1 | 2 | 4 | 8 | 14 | 20 | 28 |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| `strip_30` | 267 | 0.071 | 0.050 | 0.043 | 0.035 | 0.048 | 0.070 | 0.076 |
| `strip_60` | 1074 | 0.329 | 0.195 | 0.118 | 0.116 | 0.209 | 0.166 | 0.124 |
| `strip_100` | 2990 | 1.622 | 0.763 | 0.492 | 0.430 | 0.485 | 0.606 | 0.645 |
| `strip_100_oblique` | 2990 | 1.634 | 0.827 | 0.587 | 0.400 | 0.508 | 0.561 | 0.683 |
| `absorber_disk` | 1248 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| `jerusalem` | 961 | 18.601 | 11.642 | 8.089 | 4.634 | 3.681 | 3.498 | 3.193 |
| `split_ring` | 508 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |

## Median global matrix assembly (ms)

| Case | RWGs | 1 | 2 | 4 | 8 | 14 | 20 | 28 |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| `strip_30` | 267 | 0.407 | 0.208 | 0.127 | 0.088 | 0.117 | 0.106 | 0.122 |
| `strip_60` | 1074 | 6.626 | 3.274 | 1.763 | 1.280 | 1.063 | 0.938 | 0.856 |
| `strip_100` | 2990 | 50.304 | 23.770 | 15.638 | 10.476 | 10.322 | 10.286 | 8.057 |
| `strip_100_oblique` | 2990 | 52.227 | 23.363 | 15.635 | 9.538 | 8.961 | 8.678 | 8.832 |
| `absorber_disk` | 1248 | 34.029 | 16.536 | 10.103 | 8.000 | 7.083 | 7.233 | 6.892 |
| `jerusalem` | 961 | 6.602 | 4.717 | 2.674 | 1.668 | 1.683 | 1.673 | 1.573 |
| `split_ring` | 508 | 10.719 | 7.050 | 3.534 | 2.746 | 2.449 | 2.500 | 2.294 |

