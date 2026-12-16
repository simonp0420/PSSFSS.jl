# Source-face assembly with a shared spinlock

2026-12-16 · Intel Core i7-14700 · Windows · [Benchmark protocol](../README.md)

## Comparison with previous implementations

Median assembly times in milliseconds at one and 28 threads. A is the
[basis-function loop](basis_function.md), B is the [locked UFP loop](face_locking.md),
and C loops over source faces. All times exclude spatial and spectral integration.

| Case | A, 1 | A, 28 | B, 1 | B, 28 | C, 1 | C, 28 |
|:---|---:|---:|---:|---:|---:|---:|
| strip_30 | 6.6 | 0.6 | 9.1 | 12.9 | 0.9 | 12.8 |
| strip_60 | 110.5 | 11.6 | 146.3 | 244.6 | 14.9 | 236.5 |
| strip_100 | 860.0 | 96.4 | 1190.4 | 1942.9 | 100.9 | 1829.2 |
| strip_100_oblique | 852.5 | 99.6 | 1194.1 | 1987.6 | 110.8 | 1994.6 |
| absorber_disk | 179.2 | 25.8 | 245.6 | 374.8 | 48.5 | 389.2 |
| jerusalem | 91.8 | 14.4 | 48.0 | 265.0 | 30.7 | 206.2 |
| split_ring | 29.5 | 5.0 | 23.9 | 139.1 | 14.2 | 140.3 |

C was fastest on one thread for every case. On the 2,990-RWG strip it
took 100.9 ms to assemble the matrix, including precomputation of 15,124
blocks for four million face pairs. Global assembly still acquired a shared
spinlock for each contributing pair. At 28 threads, median block precomputation
took 0.548 ms while median global assembly took 1,828.616 ms. These timings
include useful work and synchronization together.

The large-strip times varied substantially at higher thread counts. For example,
the five normal-incidence global assembly samples at 14 threads ranged from
716.757 to 1,297.862 ms. The difference between normal and oblique medians
at this thread count is inconclusive.

## Numerical checks

At one and eight threads every entry in all seven matrices agreed with the
saved A references under Julia's `isapprox` with `rtol=1e-10` and `atol=1e-10`.
The largest relative Frobenius error was 1.10 × 10⁻¹⁶.

An additional 4×5 periodic rectangular mesh test used θ = 32° and ϕ = 51°,
with complex loading for Z. Changing `fufp` and rebuilding the integral
tables gave a relative difference of about 1.14 × 10⁻⁹ for both Z and Y
in **all three implementations**, above the 10⁻¹² cross-setting check.
For each fixed setting C agreed with A within 1.9 × 10⁻¹⁶. Switching between
precomputed and on-demand blocks with the same UFP mapping and integrals
gave a relative difference below 8 × 10⁻¹⁷.

## Run details

PSSFSS `3b36e2fd9264c1d1f3a196c5f759105c431feb15` · Julia 1.13.4 · raptorlake · 5 samples per configuration

Git HEAD above is the base revision. Tested `src/FillZY.jl` blob `f52709f1d6a9b4ba1ea20d59a1feee0066573364`.

Assembly includes face setup, local block precomputation and global assembly. For on-demand cases global assembly includes block evaluation. Phase medians need not sum to the median of the combined times.

Columns give the number of Julia worker threads. Speedup uses the one-thread median.

## Median assembly time (ms)

| Case | RWGs | 1 | 2 | 4 | 8 | 14 | 20 | 28 |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| `strip_30` | 267 | 0.9 | 2.1 | 3.4 | 5.4 | 5.4 | 11.4 | 12.8 |
| `strip_60` | 1074 | 14.9 | 26.3 | 65.3 | 84.0 | 147.9 | 195.2 | 236.5 |
| `strip_100` | 2990 | 100.9 | 248.9 | 422.8 | 627.3 | 1225.1 | 1707.4 | 1829.2 |
| `strip_100_oblique` | 2990 | 110.8 | 245.0 | 503.7 | 588.0 | 820.1 | 803.9 | 1994.6 |
| `absorber_disk` | 1248 | 48.5 | 53.1 | 90.4 | 159.2 | 246.9 | 355.6 | 389.2 |
| `jerusalem` | 961 | 30.7 | 41.3 | 68.5 | 118.0 | 167.7 | 204.9 | 206.2 |
| `split_ring` | 508 | 14.2 | 14.3 | 32.7 | 53.5 | 88.3 | 123.0 | 140.3 |

## Assembly speedup

| Case | RWGs | 1 | 2 | 4 | 8 | 14 | 20 | 28 |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| `strip_30` | 267 | 1.00× | 0.43× | 0.26× | 0.17× | 0.17× | 0.08× | 0.07× |
| `strip_60` | 1074 | 1.00× | 0.57× | 0.23× | 0.18× | 0.10× | 0.08× | 0.06× |
| `strip_100` | 2990 | 1.00× | 0.41× | 0.24× | 0.16× | 0.08× | 0.06× | 0.06× |
| `strip_100_oblique` | 2990 | 1.00× | 0.45× | 0.22× | 0.19× | 0.14× | 0.14× | 0.06× |
| `absorber_disk` | 1248 | 1.00× | 0.91× | 0.54× | 0.30× | 0.20× | 0.14× | 0.12× |
| `jerusalem` | 961 | 1.00× | 0.74× | 0.45× | 0.26× | 0.18× | 0.15× | 0.15× |
| `split_ring` | 508 | 1.00× | 0.99× | 0.43× | 0.27× | 0.16× | 0.12× | 0.10× |

## Median full fill time (ms)

| Case | RWGs | 1 | 2 | 4 | 8 | 14 | 20 | 28 |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| `strip_30` | 267 | 93.4 | 70.7 | 65.5 | 64.0 | 66.1 | 73.2 | 76.3 |
| `strip_60` | 1074 | 150.8 | 119.8 | 141.4 | 157.5 | 219.5 | 271.5 | 308.5 |
| `strip_100` | 2990 | 328.9 | 394.8 | 533.5 | 718.5 | 1317.2 | 1795.1 | 1916.3 |
| `strip_100_oblique` | 2990 | 458.5 | 444.2 | 634.3 | 695.1 | 913.6 | 898.0 | 2086.4 |
| `absorber_disk` | 1248 | 4509.4 | 2159.2 | 1368.2 | 1053.0 | 983.8 | 1033.7 | 1065.7 |
| `jerusalem` | 961 | 2899.1 | 1649.0 | 961.0 | 705.0 | 688.7 | 664.0 | 645.3 |
| `split_ring` | 508 | 1553.3 | 868.1 | 518.1 | 379.8 | 386.9 | 391.8 | 382.4 |

## Median face setup (ms)

| Case | RWGs | 1 | 2 | 4 | 8 | 14 | 20 | 28 |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| `strip_30` | 267 | 0.008 | 0.008 | 0.007 | 0.008 | 0.012 | 0.012 | 0.009 |
| `strip_60` | 1074 | 0.028 | 0.026 | 0.026 | 0.022 | 0.026 | 0.031 | 0.035 |
| `strip_100` | 2990 | 0.064 | 0.066 | 0.070 | 0.073 | 0.076 | 0.084 | 0.079 |
| `strip_100_oblique` | 2990 | 0.101 | 0.072 | 0.078 | 0.092 | 0.081 | 0.108 | 0.114 |
| `absorber_disk` | 1248 | 0.080 | 0.075 | 0.079 | 0.111 | 0.101 | 0.109 | 0.106 |
| `jerusalem` | 961 | 0.031 | 0.039 | 0.036 | 0.042 | 0.038 | 0.047 | 0.045 |
| `split_ring` | 508 | 0.054 | 0.053 | 0.039 | 0.061 | 0.056 | 0.065 | 0.047 |

## Median local block precomputation (ms)

| Case | RWGs | 1 | 2 | 4 | 8 | 14 | 20 | 28 |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| `strip_30` | 267 | 0.078 | 0.056 | 0.041 | 0.033 | 0.077 | 0.080 | 0.058 |
| `strip_60` | 1074 | 0.379 | 0.195 | 0.142 | 1.899 | 0.180 | 0.221 | 0.322 |
| `strip_100` | 2990 | 1.496 | 0.854 | 0.557 | 0.421 | 0.494 | 0.568 | 0.548 |
| `strip_100_oblique` | 2990 | 1.681 | 0.860 | 0.588 | 0.400 | 0.540 | 0.522 | 0.601 |
| `absorber_disk` | 1248 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| `jerusalem` | 961 | 17.822 | 12.563 | 9.375 | 7.347 | 6.486 | 4.440 | 7.504 |
| `split_ring` | 508 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |

## Median global matrix assembly (ms)

| Case | RWGs | 1 | 2 | 4 | 8 | 14 | 20 | 28 |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| `strip_30` | 267 | 0.810 | 1.990 | 3.242 | 5.382 | 5.336 | 11.269 | 12.690 |
| `strip_60` | 1074 | 14.548 | 26.094 | 65.147 | 82.236 | 147.612 | 195.093 | 236.414 |
| `strip_100` | 2990 | 99.109 | 247.808 | 422.143 | 626.774 | 1224.603 | 1706.760 | 1828.616 |
| `strip_100_oblique` | 2990 | 109.143 | 244.094 | 502.991 | 587.302 | 819.467 | 803.184 | 1993.930 |
| `absorber_disk` | 1248 | 48.426 | 52.996 | 90.312 | 159.122 | 246.836 | 355.467 | 389.094 |
| `jerusalem` | 961 | 13.988 | 29.896 | 59.115 | 114.272 | 161.159 | 194.634 | 195.521 |
| `split_ring` | 508 | 14.178 | 14.295 | 32.610 | 53.446 | 88.305 | 122.952 | 140.294 |

