# End-to-end sweep comparison

Median seconds for four alternating pairs of complete `analyze` calls. Speedup divides the v1.14.2 median by the main median. Wins count the faster main runs. [Inputs and method](../README.md).

| Case | Requested | Analyzed | Integrations | v1.14.2 | Main | Speedup | Time saved | Wins |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| Jerusalem cross · oblique | 381 | 88 | 88 | 145.214 | 113.806 | 1.28× | 21.6% | 4/4 |
| Loaded cross · normal | 191 | 26 | 1 | 53.741 | 45.339 | 1.19× | 15.6% | 4/4 |
| Disk · oblique | 101 | 8 | 8 | 9.270 | 4.148 | 2.23× | 55.3% | 4/4 |
| Disk · normal | 101 | 8 | 1 | 2.467 | 2.028 | 1.22× | 17.8% | 4/4 |
| Split ring · oblique | 101 | 14 | 14 | 5.956 | 2.526 | 2.36× | 57.6% | 4/4 |
| Strip · oblique | 101 | 8 | 8 | 5.518 | 4.298 | 1.28× | 22.1% | 4/4 |
| Strip · normal | 101 | 8 | 1 | 5.114 | 4.199 | 1.22× | 17.9% | 4/4 |

## Solver timers

Median cumulative seconds per sweep. Fill includes spatial integration. Factorization runs separately. Timers are rounded in the solver log. Geometry counts refer to one sheet.

| Case | Faces | Unique pairs | Spatial old | Spatial main | Fill old | Fill main | Factor old | Factor main |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| Jerusalem cross · oblique | 3400 | 51364 | 4.677 | 1.512 | 37.632 | 9.460 | 91.362 | 88.348 |
| Loaded cross · normal | 2424 | 3171892 | 3.021 | 1.411 | 15.906 | 8.749 | 17.607 | 17.114 |
| Disk · oblique | 858 | 736164 | 7.135 | 2.127 | 7.691 | 2.551 | 0.290 | 0.319 |
| Disk · normal | 858 | 736164 | 0.613 | 0.287 | 1.045 | 0.626 | 0.260 | 0.261 |
| Split ring · oblique | 510 | 260100 | 4.958 | 1.531 | 5.704 | 2.266 | 0.211 | 0.204 |
| Strip · oblique | 2000 | 15124 | 0.248 | 0.083 | 1.740 | 0.760 | 2.261 | 2.051 |
| Strip · normal | 2000 | 15124 | 0.016 | 0.008 | 1.495 | 0.795 | 2.102 | 1.918 |

## Scattering coefficients

Max Δ is the largest absolute complex difference across all pairs and all 16 coefficients. Repeat Δ measures changes from the corresponding warm-up. The first pair supplies bitwise counts, maxima at frequencies directly solved by both versions and maxima where either magnitude falls below −60 dB. A dash means no terms qualified. [Per-component results](accuracy.csv) include terms below −160 dB, real and imaginary parts and worst frequencies.

| Case | Same knot order | Different in first pair | Max Δ | Solved Δ | Below −60 dB Δ | Repeat Δ |
|:---|:---:|---:|---:|---:|---:|---:|
| Jerusalem cross · oblique | No | 6096 / 6096 | 4.85e-05 | 3.95e-14 | 1.71e-07 | 0 |
| Loaded cross · normal | Yes | 3055 / 3056 | 8.45e-09 | 3.55e-13 | 1.05e-11 | 0 |
| Disk · oblique | Yes | 1525 / 1616 | 1.97e-14 | 1.24e-16 | 8.29e-15 | 0 |
| Disk · normal | Yes | 1472 / 1616 | 1.17e-14 | 2.29e-16 | 2.2e-17 | 0 |
| Split ring · oblique | Yes | 1616 / 1616 | 4.11e-11 | 1.49e-13 | — | 0 |
| Strip · oblique | Yes | 1616 / 1616 | 5.37e-14 | 1.88e-14 | — | 0 |
| Strip · normal | Yes | 1616 / 1616 | 3.91e-14 | 2.29e-14 | 4.87e-15 | 0 |
