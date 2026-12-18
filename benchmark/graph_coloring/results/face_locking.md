# Unique face pairs with a shared spinlock

2026-12-16 · Intel Core i7-14700 · Windows · Julia 1.13.4 · 5 samples per configuration

The CSV commit field records the starting revision `ad58c052531635c2edf38d0aa194993c8d26787a`.
The only solver change was the working copy of `src/FillZY.jl` with Git blob
`4d71c889ed2ecdf9c867bf706cca840dd307c719`. The assembly loop follows
`4eedfc04`, with spectral integration kept separate for the [benchmark protocol](../README.md).

## Assembly time relative to the basis-function loop

Each entry divides the locking median by the [basis-function median](basis_function.md)
at the same thread count. **Lower is better.** A value of 2× means the
locking implementation took twice as long.

| Case | 1 | 2 | 4 | 8 | 14 | 20 | 28 |
|:---|---:|---:|---:|---:|---:|---:|---:|
| `strip_30` | 1.38× | 1.60× | 2.56× | 3.79× | 8.10× | 14.00× | 21.50× |
| `strip_60` | 1.32× | 1.50× | 2.18× | 4.29× | 8.76× | 14.82× | 21.09× |
| `strip_100` | 1.38× | 1.89× | 2.20× | 4.58× | 8.15× | 13.79× | 20.15× |
| `strip_100_oblique` | 1.40× | 1.87× | 2.13× | 4.48× | 8.64× | 14.17× | 19.96× |
| `absorber_disk` | 1.37× | 1.35× | 1.35× | 3.53× | 6.67× | 10.79× | 14.53× |
| `jerusalem` | 0.52× | 0.64× | 2.06× | 5.31× | 11.44× | 16.39× | 18.40× |
| `split_ring` | 0.81× | 1.02× | 2.98× | 7.94× | 17.34× | 24.02× | 27.82× |

Among the thread counts tested, assembly was fastest at four threads for Z
and two for Y with locking. All seven cases took longer at 28 threads than
at one. For the large strip, four million face pairs share a single lock.
The measurements include the cost of the changed traversal and buffering
as well as synchronization. They do not isolate the time spent waiting for the lock.

## Numerical agreement

Before changing the solver, we saved all seven basis-function matrices.
At one and eight threads every complex entry passed Julia's `isapprox`
with `rtol=1e-10` and `atol=1e-10`. The largest relative Frobenius error
was 1.47 × 10⁻¹⁶. These comparisons ran separately from the timing trials.

## Median assembly time (ms)

| Case | RWGs | 1 | 2 | 4 | 8 | 14 | 20 | 28 |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| `strip_30` | 267 | 9.1 | 5.6 | 4.6 | 5.3 | 8.1 | 11.2 | 12.9 |
| `strip_60` | 1074 | 146.3 | 98.7 | 76.5 | 92.7 | 145.4 | 192.6 | 244.6 |
| `strip_100` | 2990 | 1190.4 | 833.3 | 585.9 | 754.0 | 1076.0 | 1607.7 | 1942.9 |
| `strip_100_oblique` | 2990 | 1194.1 | 844.2 | 563.6 | 789.9 | 1134.8 | 1630.5 | 1987.6 |
| `absorber_disk` | 1248 | 245.6 | 126.3 | 78.3 | 137.3 | 212.8 | 319.3 | 374.8 |
| `jerusalem` | 961 | 48.0 | 31.4 | 58.6 | 102.4 | 172.7 | 237.7 | 265.0 |
| `split_ring` | 508 | 23.9 | 16.4 | 27.1 | 51.6 | 86.7 | 122.5 | 139.1 |

## Assembly speedup

Speedup divides the one-thread locking median by the locking median in
each column. Higher is better.

| Case | RWGs | 1 | 2 | 4 | 8 | 14 | 20 | 28 |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| `strip_30` | 267 | 1.00× | 1.62× | 1.98× | 1.72× | 1.12× | 0.81× | 0.71× |
| `strip_60` | 1074 | 1.00× | 1.48× | 1.91× | 1.58× | 1.01× | 0.76× | 0.60× |
| `strip_100` | 2990 | 1.00× | 1.43× | 2.03× | 1.58× | 1.11× | 0.74× | 0.61× |
| `strip_100_oblique` | 2990 | 1.00× | 1.41× | 2.12× | 1.51× | 1.05× | 0.73× | 0.60× |
| `absorber_disk` | 1248 | 1.00× | 1.94× | 3.14× | 1.79× | 1.15× | 0.77× | 0.66× |
| `jerusalem` | 961 | 1.00× | 1.53× | 0.82× | 0.47× | 0.28× | 0.20× | 0.18× |
| `split_ring` | 508 | 1.00× | 1.46× | 0.88× | 0.46× | 0.28× | 0.20× | 0.17× |

## Median full fill time (ms)

| Case | RWGs | 1 | 2 | 4 | 8 | 14 | 20 | 28 |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| `strip_30` | 267 | 95.2 | 81.1 | 65.4 | 63.4 | 66.9 | 71.5 | 74.2 |
| `strip_60` | 1074 | 272.3 | 202.9 | 154.3 | 162.7 | 218.4 | 269.7 | 335.3 |
| `strip_100` | 2990 | 1420.2 | 996.6 | 693.3 | 843.6 | 1161.6 | 1697.9 | 2027.2 |
| `strip_100_oblique` | 2990 | 1513.6 | 1047.9 | 703.2 | 889.8 | 1230.4 | 1721.1 | 2072.3 |
| `absorber_disk` | 1248 | 4740.6 | 2301.8 | 1358.6 | 963.6 | 964.8 | 982.5 | 1009.3 |
| `jerusalem` | 961 | 3058.1 | 1448.4 | 945.6 | 674.8 | 696.7 | 709.8 | 698.7 |
| `split_ring` | 508 | 1596.1 | 856.7 | 508.9 | 367.3 | 378.5 | 381.8 | 380.2 |

