# End-to-end release comparison

[Timing and numerical results](results/comparison.md) · [Per-component errors](results/accuracy.csv)

Main completed all 28 paired sweeps faster. The largest reductions in median end-to-end time were 57.6% on the oblique split ring and 55.3% on the oblique disk. The 191-point loaded-cross sweep fell from 53.74 to 45.34 s. Its cumulative matrix fill time fell from 15.91 to 8.75 s, while factorization alone still took 17.11 s. The normal-incidence filter reused the first spatial integration across both sheets and all 26 analyzed frequencies.

For the original six cases, both versions selected the same frequencies in the same order. For those six, the largest absolute difference across complex scattering coefficients was 3.55 × 10⁻¹³ at solved frequencies and 8.45 × 10⁻⁹ including interpolated points. Both maxima occurred in the filter. Each version reproduced its own warm-up outputs with zero measured difference.

Compare v1.14.2 (a137f3a7) against main (99555b7f) after both graph coloring and spatial optimization. Both Project.toml files still say 1.14.2. The driver exports each revision's source into its own temporary project, copies the same root manifest and runs two persistent Julia processes sequentially. Tests used Julia 1.13.4 on Windows, Raptor Lake, 28 Julia threads and 8 OpenBLAS threads.

[Loaded cross example](https://simonp0420.github.io/PSSFSS.jl/stable/examples/#Loaded-Cross-Band-Pass-Filter) · [Unit cell](results/unit_cell.png) · [Filter data](results/filter_gsm.csv)

![Reflection](results/reflection.png)

![Transmission](results/transmission.png)

The same slot sheet appears twice. Both versions generated 2,424 faces. The dashed curve uses the [existing HFSS data](../../docs/src/assets/hfss_loadedcross_bpf_full.csv). The plots retain the example's axis limits. Every fifth old-version point is marked. All frequencies enter the checks.

| Timing data | GHz | θ, ϕ in degrees |
|---|---|---|
| [Jerusalem cross](results/jerusalem.csv) | 1–20 by 0.05 | 45, 1 |
| [Filter](results/filter.csv) | 1–20 by 0.1 | 0, 0 |
| [Disk](results/disk_xy.csv), [normal](results/disk_normal.csv) | 4–6 by 0.02 | 45, 30 and 0, 0 |
| [Split ring](results/rings_xy.csv) | 4–6 by 0.02 | 30, 65 |
| [Strip](results/strip_xy.csv), [normal](results/strip_normal.csv) | 0.4–0.6 by 0.002 | 45, 30 and 0, 0 |

### Oversized Jerusalem cross

The full sweep took 145.214 s on v1.14.2 and 113.806 s on main (21.6% less time). Cumulative fill time fell from 37.632 to 9.460 s. Factorization still took 88.348 s on main. Both versions selected 88 frequencies, 86 in common, and returned ?9.75234 dB TM transmission at 20 GHz, matching Table 1 to its displayed precision.

The largest complex difference at common solved points was 3.95 ? 10???. Across all outputs it was 4.85 ? 10?? at 5.55 GHz. The maximum difference in co-polar TM transmission was 0.000466 dB at 6.10 GHz. The [direct check](check_jerusalem.jl) disables interpolation at both frequencies and writes [separate results](results/jerusalem_direct.csv). The largest direct difference was 2.34 ? 10???, consistent with the larger sweep differences arising from interpolation. These runs do not enter the timings.

The Jerusalem cross uses Listing 1 of Simon, ACES Journal, February 2024, p. 145. The [geometry fixture](../graph_coloring/test_cases.jl) uses the same magnetic slot, 2.5 cm period and lossy 0.02 cm substrate. Only the requested `ntri=3400` fast sweep is included. To repeat it alone, append `jerusalem` to the comparison command. [Scattering data](results/jerusalem_gsm.csv) include the paper's co-polar TM transmission in `s21tm_dB`. The paper's Table 1 timings are from a different environment.

## Method

The [worker](worker.jl) checks mesh identity and starts each sweep with a fresh stack. Warm up both versions, alternate the order for four pairs and discard pairs with compilation. Time the complete interpolated analyze call including RWG setup, fills, solves and interpolation. Exclude mesh creation, copying, worker communication, verification and plotting. Logging stays in memory and result files are disabled. GC stays enabled.

Each timing CSV includes the frequencies actually solved. The first accepted pair's complete scattering matrices are in the corresponding *_gsm.csv. For example, s21_12_re is the real part of row 1, column 2 of S21. Graph coloring changes summation order. Differences between revisions do not measure absolute accuracy.

Run from the repository root with both commits available and instantiated root and docs environments. Use a fresh output directory.

```powershell
$d = "benchmark/release_1_15"
$r = "$d/repeat"
julia --startup-file=no --project=. "$d/compare.jl" $r
julia --startup-file=no --project=. "$d/check_jerusalem.jl" $r
julia --startup-file=no --project=. "$d/summarize.jl" $r
julia --startup-file=no --project=docs "$d/plot.jl" $r
```
