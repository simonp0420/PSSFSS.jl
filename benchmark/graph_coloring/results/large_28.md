# Large-mesh comparison of basis-function and colored fills

A (`ad58c052`) and F (`01a755a3`) on 28 threads, Julia 1.13.4, raptorlake. See the [protocol](../README.md#large-mesh-comparison) and [raw timings](large_28.csv).

Times are medians in milliseconds. Speedups divide A by F. Wins count how often F was faster in six alternating pairs. Full fill includes assembly. Mesh setup and the unique-pair search are excluded.

## Spatial integrals recomputed

| Mesh | Faces | RWGs | fufp | Unique pairs | Class | A assembly | F assembly | Speedup | Wins | A full | F full | Speedup | Wins |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| strip | 3000 | 4488 | true | 22908 | J | 165.35 | 19.60 | 8.436× | 6 | 261.11 | 114.20 | 2.286× | 6 |
| strip | 3000 | 4488 | true | 22908 | M | 179.15 | 20.83 | 8.601× | 6 | 273.59 | 116.35 | 2.351× | 6 |
| strip | 3000 | 4488 | false | 9000000 | J | 309.70 | 60.20 | 5.145× | 6 | 11617.00 | 11468.84 | 1.013× | 6 |
| strip | 3000 | 4488 | false | 9000000 | M | 300.20 | 59.50 | 5.045× | 6 | 11343.78 | 11218.84 | 1.011× | 5 |
| disk | 3215 | 4745 | true | 10336225 | J | 411.40 | 68.64 | 5.994× | 6 | 9492.21 | 9025.82 | 1.052× | 6 |
| disk | 3215 | 4745 | true | 10336225 | M | 401.35 | 72.81 | 5.512× | 6 | 9487.76 | 9107.60 | 1.042× | 6 |
| disk | 3215 | 4745 | false | 10336225 | J | 412.10 | 68.41 | 6.024× | 6 | 9515.28 | 9208.65 | 1.033× | 6 |
| disk | 3215 | 4745 | false | 10336225 | M | 400.20 | 72.28 | 5.537× | 6 | 9464.73 | 9162.16 | 1.033× | 6 |

## Spatial integrals reused

| Mesh | Faces | RWGs | fufp | Unique pairs | Class | A assembly | F assembly | Speedup | Wins | A full | F full | Speedup | Wins |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| strip | 3000 | 4488 | true | 22908 | J | 171.25 | 19.87 | 8.619× | 6 | 245.31 | 93.45 | 2.625× | 6 |
| strip | 3000 | 4488 | true | 22908 | M | 173.65 | 21.07 | 8.243× | 6 | 247.20 | 93.89 | 2.633× | 6 |
| strip | 3000 | 4488 | false | 9000000 | J | 313.50 | 62.50 | 5.016× | 6 | 661.40 | 408.70 | 1.618× | 6 |
| strip | 3000 | 4488 | false | 9000000 | M | 310.15 | 62.04 | 4.999× | 6 | 637.93 | 399.21 | 1.598× | 6 |
| disk | 3215 | 4745 | true | 10336225 | J | 421.40 | 71.04 | 5.932× | 6 | 735.44 | 386.69 | 1.902× | 6 |
| disk | 3215 | 4745 | true | 10336225 | M | 396.65 | 70.78 | 5.604× | 6 | 703.23 | 380.24 | 1.849× | 6 |
| disk | 3215 | 4745 | false | 10336225 | J | 406.55 | 68.54 | 5.931× | 6 | 718.46 | 380.80 | 1.887× | 6 |
| disk | 3215 | 4745 | false | 10336225 | M | 394.60 | 69.61 | 5.668× | 6 | 701.99 | 383.20 | 1.832× | 6 |

Maximum relative Frobenius error against A was 8.13e-17.
