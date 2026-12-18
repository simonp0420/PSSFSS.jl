# Parallel assembly of the impedance and admittance matrices

PSSFSS assigns each source triangle to a color group once, during RWG
setup. A fill processes the groups in sequence and the sources in each
group in parallel. This lets each task accumulate a complete face-pair
contribution directly into the matrix without locking. The same algorithm
serves electric currents (`fillz`) and magnetic currents (`filly`).

The [theory document](../../docs/TheoryDocs/theorydoc.pdf), Chapter 7,
derives the update and illustrates a periodic strip. The conflict graph
comes from [Jukić, Hofmann and Adrian, ICEAA 2026](https://doi.org/10.23919/ICEAA69870.2026.11725261).
The choices below account for PSSFSS's periodic RWGs, translated face
pairs, and the cost of storing local interactions.

## What makes the parallel loop safe?

An RWG spans two triangles. Both source triangles add to the column
for that RWG. A parallel loop over arbitrary sources can therefore lose
an update even if each task evaluates a different face pair.

1. [`color_faces`](../../src/RWG.jl) joins the two face indices in each
   column of `bff`. This includes periodic partners whose mesh edges have
   different indices. Sharing a vertex alone creates no conflict.
2. In mesh order, assign each face to the least populated group allowed
   by its earlier neighbors. Break ties by color index. Each triangle has
   at most three RWG edges, so at least one of four groups is available.
   The population rule helps balance the work. Correctness requires only
   that neighbors have distinct colors.
3. [`scatter_interactions!`](../../src/FillZY.jl) keeps the loop over
   **all testing faces** inside the task for a given source face. If two
   concurrent tasks could update the same entry, both sources would support
   its column's RWG. That would make them neighbors of the same color,
   which the construction excludes.
4. The parallel loop joins before the next group starts. The other
   support of an RWG can now add to the same column. Removing that wait,
   running colors concurrently or splitting the testing loop across tasks
   would require a new argument for exclusive access.

The coloring is independent of frequency, phase and material. Rebuild it
when the support map changes. The color count places no limit on the
number of worker threads within a group.

## What can be reused?

There are two separate decisions. First, `setup_rwg` assigns an index
to each ordered pair (testing face, source face). With `fufp=true`,
translated equivalent pairs share an index and their integrals. With
`fufp=false`, every ordered pair gets its own index. Spatial integrals
can also be reused between fills when the phases and smoothing parameter
remain fixed.

Second, each fill decides whether to store the local 3 × 3 interaction
blocks. Rows and columns refer to the edges opposite the three local
vertices. A common translation preserves the block in this ordering.
For Z, a self pair includes any surface impedance contribution.
When adding a block to the global matrix, skip edges with no RWG and
multiply each active entry by the source's signed Floquet factor and the
complex conjugate of the testing factor. These factors and the global
indices belong to the **actual faces**. Copying them from the representative
pair would give incorrect updates at periodic boundaries.

### Why the cutoff is four

Let `r = nface² / nufp`, the mean number of ordered pairs per unique
face pair. With `fufp=true` and **r ≥ 4**, F computes one block for each
unique pair and reads that table during assembly. Otherwise F forms the
block from the pair's integrals and actual vertices as needed. Both paths
visit every physical pair. Neither changes the integration policy.

Each stored block contains nine `ComplexF64` values. The table payload
is **144 × nufp bytes** per fill, in addition to the dense matrix, pair
map and integral arrays. For example, the 3,000-face strip needs only
22,908 stored blocks (3.30 MB) with the search enabled. The 3,215-face
disk has 10,336,225 unique pairs. A full table would cost 1.49 GB for
one use of each block. F avoids that allocation. These decimal sizes
describe the table alone, not peak process memory.

The [Jerusalem-cross sweep](results/jerusalem_sweep.md) compared both
strategies on the same nine meshes for J and M at 1, 8 and 28 threads.
On-demand evaluation won at 1.49× and 1.62× reuse. Precomputation won
at 37.57× and 82.55×. The ordering near 4× depended on thread count and
mesh. At 4.21×, for example, both classes favored precomputation at one
and eight threads and on-demand evaluation at 28. The two classes agreed
in 25 of 27 mesh and thread combinations.

Four is a tuning choice in this mixed region. Its equality to the
maximum number of colors is coincidental. To revisit `MIN_BLOCK_REUSE`,
measure the actual reuse ratio for each mesh. Increasing the requested
triangle count on a Jerusalem cross can move that ratio in either direction.

## How the implementation evolved

The rows link to the measurements and identify a checkout for each
implementation. The two numbers in each timing column are median assembly
times in milliseconds at **one / 28 Julia threads** on the original
2,000-face strip and 714-face M-type Jerusalem cross. The final row uses
a separate matched comparison on larger meshes.

| Revision | What the experiment tested | Strip (ms) | Cross (ms) |
|:---|:---|---:|---:|
| [A](results/basis_function.md) `ad58c052` | Assign matrix entries by basis function. This gives exclusive writes but repeats local calculations. | 860.0 / 96.4 | 91.8 / 14.4 |
| [B](results/face_locking.md) `3b36e2fd` | Traverse unique pairs and protect additions with a shared spinlock. Waiting for the lock overwhelmed the savings at high thread counts. | 1190.4 / 1942.9 | 48.0 / 265.0 |
| [C](results/source_face_locking.md) `8f064b33` | Traverse sources and buffer contributions. Store reusable blocks when the search is enabled. Serial time fell, but the shared lock still limited throughput. | 100.9 / 1829.2 | 30.7 / 206.2 |
| [D](results/colored.md) `9c662cc8` | Color sources and update disjoint columns directly. This removed the lock and retained C's block policy. | 51.725 / 8.810 | 26.250 / 4.846 |
| [E](results/on_demand.md) `45872044` | Form every block on demand to save memory. The highly repetitive strip paid for repeated calculations. | 179.273 / 21.191 | 28.862 / 4.752 |
| [F](results/large_28.md) `01a755a3` | Choose D or E by measured reuse, keeping coloring and integral sharing in both paths. | — | — |

Some early CSVs record the checkout before the solver edits were committed.
The reports describe the source revisions and, where recorded, the Git blob
IDs identify the exact files. The [benchmark instructions](README.md)
explain how to repeat the measurements without overwriting the originals.

## How to interpret and check the result

In the [28-thread A/F comparison](results/large_28.md), F finished
assembly first in all 96 pairs. It finished the full fill first in 47 of
48 pairs with fresh spatial integrals and all 48 with cached spatial
integrals. Where every pair was unique, spatial integration took 95–97%
of F's fresh fill time. A large gain in assembly can therefore translate
into a small gain in the first full fill. These measurements exclude
the unique-pair search and linear solve. They do not predict total
analysis time on another machine.

For a change to this code, check the following before comparing timings.

- Verify that every face occurs once and the two faces of each RWG are
  assigned different colors, including periodic partners. See
  [the coloring checks](run_benchmarks.jl).
- Exercise Z and Y with nonzero phase, both settings of `fufp`, and reuse
  below, at and above the cutoff. [The fill tests](../../test/FillZY_test.jl)
  also compare repeated fills and a serial face ordering.
- Compare whole matrices against a reference. Different accumulation
  orders can change the last few bits. The [large-mesh driver](compare_large.jl)
  requires relative Frobenius error below 1e-12, alternates A and F,
  and discards pairs affected by compilation.
