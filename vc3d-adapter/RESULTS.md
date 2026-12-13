# Where first-span tracing helps and where it fails

On source meshes spaced 20 voxels apart, first-span tracing gave a larger continuous region to inspect. It left gaps where the released tool returned a surface. **It did not establish safer crossings at every location.** On fine meshes the wrong-sheet rate increased. Use the experimental mode selectively, with a CT review.

## Main comparison

The released tracer grew sources at 21 previously unused locations in Scroll 1. We copied each in both directions. Each block contributed equally after combining directions within that block. A correct cell requires all four probes to intersect the intended sheet once, with correct orientation, near the first reference run. Area is weighted by the source triangles. Wrong and missed crossings use individual probes. The last column counts directions where the method declined to save a copy, including those with no scorable source cells. Where eligible cells existed, a refusal earned zero coverage.

| Pitch | Method | Correct area | Largest connected | Exact hit | Wrong | Miss | Refusals / 42 |
|---|---|---:|---:|---:|---:|---:|---:|
| 20 | Release | 16.39% | 11.57% | 28.76% | 5.32% | 6.07% | 0 |
| 20 | Local off | 16.39% | 11.57% | 28.76% | 5.32% | 6.07% | 0 |
| 20 | First-span | **51.78%** | **41.13%** | **60.37%** | 2.48% | 30.27% | 13 |
| 4 | Release | 39.26% | 25.63% | 40.32% | 13.35% | 16.46% | 0 |
| 4 | Local off | 39.38% | 25.62% | 40.36% | 13.38% | 16.49% | 0 |
| 4 | First-span | 50.49% | 38.81% | 54.95% | **17.35%** | 12.34% | 2 |

* **20 voxels, passed the predeclared study criterion.** Area improved in 14 of 15 scorable blocks. The paired change was +35.39 percentage points against both controls. The middle 95% of 10,000 whole-block resamples was +19.97 to +46.09 points. Wrong crossings changed by −2.84 points, with a range of −6.96 to +0.32. The improvement in area also held with the alternate triangulation, 16.21% to 52.80%.
* **4 voxels, failed the criterion.** Area improved in 17 of 20 blocks, +11.23 points against release (+2.98 to +18.64) and +11.11 against off (+2.88 to +18.50). Wrong crossings increased by 3.99 points against release (−0.46 to +9.01) and 3.97 against off. The alternate triangulation yielded 39.24% versus 50.39%.

These ranges describe variation among locations on one scroll. They do not establish transfer to another manuscript.

## Holes and wrong sheets

At 20-voxel pitch, wrong hits among each method’s own single forward crossings went from 5.57% to 3.37%. Restricting both methods to **the same 1,389 crossings** across 14 blocks changed the conclusion. Correct hits rose from 36.50% to 89.66%, but wrong hits rose from 2.73% to 3.53%. Other outcomes include unlabeled air and ambiguous labels. The candidate lost 104 previously correct hits and 19 wrong ones where it ceased to make a single forward crossing. It added 31 correct hits and no wrong ones on newly covered probes. The all-probe error reduction partly reflects abstention.

At 4-voxel pitch the common set contained 39,723 probes. Wrong hits rose from 16.71% to 20.62%. Returns to the source increased from 9.53% to 14.17% across all eligible probes. Short-gap hit rate fell from 60.03% to 56.13%. Treat the fine-grid mode as experimental.

**Worst cases.** On coarse block `02000_02000_02000` the method lost 50.00 area points on just eight probes. Its largest increase in wrong hits was +6.67 points on `10192_04048_02512` with 60 probes. At pitch 4, `10448_02512_02512` lost 42.95 area points and gained 39.29 wrong-hit points on 28 probes. Small denominators matter. Keeping only blocks with at least 100 eligible probes gave 22.57% → 67.18% correct area at pitch 20 across seven blocks, and 38.32% → 52.40% at pitch 4 across nineteen.

## Additional comparisons

| Condition | Correct area | Wrong probes | Missed probes |
|---|---:|---:|---:|
| 20, release with half-amplitude threshold | 19.18% | 6.02% | 5.29% |
| 20, release on an equally dense measurement grid without refinement | 32.12% | 10.76% | 0.69% |
| 20, release saving a finer grid with refinement | 27.93% | 10.43% | 1.23% |
| 20, first-span saving a finer grid with refinement | **61.76%** | **11.97%** | 1.05% |
| 4, first-span before refinement | 51.47% | 18.91% | 12.01% |
| 4, first-span with original solver | 46.67% | 17.61% | 11.92% |

The denser copy gained area at substantial error cost. On the standard coarse sources the request for refinement produced **zero local solves in every primary arm**. The evidence there concerns the projection and mesh construction. At pitch 4, solves ran in 41 of 42 release commands and 32 of 42 candidate commands. Median wall times in seconds were 0.082 release and 0.085 candidate at pitch 20, and 1.647 and 1.206 at pitch 4. Different builds and refusal rates limit speed comparisons. Off and release coordinate TIFFs matched exactly in 42 of 42 coarse commands and 3 of 42 fine commands. Fine-grid optimization also varied during repeat development checks.

On the separate connected-patch sources, coarse area changed from 9.33% to 39.20% with wrong probes at 3.64% and 2.79%. Fine area changed from 29.92% to 50.27%, with wrong probes at 6.00% and 7.27%. These patches reuse the same paper.

### Binary encoding check

With a 52-voxel search, no resizing and no optimization, we changed only foreground amplitude from 1 to 255. First-span tracing produced identical x, y and z TIFF hashes in all 452 saved pairs, plus 10 matching refusals. The released tool matched in 0 of 462 pairs. Across the combined connected-patch inventory its block-averaged vertex hit rate fell from 57.05% to 47.82%. The candidate stayed at 76.86%. At pitch 20 the physical area measure stayed at 43.48%, versus 19.25% and 14.30% for the release. This is an encoding check on the tested inputs, with no guarantee of identical results under optimization.

### Directions and distance from earlier blocks

| Subset | Pitch 20 release → first-span | Pitch 4 release → first-span |
|---|---:|---:|
| In | 20.74 → 51.34% | 35.77 → 54.12% |
| Out | 12.46 → 48.53% | 36.74 → 40.78% |
| Origin below 5000 | 21.03 → 44.14% | 41.32 → 56.45% |
| Origin at least 5000 | 13.30 → 56.88% | 38.15 → 47.28% |
| Remote 10192_03024_05072 | 27.88 → 70.58% | 22.23 → 48.74% |
| Remote 01744_02768_04048 | No eligible area | 38.53 → 50.44% |
| Remote 10192_04048_03024 | 0 → 50.00% | 19.00 → 40.08% |

## Audit trail

The [protocol](review/BLIND.md) was fixed before acquiring test masks. A SHA-256 [source and prediction record](review/sources.json) binds the exact inputs, programs and prediction manifests. All six sets were sealed before requesting test IDs or the CT example. Mask harmonization links the inputs and reference. The result measures agreement with that reference. It cannot certify an entire winding or establish readable text.

Coarse source cells progressed from 4,488 nondegenerate input cells to 1,846 interior cells, 574 with source IDs at all probes, 454 with paired IDs, and 441 eligible cells with a consistent ordered ID pair. Fine counts were 35,322 → 34,046 → 14,240 → 12,416 → 11,892. That leaves 1,764 and 47,568 eligible probes respectively. The coarse candidate passed all four probes on 281 cells versus 88 for release. The fine counts were 7,057 versus 5,205. These pooled counts are for auditing. Reported area means weight blocks equally.

See [coarse](measurements/test-grown-20.json) and [fine](measurements/test-grown-4.json) breakdowns for per-block denominators, direction, opposite and shifted locations, mixed cells, holes, alternate diagonals, short pairs, timing-independent scores and resamples. [Execution](measurements/workload.json) records solve counts, encoding stability and timings. The physical evaluator checks a subset of its accelerated intersections by scanning every triangle. Four geometry cases, eleven store-mode cases and the Qt dialog suite passed locally. The command handler was also exercised through real project storage and the desktop application using a private offscreen Qt profile.
