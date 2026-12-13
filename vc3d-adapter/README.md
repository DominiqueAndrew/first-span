# Optional VC3D integration for first-span tracing

This companion adds an opt-in mode to **Copy Surface → In / Out**. It connects the first-span estimator to the surface store, mask, refinement solver and desktop controls. For a coarse trial, choose the original surface, use its binary prediction as the target, select a new output tag and check **First-span tracing (experimental)**. Repeat from the original with the box cleared and a second tag. Inspect both against the same raw CT.

[Build and use](review/GUIDE.md) · [Measurements and failures](RESULTS.md) · [Study protocol](review/BLIND.md) · [Data credit](DATA.md)

## Recreate the visual comparison locally

The figures and CT are deliberately omitted. Use locally authorized copies of the three NRRDs for Scroll 1 block `10192_03024_05072` in [the source manifest](review/sources.json). Set `SEMANTIC_NRRD`, `INSTANCE_NRRD` and `CT_NRRD` to those paths. Build the tools as described in the guide and set the executable paths. Set `FIRST_SPAN_ATLAS` to `first_span_atlas`. Run from the review folder.

```sh
for pitch in 4 20; do
  python3 compare.py predict --semantic "$SEMANTIC_NRRD" --dest "trial-$pitch" \
    --release "$RELEASE_GROW" --candidate "$PATCHED_GROW" --normals "$RELEASE_NORMALS" \
    --fixture "$FIRST_SPAN_FIXTURE" --pitch "$pitch" || exit 1
  python3 compare.py grade --instance "$INSTANCE_NRRD" --dest "trial-$pitch" \
    --through "$FIRST_SPAN_THROUGH" || exit 1
done
python3 view.py --coarse trial-20 --fine trial-4 --atlas "$FIRST_SPAN_ATLAS" \
  --semantic "$SEMANTIC_NRRD" --instance "$INSTANCE_NRRD" --intensity "$CT_NRRD" \
  --out local-comparison.html
```

Keep the generated page private. It embeds CT, labels and meshes and works offline. Open it locally and select **20 voxels → In → Y 143**. Trace the bend of the next layer and move across neighboring slices. Switch to X and inspect flattened fibers. Compare **4 voxels → Out** at the same location for a failure mode. The figures use the application's saved meshes. To evaluate the independent projector, use its CLI with `trial-20/g0_step20` as the input surface and the same semantic mask.

Run `python3 review/check_results.py` from the package root to verify the archive contents and recompute the original study criteria without the source volumes.

## Distribution

This is a source patch against [Volume Cartographer at f182f60](https://github.com/ScrollPrize/villa/tree/f182f60bde294c50583515b7a1e97e44386af848/volume-cartographer). It is distributed under GPL-3.0-or-later. See [change notice](CHANGES.md), [COPYING](COPYING) and [upstream notices](NOTICE.vc3d). Keep the change notice and the accompanying licenses with the applied source. The shared estimator and its focused test also carry their [independent MIT grant](LICENSE.first-span). No GPL permissions are removed. This distribution does not include binaries.
