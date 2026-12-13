# First-span Copy Neighbor for VC3D

A copy can return to the starting sheet where the papyrus splits, or skip a sheet where the surface mask has a gap. This experimental setting uses the first observed band of material after leaving the source and checks nearby rays before fitting the copy. It is off by default.

## Use it in VC3D

1. Install the application and matching `vc_grow_seg_from_seed` together. Open a writable project containing a stored source surface, a binary surface prediction and the matching CT. Use the prediction as the tracing volume. The raw scan is for inspection.
2. Right-click the stored surface. Choose **Copy Surface → Out** or **Copy Surface → In**. These directions depend on the orientation of the source.
3. In **Copy Neighbor**, select the binary target volume, choose an output tag and check **First-span tracing (experimental)**. Leave the other controls unchanged for the first comparison. The separate spike filter is disabled in this mode.
4. For local refinement, use normal grids matching the mask and the source spacing. A small or sparse copy can have no eligible optimization centers. Check the solver log for the number of solves.
5. Select the new surface. Compare the original and copy over the same CT. Move through at least two perpendicular sections. Follow visible fibers along the flattened surface, especially at folds, splits and touching layers. Reject a return to the source, a jump or an unsupported bridge. Keep the source.
6. To compare with ordinary copying, pick the original surface again, clear the checkbox and use a distinct output tag. If no usable surface is found, the experimental command can decline to save a copy. Inspect the source position, direction and volume before retrying.

The [local comparison instructions](../README.md) describe how to generate the visual evidence using your own copies of the public inputs.

## Command line

Use an existing source tifxyz folder, a binary Zarr volume on the same grid, and a new output directory. This example runs just the first pass. The example file declares an outward search of up to 200 voxels, four voxels of clearance and auto-resize.

```sh
mkdir neighbor-output
vc_grow_seg_from_seed --volume "$MASK" --resume "$SOURCE" \
  --params first-pass.json --target-dir neighbor-output --rng-seed 12182026
```

Use `neighbor_dir` equal to `in` for the other direction. Omit `neighbor_first_span` or set it to `false` in an otherwise identical run for the ordinary algorithm. The paired benchmark uses the additional local refinement pass as specified in `test-grown-4.json` and `test-grown-20.json`. Its `release` arm is the unchanged published program. The `off` and `on` arms run the same patched executable.

The output uses the existing tifxyz format or project object store. The optional `vc_neighbor_projection` metadata describes the first pass **before** resizing and refinement. Rays include extra between-vertex samples. Span, fill and empty counts are diagnostics. They do not measure correctness.

## What changes

The search checks for source material within one voxel along the normal. After clearing the source it uses the first returning foreground interval. Neighboring estimates help distinguish a genuine short gap from a split in the source. Six updates smooth the three-dimensional displacement while retaining local depth evidence. On a coarse grid the method takes extra measurements and fits them back to the source spacing. A local vote can leave holes where those measurements disagree. Optional resizing compares corresponding areas in 3D. During local refinement a soft constraint pulls toward the first-pass estimate, with more freedom along the sheet.

The approach assumes a binary mask in voxel coordinates. It can miss a closely touching layer, accept a false bridge, follow a segmentation error, or lose usable surface at a boundary. Filled coordinates come from neighboring estimates. No output proves physical sheet identity or legible writing.

## Build from source

Start with a clean [vILLA checkout at f182f60](https://github.com/ScrollPrize/villa/tree/f182f60bde294c50583515b7a1e97e44386af848) with its [native dependencies](https://github.com/ScrollPrize/villa/blob/f182f60bde294c50583515b7a1e97e44386af848/volume-cartographer/README.md). Keep the released tools separate. Run from the monorepo root with `KIT` set to the absolute path of this extracted package.

```sh
git apply --check "$KIT/neighbor-first-span.patch"
git apply "$KIT/neighbor-first-span.patch"
cmake -S volume-cartographer -B build-first-span -DVC_TESTING=ON -DVC_BUILD_APPS=ON \
  -DCMAKE_PROJECT_INCLUDE="$KIT/review/EnableReview.cmake"
cmake --build build-first-span --target VC3D vc_grow_seg_from_seed \
  test_neighbor_first_span test_neighbor_copy_dialog test_grow_seg_store_mode \
  first_span_fixture first_span_through first_span_atlas
ctest --test-dir build-first-span --output-on-failure \
  -R '^(test_neighbor_first_span|neighbor_copy_dialog|test_grow_seg_store_mode)$'
```

The CMake include adds three optional review targets. Omit it and those targets for the application alone. The Mac validation used the upstream release libraries, a local Qt application build and the modified command linked to the rebuilt GrowPatch translation unit. A complete dependency build on another machine remains to be verified.

## Reproduce a paired example

Python 3.10 or later suffices for the driver. Work in the package’s `review` folder. The public [data notes](https://dl.ash2txt.org/full-scrolls/Scroll1/PHercParis4.volpkg/volumetric-instance-labels/README.txt) explain how the labels were harmonized. File URLs and SHA-256 hashes appear in `sources.json`. The default case is the first remote test block selected before scoring. Keep source NRRDs separate from the package.

```sh
python3 compare.py predict --semantic "$SEMANTIC_NRRD" --dest trial-4 \
  --release "$RELEASE_GROW" --candidate "$PATCHED_GROW" \
  --normals "$RELEASE_NORMALS" --fixture "$FIRST_SPAN_FIXTURE" --pitch 4
python3 compare.py grade --instance "$INSTANCE_NRRD" --dest trial-4 \
  --through "$FIRST_SPAN_THROUGH"
```

`RELEASE_NORMALS` points to `vc_gen_normalgrids`. The review helpers are `first_span_fixture` and `first_span_through`. The driver verifies the semantic file, creates both encodings, builds normal grids, grows the recorded source with the released executable, runs all three primary arms in both directions and hashes the coordinates. Only the second command needs reference labels. Use `--pitch 20` with a different destination for the coarse comparison. The optional `--block` argument selects another recorded location. The driver repeats the main comparison, without the additional ablations. Numerical solver results can vary between runs even with one thread and the same seed.
