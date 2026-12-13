# First-span tracing for coarse papyrus meshes

Copy a tifxyz surface toward the next layer in a binary mask. The tool looks for an exit from the starting sheet and measures the first band of material beyond it. It takes extra samples between coarse vertices, checks local agreement and fits the copy back to the original grid before resizing. It can leave holes or decline to return a surface. Inspect each result against the raw CT.

The **standalone projector** uses C++17, OpenCV 4.5 or later in the 4.x series (core and imgcodecs with TIFF support), CMake and Python 3.10+ with its standard library. It works without Volume Cartographer. A separate optional VC3D patch adds controls, object storage and local refinement to that application.

## Build and run

From this folder on macOS or Linux with the OpenCV development package installed, run

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --target first_span
python3 smoke.py
python3 first_span.py source-tifxyz semantic-mask.nrrd in new-inward-copy
python3 first_span.py source-tifxyz semantic-mask.nrrd out new-outward-copy
```

Use `--binary PATH` with the last two commands for a different executable location. The smoke check uses two flat neighbors around a known source, both mask encodings, a blank and an attempted overwrite. It checks the file and tracing conventions. Optional geometry unit tests are in `test_neighbor_first_span.cpp` and use doctest.

* Use one connected, local, isotropic mesh with float32 `x.tif`, `y.tif`, `z.tif`, optional uint8 `mask.tif`, and `meta.json` with matching positive scale entries. The intended pitch is 20 voxels per vertex interval (scale 0.05). The wrapper requires coarse pitches of approximately 15 voxels or more. Only pitch 20 was evaluated here.
* The mask must be an attached raw or gzip uint8 NRRD with X fastest, then Y, then Z. Use 0 for air and 1 or 255 for paper. The input grid must already use the mask's local voxel coordinates. No affine, world origin, nonuniform voxel spacing or component transforms are applied. Input size is capped at 256 MiB decoded and the working grid at four million vertices. Use trusted files.
* The outward normal follows increasing column crossed with increasing row. In reverses it. The search starts with four voxels of clearance and ends at 200 voxels. A negative coordinate in the input TIFFs indicates a missing point. Missing output vertices use three −1 values. An exit code of 2 means there was insufficient support for a surface. Code 1 signals an error. Give each attempt a new destination.
* Open the result as tifxyz alongside the source and raw CT. Compare two perpendicular sections and follow individual fibers across the flattened copy. Watch for gaps, returns to the starting layer and crossings to a more distant sheet.

## Scroll 1 results

We replayed 21 Scroll 1 locations in both directions from stored 20-voxel source grids. Six blocks had no eligible cells. Combining the two directions within each of the remaining 15 blocks and giving each block equal weight yielded these results.

| Measure | Original VC3D | Standalone first-span |
|---|---:|---:|
| Correct area | 16.39% | 51.78% |
| Largest connected correct area | 11.57% | 41.13% |
| Wrong-sheet probes | 5.32% | 2.48% |
| Missed probes | 6.07% | 30.27% |

Correct area improved in 14 of 15 blocks. Each eligible source quad had to pass four checks against the first reference layer. Misses earn zero area. In 13 of 42 directions the projector declined to save a copy. Among probes where both methods produced one forward crossing, wrong hits increased from 2.73% to 3.53%. Use the method selectively. The optional VC3D fine-grid test also increased wrong hits, so this tool targets coarse sources.

This is a compatibility replay on previously scored data. All 42 directional grading records had the same probe classifications as the integrated option. Against its projection before local refinement, 28 saved XYZ grids matched numerically, one differed by at most 0.000016 voxel per coordinate, and 13 refusals agreed. The desktop pipeline can pad the saved grid. The coarse trials made zero local optimization solves. These results do not establish accuracy on other manuscripts or readable text. The masks also informed label preparation.

[Block measurements](blocks.csv) include the earlier integrated option in the `on` columns. [Input identifiers, hashes and seeds](sources.json) describe the earlier trial. On Scroll 1 block `10192_03024_05072`, use the semantic object and the original source grown from local XYZ (116, 140, 113). A compatible local source can also be produced with the optional evaluation kit. The reference IDs are used for evaluation only. The standalone command needs neither them nor raw CT.

## Rights

Original standalone software and accompanying documentation are offered under the [MIT License](LICENSE). The implementation follows the grid conventions of [vILLA's vc_reader](https://github.com/ScrollPrize/villa/tree/f182f60bde294c50583515b7a1e97e44386af848/vc_reader). Its [MIT notice](LICENSE.villa) is retained. [OpenCV](https://opencv.org/license/) and optional [doctest](https://github.com/doctest/doctest) are external dependencies. No dependency binaries, VC3D source, scans, labels or surfaces are distributed here. The optional application patch has its own terms.

[Data credit and reuse](DATA.md)
