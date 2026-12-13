# First-span tracing for coarse papyrus meshes

Copy a surface toward the next sheet of papyrus. First-span takes extra measurements between widely spaced vertices, checks whether nearby measurements point to the same layer, and fits the copy back to the original grid before resizing.

| Start here | What's included | License |
|---|---|---|
| [Standalone projector](first-span/README.md) | Read a tifxyz surface and a binary NRRD mask, then write a new tifxyz surface. Includes a smoke test. | [MIT](first-span/LICENSE) |
| [Optional VC3D integration](vc3d-adapter/README.md) | Add an experimental checkbox to Copy Surface. Includes the patch, tests and tools to reproduce the comparison. | [GPL-3.0-or-later](vc3d-adapter/CHANGES.md) |

## What changed on Scroll 1

At 20-voxel spacing, correctly copied area improved in 14 of 15 scorable blocks. Each block has equal weight in these averages.

| Measure | Released VC3D | First-span |
|---|---:|---:|
| Correctly copied area | 16.39% | 51.78% |
| Largest connected correct area | 11.57% | 41.13% |
| Missed probes | 6.07% | 30.27% |

**Check the copy in CT.** First-span left more gaps and declined to save a copy in 13 of 42 directions. Where both methods produced a single forward crossing, wrong-sheet hits rose from 2.73% to 3.53%. The fine-grid experiment at four voxels failed the study criterion. The grading labels and tracing masks share a preparation step. These results concern surface geometry on one scroll.

Read the [measurements and failure cases](vc3d-adapter/RESULTS.md) or [inspect the block table](first-span/blocks.csv). To check the study results without downloading a scan, run `python3 vc3d-adapter/review/check_results.py` from this directory.

To inspect the bend on Scroll 1, [recreate the local comparison](vc3d-adapter/README.md#recreate-the-visual-comparison-locally) and choose **20 voxels → In → Y 143**. Follow the same band through neighboring cuts. Compare **4 voxels → Out → Y 139** for a failure case.

The study uses [EduceLab-Scrolls, Scroll 1 (PHerc. Paris. 4)](first-span/DATA.md), provided by EduceLab / University of Kentucky via the Vesuvius Challenge. The two packages have separate licenses. Scans, labels, meshes and rendered images are excluded.
