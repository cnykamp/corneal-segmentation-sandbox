# Primary public dataset — OSF 75KMU corneal endothelium collection

## Source and publications

**OSF project:** New classification of specular microscopy images of the corneal endothelium in Fuchs dystrophy through artificial intelligence techniques  
Repository: https://osf.io/75kmu/  
DOI: https://doi.org/10.17605/OSF.IO/75KMU

Dataset description:
- Sanchez S, Vallez N, Bueno G, Marrugo AG. Data augmentation via warping transforms for modeling natural variability in the corneal endothelium enhances semi-supervised segmentation. PLoS ONE. 2024;19(11):e0311849. DOI: 10.1371/journal.pone.0311849.
- Sierra JS, Pineda J, Rueda D, et al. Corneal endothelium assessment in specular microscopy images with Fuchs' dystrophy via deep regression of signed distance maps. Biomedical Optics Express. 2022;14(1):335–351. DOI: 10.1364/BOE.477495.

## Literature-reported contents

The papers describe 90 in-vivo specular microscopy images from 66 patients, including 42 healthy-cornea images and 48 dystrophic-cornea images. The images are 640 × 480 two-channel TIFFs acquired using a Topcon SP-3000P microscope. The 2024 paper reports 271 expert-labelled 96 × 96 patches and 1,719 unlabelled patches. The dataset is split by patient, with 57 training, 10 validation, and 23 test images reported in the related 2022 work.

The related acquisition paper reports a 0.25 × 0.5 mm image field. This offers a route to physical density calibration, but field geometry, pixel calibration, and the actual segmented ROI must be confirmed for each downloaded file before converting counts into cells/mm².

## Why this is the primary source

This collection has stronger scientific provenance than a standalone image repository: it is tied to peer-reviewed work, includes healthy and dystrophic corneas, reports patient-level separation, and provides expert-labelled patches that can be used to audit segmentation quality. The full two-channel TIFFs contain the endothelial image and an initial CellCount segmentation. That initial segmentation is not ground truth: the related paper reports errors, including guttae being misclassified as cells. Expert-labelled patches and curated masks must therefore be used for quality control.

## What it can support

- Constructing real cell-centroid and neighborhood graphs from in-vivo endothelial microscopy.
- Comparing graph topology and morphometry across healthy and dystrophic image groups.
- Estimating image-level cell density and cell-area descriptors after verifying physical calibration and ROI.
- Auditing initial CellCount segmentation against expert-labelled patches.
- Testing CTMC sensitivity across real, irregular graph geometries.

## What it cannot establish by itself

- It is not a longitudinal follow-up dataset of individual cell-loss events.
- Cross-sectional healthy/dystrophic labels do not identify the CTMC interaction coefficient β.
- It does not establish a patient-specific time-to-failure distribution.
- The 271 expert-labelled patches are not equivalent to 271 fully annotated 640 × 480 images.
- Initial CellCount segmentation can contain errors, particularly in regions with guttae.

The OSF project is publicly accessible and the papers describe the data as anonymized; a related paper states that the underlying data are available without restriction. The OSF project-specific license metadata was not independently verified in this run. Attribute the source and retain citations; do not redistribute raw files until OSF license terms are confirmed.

## Reproducible acquisition and inspection

Inventory OSF storage without downloading:

    python scripts/download_osf_dataset.py --inventory-only

Download after reviewing the inventory:

    python scripts/download_osf_dataset.py --download --max-total-gb 5

Inspect TIFF channels/pages:

    python scripts/inspect_osf_tiffs.py

The inspector does not assume channel order or treat the initial CellCount segmentation as ground truth. Finalize graph extraction only after the TIFF structure and expert-patch layout have been inspected.

## Secondary source

A separate GitHub repository, svdeepak99/U-Net_Segmentation-Cornea_Cells, contains 160 TIFF images and 160 paired semantic masks. It is retained as a secondary pipeline smoke-test source, not as the primary scientific cohort, because its patient/acquisition provenance and data-specific license scope are less clearly documented.