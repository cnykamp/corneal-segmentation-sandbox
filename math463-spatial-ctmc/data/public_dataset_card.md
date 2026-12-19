# Public corneal endothelial morphometry source — OSF 75KMU

## Verified source identity

- OSF project: **Data and Code for Assessing Fuchs' Corneal Endothelial Dystrophy Using Artificial Intelligence-Derived Morphometric Parameters From Specular Microscopy Images**.
- Repository: https://osf.io/75kmu/
- DOI: 10.17605/OSF.IO/75KMU
- Closely corresponding peer-reviewed article: Prada et al., *Cornea* (2024), DOI 10.1097/ICO.0000000000003460.
- The article reports 52 patients/104 eyes recruited and 76 eyes retained after image-quality exclusions. The deposited CSVs contain 41 pseudonymous patient codes and 76 analyzed eyes.

## What was actually available in the OSF node

An API inventory on 12 December 2026 returned 18 files (6,094,304 bytes). The node contains:
- Five AI-derived regional parameter CSVs: central, inferior, nasal, superior, temporal.
- Five corresponding built-in specular-microscope parameter CSVs.
- README and analysis notebooks/exports.

**The current OSF inventory contains no TIFF images, cell-centroid coordinates, or instance-segmentation masks.** The 90-image/66-patient TIFF cohort described in Sierra et al. (2022) is discussed in the related literature, but those image files are not present in the current 75KMU inventory. Consequently, this project cannot reconstruct patient-specific adjacency graphs from the current OSF deposit.

The ten CSV files and README were downloaded locally and SHA-256 checked. The consent-form PDF was not downloaded because it is unnecessary for this analysis. Raw source files are excluded from Git; only code, source hashes, and aggregate results are versioned.

## Deposited CSV structure and version discrepancy

Each AI-derived row is an image-level measurement with the fields:
patient, eye, image, krachmer, ncell, hex, cv, eecd, gar.
The paired microscope file contains #cell, cell_area, cell_density, and conversion_factor.

The deposited CSV row counts are:
| Region | CSV image rows | Published article table | Difference |
|---|---:|---:|---:|
| Central | 308 | 312 | −4 |
| Inferior | 292 | 296 | −4 |
| Nasal | 250 | 253 | −3 |
| Superior | 206 | 210 | −4 |
| Temporal | 296 | 300 | −4 |
| **Total** | **1,352** | **1,371** | **−19** |

The central CSV represents all 76 analyzed eyes. The inferior, nasal, and superior CSVs each represent one fewer eye than the corresponding published table; temporal matches. These differences are preserved and disclosed. No missing image rows or eyes are imputed.

The article's methods define HEX as the percentage of cells with **exactly six neighbours** (hexagonal cells). The OSF README informally describes this as “six or more neighbours”; because that conflicts with the peer-reviewed formula, analyses use the article's exact-six definition and record the README discrepancy.

## What this source supports

- Cross-sectional associations between modified Krachmer FECD grade and AI-derived effective endothelial cell density (EECD), hexagonality (HEX), cell-area coefficient of variation (CV), and guttae area ratio (GAR).
- Region-specific morphology summaries after collapsing repeated images to the median for each eye-region, as described in the article.
- Patient-clustered uncertainty estimates that account for multiple eyes per patient.
- A quantitative empirical check on how far actual FECD morphology departs from a perfectly six-neighbour lattice.

## What this source does not support

- It is cross-sectional FECD data, not longitudinal post-keratoplasty follow-up.
- It cannot estimate the model's temporal interaction coefficient beta, cell-death intensity, or first-passage time.
- It does not provide cell centroids, a full cell-neighbour degree distribution, or raw images in the current OSF node; HEX is one scalar summary, not a graph.
- It does not validate the synthetic CTMC as a clinical prediction model.
- The microscope's built-in cell-density output is a comparator, not a ground-truth reference; the article documents substantial overestimation in the presence of guttae.

## Data handling and licensing

The OSF API reports the node as public but does not expose a clear project-specific reuse license (the node metadata contains a copyright year without a named license). The published article states that the underlying data are available without restriction. We therefore use the public measurement files for attributed analysis, do not redistribute raw files, and do not export patient initials or row-level patient records into the repository.

## Correct interpretation for this project

This dataset improves **morphological grounding**: it demonstrates that corneal endothelial mosaics in FECD have heterogeneous hexagonality, cell-size variation, density, and guttae burden that vary with clinical grade and corneal region. It supports testing whether conclusions from the regular degree-six lattice survive on irregular graph families.

It does **not** empirically validate the model's local interaction parameter or longitudinal loss mechanism. The current fixed hexagonal torus remains a mathematically convenient baseline. Any graph family calibrated to HEX or CV from these CSVs must be labelled *synthetic morphology-informed*, not an image-derived patient graph.
