# UTSW Postcontrast Upper-Tail Spatial Phenotype Analysis

This repository contains the MATLAB code and de-identified patient-level derived data accompanying the manuscript on the association between upper-tail postcontrast T1-weighted signal distribution and 1p/19q codeletion in IDH-mutant adult-type diffuse glioma.

## Repository contents

```text
UTSW-postcontrast-spatial-phenotype/
├── README.md
├── LICENSE
├── CITATION.cff
├── .gitignore
├── code/
│   ├── prepare_utsw_final_analysis_cohort.m
│   ├── analyze_utsw_singlefeature_histograms.m
│   ├── analyze_utsw_core3mm_t1ce_tail.m
│   ├── compare_utsw_core3mm_t1ce_models.m
│   ├── run_utsw_nested_cross_validation.m
│   ├── run_utsw_revision_sensitivity_analyses.m
│   ├── run_utsw_age_adjusted_common_folds.m
│   └── export_utsw_derived_data.m
├── config/
│   └── config_example.m
├── data/
│   ├── subject_level_primary_features.csv
│   ├── histogram_features_long.csv
│   ├── spatial_features.csv
│   ├── common_fold_assignments.csv
│   └── data_dictionary.csv
└── docs/
    └── DATA_DICTIONARY.md
```

The original MRI, segmentation, clinical, and molecular data are not redistributed in this repository.

## Source dataset

The analysis uses Version 1 of the University of Texas Southwestern Glioma dataset available from The Cancer Imaging Archive:

- Collection: UTSW-Glioma
- DOI: https://doi.org/10.7937/DFAE-1B86

Users must obtain the source data directly from The Cancer Imaging Archive and comply with the applicable source-data conditions.

## Software requirements

The analyses were developed using:

- MATLAB R2019a Update 9
- Image Processing Toolbox 10.4
- Parallel Computing Toolbox, optional
- Windows operating system

The code uses local functions and is intended to remain compatible with MATLAB R2019a.

## Analysis overview

The principal workflow consists of the following stages.

1. Prepare the final analysis cohort, normalized images, whole-tumor masks, distance maps, and nested distance-eroded whole-tumor regions.
2. Extract 456 first-order histogram candidates from six image definitions and four analysis regions.
3. Extract postcontrast T1-weighted P90 and P95 upper-tail spatial features within Core3mm.
4. Evaluate the five fixed logistic-regression models using repeated stratified fivefold cross-validation.
5. Perform fully nested selection among all 456 histogram candidates and conditional nested spatial-feature selection.
6. Perform threshold, geometry, age, scanner, segmentation, and precontrast T1-weighted sensitivity analyses.
7. Export de-identified patient-level derived tables for public release.

## Terminology

`Core1mm`, `Core2mm`, and `Core3mm` are operational labels for nested distance-eroded whole-tumor regions. They comprise whole-tumor voxels located more than 1, 2, and 3 mm inward from the whole-tumor boundary, respectively. These labels do not denote conventional anatomical tumor-core compartments.

`P90DeepCoreFraction` is the proportion of Core3mm postcontrast P90 upper-tail voxels located more than 5 mm inward from the whole-tumor boundary.

The public primary-feature table uses the following geometry-normalized variable names:

- `C3_D5_GeometryNormalizedDifference`: P90 deep-core fraction minus the geometric deep fraction.
- `C3_D5_GeometryNormalizedRatio`: P90 deep-core fraction divided by the geometric deep fraction.

A higher or less negative difference indicates greater relative deep localization after accounting for the amount of geometrically available deep tissue. The measure should not be interpreted as absolute deep enrichment.

## Recommended execution order

Add the `code` directory to the MATLAB path and run the functions in this order:

```matlab
addpath('PATH_TO_REPOSITORY/code');

prepare_utsw_final_analysis_cohort;
analyze_utsw_singlefeature_histograms;
analyze_utsw_core3mm_t1ce_tail;
compare_utsw_core3mm_t1ce_models;
run_utsw_nested_cross_validation;
run_utsw_revision_sensitivity_analyses;
run_utsw_age_adjusted_common_folds;
```

The functions accept explicit input and output paths. Review and update local paths before execution. Do not commit local configuration files containing private paths.

## Derived-data export

To generate the public CSV files with release-specific pseudonymous identifiers, run:

```matlab
outputs = export_utsw_derived_data( ...
    'PATH_TO_OUTPUT/UTSW_FinalCohort.xlsx', ...
    'PATH_TO_OUTPUT/UTSW_SingleFeatureHistograms.xlsx', ...
    'PATH_TO_OUTPUT/UTSW_Core3mmT1CETail.xlsx', ...
    'PATH_TO_OUTPUT/UTSW_RevisionSensitivityAnalyses.xlsx', ...
    'PATH_TO_OUTPUT/UTSW_AgeAdjusted_CommonFolds.xlsx', ...
    'PATH_TO_PUBLIC_DATA_DIRECTORY', ...
    true);
```

If the workbooks are stored under `E:\UTSW_Glioma_Audit` with the expected filenames, the export function can also be run without arguments:

```matlab
outputs = export_utsw_derived_data;
```

The export creates five public files and one private mapping file.

### Public files

- `subject_level_primary_features.csv`
- `histogram_features_long.csv`
- `spatial_features.csv`
- `common_fold_assignments.csv`
- `data_dictionary.csv`

### Private file that must not be published

- `id_mapping_private.csv`

The private mapping links the public `S001`–`S124` identifiers to the source-dataset identifiers. Keep this file outside the public repository. If the file has ever been committed, remove the file from the Git history before making the repository public.

## Description of released data

### `subject_level_primary_features.csv`

One row per participant. The table contains the molecular outcome, age, grade, whole-tumor volume, primary intensity and spatial features, tumor-shape measures, acquisition indicators, segmentation source, geometric deep fraction, geometry-normalized localization measures, and precontrast T1-weighted P90.

`FieldStrength` is unavailable for seven examinations for which scanner information was reported as unavailable in the source metadata. These missing values are retained rather than imputed.

### `histogram_features_long.csv`

Long-format table with 24 rows per participant:

- 4 regions: whole tumor, Core1mm, Core2mm, and Core3mm
- 6 image definitions: precontrast T1-weighted, postcontrast T1-weighted, T2-weighted, FLAIR, T2-minus-FLAIR, and log T2-to-FLAIR ratio
- 19 first-order features

The table permits reconstruction of all 456 image-region-feature candidates:

```text
6 image definitions × 4 regions × 19 features = 456 candidates
```

### `spatial_features.csv`

One row per participant. The table contains Core3mm P90 and P95 intensity anchors, voxel counts and volumes, boundary-depth measures, centroid-distance measures, dispersion, bounding-box occupancy, connected-component measures, interface fractions, deep-core fractions, and definition-constrained implementation quantities.

The released table includes the 26 analytical spatial descriptors used in the conditional nested spatial analysis, five definition-constrained implementation quantities, and four anchor or non-spatial quantities.

### `common_fold_assignments.csv`

Contains the common stratified fivefold partitions for 20 repeats used in the age-adjusted model comparisons. The fully nested histogram and conditional nested spatial analyses generate their own outer and inner partitions using the random seeds specified in the corresponding MATLAB functions.

### `data_dictionary.csv`

Release-specific row-per-variable dictionary covering every column in the four public data tables. The dictionary contains:

- file name
- exact variable name
- data type
- definition
- unit or scale
- role in the analysis
- derivation source

Regenerate the dictionary whenever released columns are added, removed, or renamed.

## Cross-validation and interpretation

The final fixed models were defined after the exploratory histogram and spatial-feature analyses and before the final repeated cross-validation and paired model comparisons. They were fixed for the final comparison but were not specified before examination of the discovery data.

Selection among the 456 histogram candidates was repeated within every outer-training set in the fully nested analysis. The spatial nested analysis was conditional on the previously identified Core3mm postcontrast T1-weighted P90 anchor and therefore does not recreate both sequential discovery stages within one completely nested pipeline.

Accordingly, fixed-model performance should be interpreted as a preliminary internal estimate from a discovery cohort. The principal finding is an association between 1p/19q codeletion and the relative intratumoral localization of upper-tail postcontrast T1-weighted voxels. Reliable incremental predictive value and external generalizability remain to be established.

## Precontrast and postcontrast signal

Precontrast and postcontrast T1-weighted images were independently normalized to their respective subject-specific normal-appearing white matter medians. Postcontrast-minus-precontrast and postcontrast-to-precontrast quantities are relative normalized-signal comparisons. They are not quantitative measurements of enhancement, contrast uptake, vascular permeability, or angiogenesis.

## Random seeds

The final analysis scripts use fixed random seeds documented within the respective MATLAB files. Seeds used across the final workflows include:

- `20261030`
- `20261203`
- `20261204`
- `20261205`

## Reproducing manuscript results

Before comparing outputs with the manuscript, verify that:

1. the same UTSW-Glioma source-data version is used;
2. the final cohort contains 124 participants, including 61 codeleted and 63 non-codeleted tumors;
3. the same quality-control decisions and final masks are used;
4. the MATLAB and toolbox versions are recorded;
5. public StudyIDs are not substituted for source identifiers until the final export stage; and
6. all output tables are generated using the final release code.

## Privacy and release checks

Before publishing a release, confirm that the repository contains none of the following:

- source-dataset subject identifiers such as `BTxxxx`
- `id_mapping_private.csv`
- local filesystem paths
- DICOM UIDs
- imaging dates
- medical record numbers
- patient names
- quality-control notes containing identifying information
- MRI, segmentation, or derived NIfTI files

Recommended `.gitignore` entries:

```gitignore
# Private identifier mappings
id_mapping_private.csv
**/id_mapping_private.csv
*id_mapping*

# Local configuration and output
config_local.m
*.asv
PublicDerivedData/
```

Do not ignore the five de-identified CSV files located in the repository's public `data` directory.

## Data availability

The source imaging, segmentation, clinical, and molecular data are publicly available from The Cancer Imaging Archive through the UTSW-Glioma collection. The repository releases de-identified patient-level derived feature tables but does not redistribute the source images, segmentations, or source metadata files.

## Code availability

The repository contains the custom MATLAB code used for cohort preparation, histogram-feature extraction, upper-tail spatial-feature extraction, fixed-model analysis, nested cross-validation, sensitivity analyses, and derived-data export.

## Citation

Please cite the associated manuscript and the UTSW-Glioma source dataset. Add the final manuscript citation and repository release URL here after acceptance or final release.

## License

MATLAB source code is released under the MIT License. Confirm the appropriate license for the released derived data and the applicable UTSW-Glioma source-data conditions before publication.
