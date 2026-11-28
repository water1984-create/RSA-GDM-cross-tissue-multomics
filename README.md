# RSA-GDM cross-tissue multi-omics analysis code

This repository contains the reproducibility package for the study:

**Evidence-graded cross-tissue multi-omics analysis of recurrent pregnancy
loss and gestational diabetes reveals parallel rather than shared molecular
programs**

**Author:** Jing Wang (王婧)  
**Version:** v1.0.0  
**Release date:** 2026-11-28

## Repository contents

- `code/RSA_GDM_reproducibility_environment/`: analysis scripts, the frozen
  statistical analysis plan, analysis locks, package inventories, the verbatim
  `sessionInfo()` record and environment reconstruction scripts.
- `dist/Additional_file_3_reproducibility_environment.zip`: the archived code
  and environment package submitted as Additional file 3.
- `CITATION.cff`: citation metadata for this code release.
- `SHA256SUMS`: file-level integrity checks.

## Environment

The analysis environment is R 4.5.3 with Bioconductor 3.22. The package
inventory contains 163 packages; all 24 directly used analysis packages are
recorded as loaded, with no missing or failed package loads. See
`code/RSA_GDM_reproducibility_environment/README.md` and
`sessionInfo_R-4.5.3_2026-11-28.txt` for the complete record.

## Data access

Raw source data are not redistributed in this repository. The manuscript and
the project data manifest identify the public NCBI GEO, GWAS Catalog and eQTL
Catalogue accessions. Processed result tables are deposited separately in the
versioned research-data archive.

## Evidence boundary

This release supports an evidence-graded descriptive cross-tissue study. It
does not establish a shared RPL-GDM regulatory axis, a causal mechanism, a
stable cell-type mechanism, expression-methylation coupling, a clinical
biomarker or a drug target.

```text
M3 = not_met
M4 = not_met
M5 = not_met_no_program_passed_permutation_and_FDR
M6 = not_met_no_robust_colocalization
causal_claim = not_established
shared_axis_status = not_established
paper_program_language = parallel_tissue_programs
```

## License

The code in this repository is released under the MIT License. Third-party
datasets remain subject to the terms of their original repositories.
