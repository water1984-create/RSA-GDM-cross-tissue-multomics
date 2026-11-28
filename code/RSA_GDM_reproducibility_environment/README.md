# RSA_GDM R environment record

**Capture date:** 2026-11-28  
**Runtime:** R 4.5.3 (2026-03-11 ucrt), x86_64-w64-mingw32  
**Bioconductor release:** 3.22  
**BiocManager:** 1.30.27  
**Isolated library:** `C:/Rlib/RSA_GDM_4.5`

## Files

- `sessionInfo_R-4.5.3_2026-11-28.txt`: verbatim `sessionInfo()` output plus the load status of the 24 core analysis packages.
- `installed_R_packages_2026-11-28.csv`: complete package inventory visible to the capture process, including package library, dependency fields and Bioconductor annotation.
- `analysis_R_packages_2026-11-28.csv`: fixed inventory of the 24 packages used by the manuscript analyses, with load status.
- `bootstrap_analysis_environment.R`: rebuilding script for Bioconductor 3.22.
- `capture_R_session_info.R`: reproducible capture and validation script.

## Reproduction

From the repository root:

```powershell
$env:RSA_GDM_R_LIB = "C:/Rlib/RSA_GDM_4.5"
& "C:\R\R-4.5.3\bin\Rscript.exe" --vanilla `
  "reproducibility\environment_2026-11-28\capture_R_session_info.R"
```

The capture must report zero missing core packages, zero failed loads and zero packages whose status is not `loaded`.

## Version boundary

The direct analysis-package versions match the signed project runtime record in `results/tables/week29_environment.csv`. In particular, `ggplot2` is pinned to 4.0.3 and `digest` to 0.6.39. The complete transitive dependency inventory was reconstructed on 2026-11-28 against the Bioconductor 3.22 repositories.

This file set is an auditable reconstruction of the dependency environment. It is not represented as a raw `sessionInfo()` object captured during the historical 2026-11-15 analysis runs, because such an object was not preserved. Where a dependency changed after the original run, the resolved version in this inventory is documented rather than silently substituted.
