# OAL-revised

Code and saved results for Karim ME and Hu W, *Bias, Precision, and Confidence Interval
Coverage of Regularized Methods for Proxy-Based Confounding Adjustment: A Plasmode
Simulation*. Under review.

## Inspect the saved results

Download the [curated results ZIP](https://github.com/ehsanx/OAL-revised/releases/download/v1.0.0/oal_final_20261012_1536_curated_v1.0.0.zip)
from [release v1.0.0](https://github.com/ehsanx/OAL-revised/releases/tag/v1.0.0).
It unpacks to `oal_final_20261012_1536/`. The main and supplementary summaries
are in `report/` and `report_supp/`. The replicate estimates and bootstrap
draws are in `results/combined/`.

| Additional results | Files |
|---|---|
| Bias and empirical standard error by method and scenario | [Bias plot](results/figures/bias-by-scenario.pdf) · [Empirical SE plot](results/figures/empirical-se-by-scenario.pdf) · [Plotted values and Monte Carlo SEs](results/figures/bias-and-empirical-se.csv) |

The plots use the 1,000 common replicates per scenario. The bars span two Monte
Carlo standard errors on each side of each estimate. The PDF axes multiply the
risk-difference scale by 1,000. The CSV uses the original scale.

## Rebuild the main report tables

Run this command from the repository root with base R. Replace the first path
with the extracted results directory and choose a fresh output directory to
preserve the saved tables.

```sh
Rscript paper_draft/rerun_report/build_report.R "../oal_final_20261012_1536" "rebuilt-report" --route combined
```

A complete rebuild records `report=FINAL` and reproduces the 14 archived report
CSVs. The supplementary report generator uses the SI R Markdown source for a
label check. The display-loader tests use the manuscript R Markdown source.
The release ZIP includes the saved supplementary summaries and post-bound HAL
propensity-score diagnostics. To recompute those HAL diagnostics from a full
run, point `paper_draft/rerun_report/arc/hal_effective_psdiag.R` at the cluster
bundle after collection. The script needs the raw HAL fits and the paired
replicate datasets.

## Rerun the analyses on Slurm

The production run used R 4.4.0 on UBC ARC Sockeye with 1,000 replicates in each
of three prevalence scenarios. Its setup verified package versions before each
job. [Package versions](#package-versions) · [Recorded setup](provenance/records/setup_record.txt)

### 0. Build and transfer the bundle

Get the GLiDeR source and verify its checksum before running the shared setup.
From a clean repository checkout, run the bundle builder with Python, Git and
Rscript on your PATH. The builder prints the ZIP checksum for comparison after
transfer. [GLiDeR source](#glider-source)

```sh
cd arc_rerun
python tools/make_zip.py
```

On the Slurm login node, compare the uploaded ZIP checksum with the builder
output and unpack into a fresh directory.

```sh
md5sum oal_rerun_arc.zip
unzip oal_rerun_arc.zip
cd oal_rerun_arc
```

### 1. R packages

Run the dry run first to review package changes. Use a dedicated R library when
the planned installs would affect other projects. Before setup, set
`OALR_RLIB` to your library path and `OALR_RLIB_OK=1` if using a dedicated
library. Use the same settings when submitting jobs. For a reproduction of the
production analysis, use the versions in the recorded setup.

```sh
bash setup_login.sh --dry-run
bash setup_login.sh
```

### 2. Slurm configuration

Set `ACCOUNT` and `MAIL_USER` in `slurm/config.sh`, and adapt the account
directives in the job scripts to your cluster. Check the memory, time and
submission limits for your allocation. The production run used wall-time
limits up to 120 hours for the largest HAL jobs. Edit the config in the
unpacked run directory to preserve your site settings on future transfers.

### 3. Smoke test, data and equivalence

Wait for the smoke test to pass and for `data/dgp/dgp_check_report.txt` to
show each scenario as gated. Then submit the equivalence job and wait for
`results/EQUIVALENCE_PASSED`.

```sh
STAGES="smoke data" bash slurm/submit_all.sh
bash slurm/submit_equivalence.sh
bash slurm/status.sh
```

### 4. Pilots

Run the pilots and check that the results are complete, the estimates and SEs
are finite and the time and memory requests fit your cluster. The bootstrap
check uses a threshold of 180 successful draws out of 200. The threshold was
set on 4 October 2026, before the pilots, and the reporting treatment of a
flagged result was specified in the 12 October reporting code. The production
bootstrap results all had 200 successful draws.

```sh
bash slurm/submit_pilot.sh lowerOut 1-2
METHODS="lasso cclasso oal glider" bash slurm/submit_pilot.sh lowerExp 1-2
Rscript scripts/check_boot_quality.R all all
```

### 5. Simulation and collection

Submit the full simulation after the pilots pass. The submit script reuses
completed pilot replicates. Cluster job limits may require submitting one
scenario at a time. Request the final collect with the last submission.

```sh
SCENARIOS="lowerOut lowerExp higher" METHODS="hal glider oal cclasso lasso crude" \
  STAGES="methods collect" bash slurm/submit_all.sh
bash slurm/status.sh
```

### 6. Empirical analysis

Submit the single-core empirical jobs. Once they finish, assemble the timing
records and run the final bootstrap checks.

```sh
bash slurm/submit_empirical.sh
( source slurm/config.sh && source slurm/env.sh >/dev/null && Rscript scripts/06_time_records.R )
Rscript scripts/check_boot_quality.R all all --empirical
```

### When another project changes a package

The scripts check the frozen `setup_record.txt`. Restore the recorded package
set or run the analysis with a separate set to keep each run consistent. To
establish a new setup, finish the queued jobs, review the changes, run
`bash setup_login.sh --accept-changes` and rerun the equivalence job before more
pilots or method jobs.

### Resubmitting and failed rows

Check `bash slurm/status.sh` and the job logs in `results/logs/slurm/` before
resubmitting. Use `slurm/retry_reps.sh` for failed replicates after the original
jobs finish, then collect again. Keep different code or package versions in
separate run directories.

## Package versions

| Package | Version | Use |
| --- | --- | --- |
| glmnet | 5.0 | LASSO fits (Screen, CV-LASSO-TMLE, Collab-LASSO-TMLE); solver inside hal9001 |
| tmle | 2.1.1 | TMLE methods (target.gwt = TRUE, evalATT = FALSE) |
| ctmle | 0.1.2 | Collaborative TMLE (ctmleGeneral) |
| hal9001 | 0.4.6 | HAL outcome and propensity models |
| WeightIt | 1.5.1 | Unpenalized PS refit in the Screen methods |
| lqa | 1.0-3 | Penalized PS fits in OAL |
| sandwich | 3.1-1 | HC0 sandwich SE for Screen-IPTW |
| pROC | 1.19.0.1 | AUC limit of the collaborative LASSO-TMLE candidate grid |
| boot | 1.3-32 | GLiDeR bootstrap resampling indices |
| origami | 1.0.8 | HAL cross-validation folds |
| SuperLearner | 2.0-42 | Dependency of tmle |
| Matrix | 1.7-0 | Sparse matrices |
| survival | 3.8-3 | Dependency of the recorded closure |
| future / future.apply | 1.70.0 / 1.20.2 | Parallel replicates within an array task |

The [setup record](provenance/records/setup_record.txt) lists the full package
set and builds used with R 4.4.0.

## Result-file labels

The combined result files use these strings in `Method`. The report CSVs use
them in `Pipeline`.

| Method in the paper | Result-file label |
| --- | --- |
| Screen-IPTW (dev) | `LASSO_IPTW (deviance)` |
| Screen-IPTW (MSE) | `LASSO_IPTW (mse)` |
| Screen-TMLE (dev) | `LASSO_TMLE (deviance)` |
| Screen-TMLE (MSE) | `LASSO_TMLE (mse)` |
| CV-LASSO-TMLE | `TMLE (CV-LASSO)` |
| Collab-LASSO-TMLE | `C-TMLE1 (Collaborative)` |
| OAL-IPTW | `OAL_IPTW` |
| GLiDeR-AIPW | `GLiDeR` |
| HAL-Gcomp | `HAL_GCOMP` |
| HAL-TMLE | `HAL_TMLE` |
| Crude | `Crude (unadjusted)` |

## Data terms and attribution

The anchor has 7,585 rows and contains public-use NHANES respondent sequence
numbers (SEQN). It comes from NHANES 2013–2018. The pipeline verifies the anchor
MD5 `96a7806bb412788e890f3686c36b4757`. The same file is available from the
[PlasmodeSim repository](https://github.com/ehsanx/PlasmodeSim/blob/main/data/NHANES/data/MasterPlasmodeData.RData).

The NCHS data-use agreement applies to the cohort and its derived values,
including those in the results archive. Limit use to statistical analysis and
reporting. Avoid attempts to identify participants or establishments, linkage
to identifiable records, and research into disclosure or reidentification
methods. [NCHS Data User Agreement](https://www.cdc.gov/nchs/policy/data-user-agreement.html)

Data source: Centers for Disease Control and Prevention, National Center for
Health Statistics. National Health and Nutrition Examination Survey Data,
2013–2018. Hyattsville, MD. The analyses and conclusions are the authors' own.
[NHANES](https://wwwn.cdc.gov/nchs/nhanes/) · [NHANES citation guidance](https://wwwn.cdc.gov/nchs/nhanes/NhanesCitation.aspx)

The `anchor_build/` notebooks record the original cohort construction.
The order is `1a`–`1c`, `2a`–`2c`, `3`, `4a`, `4b`, then `5a`. The study
uses the pinned cohort. A new download or package version can change a cohort
rebuild. A check against the CDC public-use demographic files matched all 7,585
cohort records and found 42 participants coded pregnant at the examination
(`RIDEXPRG = 1`). The original notebooks recode pregnancy as `Yes` and compare
it with lowercase `yes` in the filter.
[2013–2014 codebook](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2013/DataFiles/DEMO_H.htm#RIDEXPRG) ·
[2015–2016 codebook](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2015/DataFiles/DEMO_I.htm#RIDEXPRG) ·
[2017–2018 codebook](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2017/DataFiles/DEMO_J.htm#RIDEXPRG)

## Tests and checksums

Run these synthetic-data tests from the repository root.

```sh
Rscript paper_draft/rerun_report/tests/test_report_lib.R
Rscript paper_draft/rerun_report/arc/test_hal_effective_psdiag.R
sha256sum -c provenance/SHA256SUMS.txt
```

The v1.0.0 results ZIP SHA-256 is
`c2894586ec065a80d40c60353babac4a0ebb0cbe1500dea57a9bb6a5422b4357`. The checksum of the production Slurm bundle was
MD5 `9dd11df000fcb48d76fc12e654fe26d9`. The archived run fingerprints identify the
files used in production. The distributed code includes documentation and
packaging updates.

## Citation and licences

Cite the study listed above and the repository release version you used.
Copyright © 2025–2026 M. Ehsan Karim and Wanqing Hu. The authors' code uses
[GPL-3.0-only](LICENSE). Their own archived results use [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
The NHANES-derived values remain subject to the NCHS terms.

### GLiDeR source

Koch B, Vock DM, Wolfson J. Covariate selection with group lasso and doubly
robust estimation of causal effects. *Biometrics*. 2018;74:8–17.
[Article and supporting information](https://doi.org/10.1111/biom.12736)

Download `biom12736-sup-0002-suppdatacode.zip` from the article's supporting
information. Save its unmodified `GLiDeR_Rfunctions.txt` at
`arc_rerun/R/third_party/GLiDeR_Rfunctions.txt`. After removing carriage
returns for the check, the MD5 must be `bbb1a79c5ff0798ccbd6511efdabc6ff`.

```sh
tr -d '\r' < arc_rerun/R/third_party/GLiDeR_Rfunctions.txt | md5sum
```

Use the downloaded source for your own computation. The reporting command
uses the saved estimates and base R.

### Third-party code

- **lqa 1.0-3** by Jan Ulbricht is distributed as the unmodified
  [CRAN source archive](https://cran.r-project.org/src/contrib/Archive/lqa/lqa_1.0-3.tar.gz).
  Its MD5 is `cb854362a70b00a36bfd593fb40e85e4`. The package has its own
  [GPL-2 licence](arc_rerun/pkg/GPL-2.txt) and is distributed without warranty.
- **Outcome-adaptive LASSO** follows Shortreed SM and Ertefaie A,
  *Biometrics*. 2017;73:1111–1122.
- **tmle `.bound()`** in `paper_draft/rerun_report/arc/hal_effective_psdiag.R`
  is from tmle 2.1.1 by Gruber and van der Laan. The snippet uses the BSD
  3-clause terms below.

```
Copyright (c) 2012, The Regents of the University of California (Regents)

Redistribution and use in source and binary forms, with or without
modification, are permitted provided that the following conditions are
met:

    Redistributions of source code must retain the above copyright
    notice, this list of conditions and the following disclaimer.

    Redistributions in binary form must reproduce the above copyright
    notice, this list of conditions and the following disclaimer in
    the documentation and/or other materials provided with the
    distribution.

    Neither the name of the University of California nor the names of its
    contributors may be used to endorse or promote products derived
    from this software without specific prior written permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
"AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR
A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT
HOLDER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL,
SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT
LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE,
DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY
THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
(INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
```
