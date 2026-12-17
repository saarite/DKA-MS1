# DKA-MS1

Analysis code for the manuscript **A phased, feedback-controlled treatment protocol for pediatric diabetic ketoacidosis: description and initial implementation experience**.

Maria V. Paul-Anttila, Teijo I. Saari and Janne T. Kataja

Retrospective descriptive cohort of 20 consecutive pediatric DKA patients treated in routine clinical practice at Turku University Hospital.

## Scope and data availability

This repository contains R analysis and plotting code only. No patient-level data, case identifiers, individual adjudication values, intermediate analysis objects, or patient-level outputs are included. Access to the original clinical records and derived data is subject to the applicable institutional permissions and confidentiality requirements.

Figures 1 and S1 are protocol illustrations created separately; the R scripts generate Figures 2–4 and S2, descriptive tables and the within-patient osmolality-range summary.

The public code is adapted from the supplied local scripts to remove machine-specific paths and patient-specific constants. The statistical and plotting algorithms have been retained, apart from code portability, private input handling and neutral case labels. The public adaptation was not executed against clinical data. Exact reproduction requires the original verified source inputs and private adjudication records; the code alone cannot reproduce the numerical results.

## Scripts

| File | Purpose |
| --- | --- |
| `common.R` | Shared source readers, numerical summaries and plot export helpers. |
| `01_build_analysis_data.R` | Reconstruct the analysis cohort, BES-defined episode, relative time, treatment totals, rate changes and source provenance; save private analysis objects. |
| `02_make_figure2_trajectories.R` | Patient-level osmolality, sodium and glucose trajectories and patient-weighted natural spline fits over the first 18 h, or until earlier treatment completion. |
| `03_make_figureS2_acid_base.R` | Presentation and nearest eligible pH/bicarbonate observations at 6 and 12 h, with matching checks and descriptive summaries. |
| `04_make_figures3_4_illustrative_cases.R` | Two illustrative cases: documented infusion rates, acid–base status, sodium/glucose and osmolality. |
| `05_make_manuscript_tables.R` | Cohort characteristics and protocol implementation summaries (Tables 1–2). |
| `06_calculate_osm_min_max.R` | Summarize the within-patient osmolality ranges from the Figure 2 plot data. |

## R dependencies

R and the following CRAN packages are required:

```r
install.packages(c("readxl", "dplyr", "tidyr", "purrr", "readr",
                   "ggplot2", "tibble", "cowplot", "ragg"))
```

The scripts also use base/recommended packages including `stats`, `splines` and `grDevices`. EPS export for Figures 2–4 uses Cairo graphics (`grDevices::cairo_ps`); on macOS, the installed R build may require XQuartz. The original scripts did not record exact package versions; no version-specific reproducibility claim is made.

## Private input structure

Run from the repository directory. Set `DKA_MS1_ROOT` to an existing **private directory outside the repository**. All source files, derived data, QC reports and figures must remain in this private directory.

```text
DKA_MS1_ROOT/                 # NOT part of the public Git repository
  inputs/
    infusion_rates.xlsx
    serial_labs.xlsx
    presentation_labs.xlsx
    demographics.xlsx
    treatment_totals.xlsx
    iv_insulin_corrections.csv
    protocol_boluses.csv
    pre_protocol_fluids.csv
    case_selection.csv
  derived/                   # created by scripts
  qc/                        # created by scripts
  outputs/                   # created by scripts
  figures/                   # created by scripts
```

The names above are neutral aliases for the original source files, not new datasets. Workbook layouts and column names are retained from the original analysis. Missing numerical measurements are represented by NA; an absent measurement is not assumed to be zero.

### Source workbooks

| File | Required fields/layout |
| --- | --- |
| `infusion_rates.xlsx` | `id`, numeric `ptid`, `datetime` (Excel datetime), `infusion` (original labels: BES, glucose 50%, or NaCl 3% as specified in script 01), `infusionrate_mLh` (mL/h; source annotations retained). |
| `serial_labs.xlsx` | `id`, `ptid`, `sampling_datetime` (Excel datetime), `hco3`, `K`, `ph`, `Na`, `Gluc` and `Osm` (mmol/L except pH and effective osmolality in mOsm/L). |
| `presentation_labs.xlsx` | `id`, `ptid`, `Age (y)`, `Weight (kg)`, `P-glucose (mmol/l)`, `P-sodium (mmol/l)`, `P-osmolality (mosm/l)`, `P-pH`, `P-bicarbonate (mmol/l)`. The source cohort IDs are mapped to manuscript IDs as in the original code. |
| `demographics.xlsx` | First sheet: `Pt nro`, `Sukupuoli`, `Ketoasidoosin vakavuusaste`, `IKÄ (kk)`, `Paino (Kg)`; recorded sex and DKA severity labels. |
| `treatment_totals.xlsx` | Original sheet/range layout: `RAAKADATA!A5:AG24` (33 columns; B patient key, D/F/G/H fluid components in mL, P documented IV insulin amount in IU; other source columns retained as coded) and `Taul2!B6:N24` (13 columns; C patient key, I workbook total fluid in mL). |

Use consistent private patient keys across files; never publish the mapping or identifiers. The first documented BES event is the time origin; the first subsequent explicit zero BES rate defines the end of the protocol episode. Relative elapsed time is in hours. Presentation is the baseline; it is not assigned an artificial collection timestamp.

### Private adjudications and illustrative-case selection

The following CSVs must be created locally from the approved original records. Only the headers/types are shown; no observations are provided here. Their values must be transferred exactly from the verified original analysis material, not reconstructed or guessed.

| File | Columns (type) | Contents |
| --- | --- | --- |
| `iv_insulin_corrections.csv` | `ptid` (numeric), `iv_insulin_corrected_U` (numeric) | Three investigator-adjudicated corrections to recorded IV insulin amounts. |
| `protocol_boluses.csv` | `ptid` (numeric), `event_type` (text), `volume_mL` (numeric) | Three investigator-confirmed protocol-defined Plasma-Lyte bolus records; event type must be `initial_protocol_defined_plasmalyte_bolus` or `additional_protocol_defined_plasmalyte_bolus`. Already included in the documented total; no volume is added or subtracted. |
| `pre_protocol_fluids.csv` | `ptid` (numeric), `pre_protocol_fluid` (text), `pre_protocol_fluid_volume_mL` (numeric) | One investigator-confirmed pre-protocol administration record; excluded from protocol fluid totals. |
| `case_selection.csv` | `case_label` (integer), `ptid` (numeric) | The originally selected two illustrative cases, labelled 1 and 2, respectively. Their source identifiers remain private. |

These files replace patient-specific constants originally embedded in the local scripts. The fixed clinical values and individual identifiers must never be committed to the repository. The public scripts retain checks on record counts and data structure; exact validation of adjudication values requires the original private records.

## Running the workflow (authorized data holders only)

From an R session whose working directory is the downloaded repository:

```r
Sys.setenv(DKA_MS1_ROOT = "/path/to/existing/private/analysis_directory")
source("01_build_analysis_data.R")
source("02_make_figure2_trajectories.R")
source("03_make_figureS2_acid_base.R")
source("04_make_figures3_4_illustrative_cases.R")
source("05_make_manuscript_tables.R")
source("06_calculate_osm_min_max.R")
```

If the verified private `derived/analysis_objects.rds` already exists, scripts 02–05 can be sourced independently. Script 06 requires the private plot-data CSV generated by script 02. Optional historical audit files are not included and are not required to construct the analysis objects.

### Analysis conventions

- No missing laboratory observations are imputed. Descriptive summaries use available observations and report their denominators.
- Figure 2 uses individual measurements and natural splines with three degrees of freedom, with total weight one per patient per variable. The presentation value is preferred at baseline; serial observations within one minute are omitted when that presentation value exists.
- Figure S2 uses presentation values at 0 h and the nearest nonmissing within-episode laboratory result within ±60 min at later time points. Equal-distance ties prioritize the earlier time and then source row.
- Illustrative case plots connect documented laboratory observations and show recorded infusion settings as step functions; secondary axes are display transformations only.
- BSA used in the original table script is reconstructed from the first BES setting divided by the planned initial rate of 280 mL/m²/h, rather than recalculated from available anthropometry.
- The supplied Table 2 code calculates mean insulin rate from documented IV insulin dose, weight and BES-defined episode duration. This is not necessarily the actual insulin-infusion duration. The final manuscript and table must be checked against this definition before the code is tagged as the submission version.

## Version and verification

Author review is required before public release, particularly to confirm that the supplied November table script reflects the final insulin row and its denominator. No analyses have been rerun and no numerical equivalence with the final submitted tables/figures has been established from this code-only archive. No patient-level records or generated output files are distributed.

