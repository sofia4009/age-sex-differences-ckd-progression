# Age and sex differences in CKD progression in type 2 diabetes across 11 Iranian hospitals

R code for a multicentre cohort study built from routine hospital records: adults with type 2
diabetes and confirmed chronic kidney disease (CKD), followed for three years for kidney disease
progression, with death before progression treated as a competing event.

> **Data availability.** The hospital data used in this project are not publicly available and
> are not part of this repository. What is here is part of my implementation: the pipeline that
> builds the cohort from the hospital exports, and the analysis. The figures and tables under
> [Example output](#example-output) were produced by running this code on a simulated extract with
> the same files and columns, to show what the pipeline produces. **They are not study results.**

## Background and research question

Among adults with type 2 diabetes and confirmed CKD:

1. How does the 3-year risk of kidney disease progression differ between women and men across the
   age range?
2. At what ages is the absolute gap between women and men largest?
3. How does accounting for death before progression change that picture?

Iranian research on diabetes and kidney disease has mostly examined new-onset CKD. This project
starts once CKD is established and uses the repeated creatinine and albuminuria results already in
hospital records to follow what happens next, with age-specific rather than age-adjusted estimates.

## Pipeline

```
hospital exports (HIS, LIS, death registry)
  -> cleaning: Jalali dates, units, test names, duplicates, sex coding
  -> eGFR (CKD-EPI 2021) -> type 2 diabetes -> CKD confirmed over >= 90 days -> index date
  -> exclusions (cohort flow) -> baseline characteristics -> outcomes over 3 years
  -> competing-risk analysis by age and sex, eGFR slopes, hospital heterogeneity, sensitivity analyses
```

## Repository structure

```
R/
  functions.R          Jalali date conversion, CKD-EPI 2021, "sustained" run finder, absolute risk
  01_build_cohort.R    cohort creation pipeline  -> data/derived/, output/tables/cohort_flow.csv
  02_analysis.R        analysis                  -> output/tables/, output/figures/
tests/
  check_cs_risk.R      checks cs_risk() against riskRegression::predictRisk()
example_output/        figures and tables from the simulated run shown below
run_all.R              runs both scripts in order
```

`data/` and `output/` are git-ignored, so patient-level data and results from the real extract
never end up in the repository.

## Input data

One CSV per source, all hospitals stacked, placed in `data/raw/`. Dates are Solar Hijri (Jalali)
strings such as `1396/04/18`. Patient IDs are unique across hospitals.

| File | Source | Columns |
|---|---|---|
| `hospital_sites.csv` | study team | `hospital_id`, `city`, `extract_end` |
| `his_patients.csv` | hospital information system | `patient_id`, `hospital_id`, `sex`, `birth_date` |
| `his_diagnoses_icd10.csv` | hospital information system | `patient_id`, `hospital_id`, `dx_date`, `icd10` |
| `lis_lab_results.csv` | laboratory information system | `patient_id`, `hospital_id`, `sample_date`, `test_name`, `result`, `unit` |
| `civil_registry_deaths.csv` | civil registry linkage | `patient_id`, `death_date` |

`extract_end` is the last date covered by that hospital's extract and is used for censoring.
Lab results are read as text, because exports contain values such as `<3` or `hemolysed`.

## Cohort definition (`01_build_cohort.R`)

**Cleaning.** Dates converted to Gregorian; sex harmonised (F/M, Female/Male, 2/1); lab names mapped
to creatinine, UACR and HbA1c; creatinine converted to mg/dL and UACR to mg/g, with a missing unit
taken to be the one that hospital usually reports; implausible values dropped; same-day repeats
averaged. eGFR from creatinine with the race-free CKD-EPI 2021 equation
([Inker et al. 2021](https://doi.org/10.1056/NEJMoa2102953)).

- **Type 2 diabetes:** at least one E11 code, and no more E10 than E11 codes.
- **CKD** ([KDIGO 2024](https://doi.org/10.1016/j.kint.2023.10.018)): eGFR < 60 mL/min/1.73 m² or
  UACR ≥ 30 mg/g on consecutive tests spanning at least 90 days, with no normal result in between.
  The two markers are checked separately.
- **Index date:** the test that confirmed CKD, not the first abnormal one, for patients first
  confirmed between 1394/01/01 and 1397/12/29 (21 March 2015 to 20 March 2019).
- **Exclusions:** age under 18, dialysis or transplant before index, no eGFR in the year before
  index, baseline eGFR < 15, no follow-up after index.
- **Baseline eGFR:** median of all eGFR values in the year up to and including the index date.
- **Progression:** whichever comes first of a sustained ≥ 40% fall in eGFR from baseline
  ([Levey et al. 2014](https://doi.org/10.1053/j.ajkd.2014.07.030)), sustained eGFR < 15, or a
  dialysis/transplant code (N18.6, Z49, Z99.2, Z94.0). "Sustained" means consecutive results below
  the threshold spanning at least 28 days, so a single acute rise in creatinine does not count.
- **Competing event:** death before progression, from the civil registry linkage.
- **Follow-up:** from index to progression, death, 3 years or the end of that hospital's extract.

## Statistical analysis (`02_analysis.R`)

1. Baseline characteristics by sex.
2. Crude 3-year risks by age band and sex, two ways: deaths censored (1 − Kaplan–Meier) and death as
   a competing event (Aalen–Johansen).
3. Cause-specific Cox models for progression and for death, each with a sex × age interaction
   (natural spline, 3 df) and hospital as a stratum. Likelihood-ratio test for the interaction;
   hazard ratios for women vs men at ages 45, 55, 65 and 75.
4. 3-year absolute risks for women and men at each year of age, standardised to the cohort's
   hospital mix, combining the two cause-specific hazards ([Putter et al. 2007](https://doi.org/10.1002/sim.2712);
   [Austin et al. 2016](https://doi.org/10.1161/CIRCULATIONAHA.115.017719)), and the women − men
   difference. The same is done from the progression hazard alone (deaths censored) for comparison.
5. 95% confidence intervals from 200 bootstrap resamples of patients within hospital. The age at
   which the gap is largest gets its own bootstrap interval.
6. eGFR slopes from the repeated measurements: linear mixed model with a random intercept and slope
   per patient, slope varying with sex × age.
7. Heterogeneity of the sex difference between hospitals (hospital-specific hazard ratios, I²).
8. Sensitivity analyses: 57% decline (about a doubling of creatinine) instead of 40%; censoring one
   year after the last creatinine; Fine–Gray model ([Fine and Gray 1999](https://doi.org/10.1080/01621459.1999.10474144))
   instead of cause-specific hazards.

Absolute risks are computed by `cs_risk()` in `R/functions.R`, which is fast enough to run inside
the bootstrap; `tests/check_cs_risk.R` checks it against `riskRegression::predictRisk()`.

## Example output

*Everything in this section comes from a simulated extract with the same layout as the hospital
files. Hospital codes, cities, patients and all numbers are made up, and the age and sex pattern
was built into the simulation. These are illustrations of the pipeline, not findings.*

### Figures

![3-year risk of progression and of death before progression by age and sex, and the women minus men difference](example_output/figures/fig1_risk_by_age_and_sex.png)

<p>
<img src="example_output/figures/fig2_egfr_slopes.png" width="48%" alt="Annual eGFR change by age and sex">
<img src="example_output/figures/figS1_hospitals.png" width="48%" alt="Hazard ratio for progression, women vs men, by hospital">
</p>

### Cohort flow

| Step | Patients | Excluded |
|---|---|---|
| Patients in extract (any diabetes code) | 24,000 | |
| Type 2 diabetes | 23,104 | 896 |
| CKD confirmed at any time | 11,131 | 11,973 |
| CKD first confirmed 1394-1397 (2015-2019) | 5,692 | 5,439 |
| Diabetes coded on or before index | 5,670 | 22 |
| Sex and date of birth recorded | 5,657 | 13 |
| Aged 18+ at index | 5,653 | 4 |
| No dialysis/transplant before index | 5,557 | 96 |
| Baseline eGFR available | 5,547 | 10 |
| Baseline eGFR >= 15 | 5,523 | 24 |
| Alive and under follow-up after index | 5,523 | 0 |

### Baseline characteristics

Median (IQR) or n (%). Full table: [`table1_baseline_by_sex.csv`](example_output/tables/table1_baseline_by_sex.csv).

| | All | Women | Men |
|---|---|---|---|
| N | 5523 | 2821 | 2702 |
| Age, years | 62.2 (55.6-69.3) | 62.2 (55.3-69.4) | 62.4 (55.9-69.2) |
| Baseline eGFR, mL/min/1.73m2 | 54.0 (44.9-63.0) | 54.2 (45.1-64.9) | 53.8 (44.5-60.8) |
| eGFR category: G2 | 1170 (21.2) | 631 (22.4) | 539 (19.9) |
| eGFR category: G3a | 2572 (46.6) | 1274 (45.2) | 1298 (48.0) |
| eGFR category: G3b | 1089 (19.7) | 536 (19.0) | 553 (20.5) |
| eGFR category: G4 | 311 (5.6) | 161 (5.7) | 150 (5.6) |
| Albuminuria: A2 | 2432 (44.0) | 1287 (45.6) | 1145 (42.4) |
| Albuminuria: A3 | 347 (6.3) | 184 (6.5) | 163 (6.0) |
| Albuminuria: Not measured | 1325 (24.0) | 649 (23.0) | 676 (25.0) |
| HbA1c, % | 8.0 (7.0-9.0) | 8.0 (7.0-9.0) | 8.1 (7.0-9.0) |
| Hypertension | 3388 (61.3) | 1739 (61.6) | 1649 (61.0) |
| Cardiovascular disease | 1446 (26.2) | 661 (23.4) | 785 (29.1) |
| CKD first confirmed by eGFR (not albuminuria) | 3863 (69.9) | 1931 (68.5) | 1932 (71.5) |
| Ever had an N18 (CKD) code | 2031 (36.8) | 953 (33.8) | 1078 (39.9) |
| By 3 years: progression | 621 (11.2) | 238 (8.4) | 383 (14.2) |
| By 3 years: death | 501 (9.1) | 241 (8.5) | 260 (9.6) |

### 3-year risk of progression by age

Standardised to the hospital mix, % (95% bootstrap CI), death as a competing event. The last column
shows the women − men difference when deaths are simply censored.

| Age | Women | Men | Women − men | Women − men, deaths censored |
|---|---|---|---|---|
| 45 | 6.9 (5.0 to 8.6) | 11.9 (8.4 to 15.7) | -4.9 (-9.3 to -1.2) | -4.9 (-9.4 to -1.1) |
| 55 | 7.2 (5.8 to 8.8) | 16.5 (14.0 to 18.7) | -9.3 (-11.8 to -6.4) | -9.6 (-12.2 to -6.6) |
| 65 | 9.3 (7.9 to 11.0) | 14.3 (12.3 to 16.7) | -5.1 (-7.8 to -2.1) | -5.6 (-8.4 to -2.5) |
| 75 | 10.0 (8.4 to 12.0) | 12.1 (10.1 to 14.5) | -2.0 (-5.0 to 0.5) | -2.7 (-6.0 to 0.1) |

Age at which the gap is largest:

| Method | Age | Gap (percentage points) | Bootstrap interval for that age |
|---|---|---|---|
| Death as a competing event (Aalen–Johansen) | 55 | -9.3 | 50 to 63 |
| Deaths censored (1 − Kaplan–Meier) | 56 | -9.6 | 51 to 83 |

### Hazard ratios, women vs men

Cause-specific Cox models with a sex × age interaction (p = 0.014 for progression, 0.36 for death).

| Age | Progression HR (95% CI) | Death HR (95% CI) |
|---|---|---|
| 45 | 0.58 (0.38 to 0.87) | 2.04 (0.65 to 6.37) |
| 55 | 0.41 (0.32 to 0.54) | 0.98 (0.67 to 1.43) |
| 65 | 0.62 (0.49 to 0.77) | 0.81 (0.64 to 1.02) |
| 75 | 0.79 (0.60 to 1.05) | 0.78 (0.61 to 1.01) |

### eGFR slopes

Annual change in eGFR, mL/min/1.73 m² per year (95% CI), from the mixed model.

| Age | Women | Men |
|---|---|---|
| 45 | -2.95 (-3.30 to -2.61) | -4.37 (-4.76 to -3.98) |
| 55 | -2.77 (-3.03 to -2.52) | -4.69 (-4.96 to -4.43) |
| 65 | -2.75 (-2.99 to -2.52) | -4.43 (-4.67 to -4.20) |
| 75 | -2.56 (-2.85 to -2.27) | -3.48 (-3.78 to -3.17) |

### Sensitivity analyses

3-year risk of progression at age 55, %.

| Analysis | Women | Men | Gap | Age of largest gap |
|---|---|---|---|---|
| Main analysis | 7.2 | 16.5 | -9.3 | 55 |
| 57% eGFR decline | 2.7 | 7.1 | -4.4 | 53 |
| Censored 1 year after last creatinine | 7.9 | 17.9 | -10.0 | 55 |
| Fine–Gray model | 7.2 | 16.4 | -9.3 | 55 |

All tables are in [`example_output/tables/`](example_output/tables/).

## Running the code

R 4.1 or later, with:

```r
install.packages(c("dplyr", "tidyr", "readr", "stringr", "ggplot2",
                   "patchwork", "survival", "lme4"))
```

Put the five export files in `data/raw/`, then from the project root (or after opening
`ckd-t2d-iran.Rproj` in RStudio):

```
Rscript run_all.R
```

It takes about a minute, most of it the bootstrap (`N_BOOT=20 Rscript run_all.R` for a quick
pass). Results go to `output/`. Last run with R 4.3.3, survival 3.5-8, dplyr 1.1.4, ggplot2 3.4.4,
patchwork 1.2.0 and lme4 1.1-35; patchwork needs to be 1.2 or newer.

## Notes and limitations

- Progression is only seen when someone has a creatinine test. Testing frequency differs between
  hospitals (hence the stratification) and may differ by age and sex. The lab-censoring sensitivity
  analysis is a partial check only.
- Censoring at the last creatinine would discard almost every death, because people stop having
  blood tests when they die; the sensitivity analysis censors one year after it instead.
- CKD-EPI includes a sex term. It cancels in a relative decline but not in the eGFR < 60 entry
  criterion or the eGFR < 15 component, so women and men enter the cohort at different creatinine
  levels.
- Follow-up reaches 1399–1400 (2020–2022), so COVID-19 deaths will be among the competing events.
  Ending follow-up in February 2020 (Bahman 1398) is a planned sensitivity analysis.
- The estimand is descriptive: the total difference between women and men at a given age, not
  adjusted for factors that may lie on the pathway (blood pressure, albuminuria, treatment).
- eGFR slopes describe people while they are alive and being tested; a joint longitudinal and
  survival model would handle deaths properly.

## References

- KDIGO 2024 Clinical Practice Guideline for the Evaluation and Management of Chronic Kidney Disease. *Kidney Int* 2024;105(4S):S117–S314. https://doi.org/10.1016/j.kint.2023.10.018
- Inker LA et al. New creatinine- and cystatin C–based equations to estimate GFR without race. *N Engl J Med* 2021;385:1737–49. https://doi.org/10.1056/NEJMoa2102953
- Levey AS et al. GFR decline as an end point for clinical trials in CKD. *Am J Kidney Dis* 2014;64:821–35. https://doi.org/10.1053/j.ajkd.2014.07.030
- Putter H, Fiocco M, Geskus RB. Tutorial in biostatistics: competing risks and multi-state models. *Stat Med* 2007;26:2389–430. https://doi.org/10.1002/sim.2712
- Austin PC, Lee DS, Fine JP. Introduction to the analysis of survival data in the presence of competing risks. *Circulation* 2016;133:601–9. https://doi.org/10.1161/CIRCULATIONAHA.115.017719
- Fine JP, Gray RJ. A proportional hazards model for the subdistribution of a competing risk. *J Am Stat Assoc* 1999;94:496–509. https://doi.org/10.1080/01621459.1999.10474144

## Author

Somayeh Ghasemi
