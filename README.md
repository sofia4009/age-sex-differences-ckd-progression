# Age and sex differences in CKD progression in type 2 diabetes across 11 Iranian hospitals

R code for a multicentre cohort study built from routine hospital records: adults with type 2
diabetes and confirmed chronic kidney disease (CKD), followed for three years for kidney disease
progression, with death before progression treated as a competing event.

> **Data availability.** The hospital data used in this project are not publicly available and
> are not part of this repository. What is here is part of my implementation: the pipeline that
> builds the cohort from the hospital exports, and the analysis. The output shown under
> [Output from a test run](#output-from-a-test-run) comes from a synthetic extract in the same
> format and is not a study result.

## Background and research question

Among adults with type 2 diabetes and confirmed CKD:

1. How does the risk of kidney disease progression differ between women and men across the age
   range?
2. At what ages is the absolute gap between women and men largest?
3. How does accounting for death before progression change that picture?

Most Iranian work on diabetes and kidney disease has looked at who develops CKD. I wanted to look at
what happens after that: once CKD is confirmed, who gets worse, and how quickly. Hospital records
already hold repeated creatinine and albuminuria results, which makes this possible, and I report
estimates for each age rather than adjusting age away.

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
ckd-t2d-iran/
├── R/
│   ├── functions.R            # Jalali dates, CKD-EPI 2021, "sustained" run finder, absolute risk
│   ├── 01_build_cohort.R      # cohort creation -> data/derived/, output/tables/cohort_flow.csv
│   └── 02_analysis.R          # analysis -> output/tables/, output/figures/
├── tests/
│   └── check_cs_risk.R        # checks cs_risk() against riskRegression::predictRisk()
├── example_output/
│   ├── figures/               # figures from the test run
│   └── tables/                # tables from the test run
├── data/                      # not on GitHub (.gitignore)
│   ├── raw/                   # the five hospital CSV extracts go here
│   └── derived/               # cohort.rds, egfr_long.rds
├── output/                    # not on GitHub (.gitignore)
├── run_all.R                  # runs both scripts in order
├── ckd-t2d-iran.Rproj
├── .gitignore
└── README.md
```

`data/` and `output/` are in `.gitignore`, so patient data and results from the real extract can't
end up on GitHub by accident.

## Input data

One CSV per source, all hospitals stacked, placed in `data/raw/`. Dates are Solar Hijri (Jalali)
strings such as `1396/04/18`. Patient IDs are unique across hospitals.

| File | Source | One row per |
|:--|:--|:--|
| `hospital_sites.csv` | Study team | Hospital |
| `his_patients.csv` | Hospital information system | Patient |
| `his_diagnoses_icd10.csv` | Hospital information system | Coded diagnosis |
| `lis_lab_results.csv` | Laboratory information system | Lab result |
| `civil_registry_deaths.csv` | Civil registry linkage | Death |

Columns in each file:

| File | Column | Content |
|:--|:--|:--|
| `hospital_sites.csv` | `hospital_id` | Hospital code |
| | `city` | City |
| | `extract_end` | Last date covered by the extract |
| `his_patients.csv` | `patient_id` | Patient ID |
| | `hospital_id` | Hospital code |
| | `sex` | Sex |
| | `birth_date` | Date of birth (Jalali) |
| `his_diagnoses_icd10.csv` | `patient_id` | Patient ID |
| | `hospital_id` | Hospital code |
| | `dx_date` | Diagnosis date (Jalali) |
| | `icd10` | ICD-10 code |
| `lis_lab_results.csv` | `patient_id` | Patient ID |
| | `hospital_id` | Hospital code |
| | `sample_date` | Sample date (Jalali) |
| | `test_name` | Test name (creatinine, UACR, HbA1c) |
| | `result` | Result, as text |
| | `unit` | Unit |
| `civil_registry_deaths.csv` | `patient_id` | Patient ID |
| | `death_date` | Date of death (Jalali) |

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

I wrote `cs_risk()` (in `R/functions.R`) for the absolute risks because the package versions were
too slow to run 200 times inside the bootstrap. `tests/check_cs_risk.R` checks that it gives the same
numbers as `riskRegression::predictRisk()`.

## Output from a test run

*Produced by running the pipeline on a synthetic extract in the same format as the hospital files,
since the hospital data cannot be shared. The numbers show what the code outputs; they are not study
results.*

![3-year risk of progression and of death before progression by age and sex, and the women minus men difference](example_output/figures/fig1_risk_by_age_and_sex.png)

3-year risk of progression, % (95% bootstrap CI), standardised to the hospital mix, with death as a
competing event:

| Age | Women | Men | Women − men | Women − men, deaths censored |
|---|---|---|---|---|
| 45 | 2.9 (1.0 to 4.4) | 7.4 (5.2 to 9.3) | -4.5 (-7.2 to -2.0) | -4.6 (-7.5 to -2.1) |
| 55 | 4.1 (3.0 to 5.6) | 6.9 (5.5 to 8.6) | -2.8 (-4.9 to -1.1) | -3.1 (-5.3 to -1.3) |
| 65 | 5.2 (4.1 to 6.5) | 6.4 (5.1 to 7.8) | -1.2 (-3.0 to 0.9) | -1.5 (-3.3 to 0.8) |
| 75 | 5.8 (4.1 to 7.2) | 6.9 (5.2 to 8.3) | -1.1 (-3.5 to 0.7) | -1.6 (-4.6 to 0.6) |

The other figures (eGFR slopes, hospital-level hazard ratios) and tables (cohort flow, baseline
characteristics, hazard ratios, sensitivity analyses) are in
[`example_output/`](example_output/).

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

Safiye Ghasemi
