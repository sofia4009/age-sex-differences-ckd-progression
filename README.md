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
R/
  functions.R          Jalali date conversion, CKD-EPI 2021, "sustained" run finder, absolute risk
  01_build_cohort.R    cohort creation pipeline  -> data/derived/, output/tables/cohort_flow.csv
  02_analysis.R        analysis                  -> output/tables/, output/figures/
tests/
  check_cs_risk.R      checks cs_risk() against riskRegression::predictRisk()
example_output/        figures and tables from the simulated run shown below
run_all.R              runs both scripts in order
```

`data/` and `output/` are in `.gitignore`, so patient data and results from the real extract can't
end up on GitHub by accident.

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

I wrote `cs_risk()` (in `R/functions.R`) for the absolute risks because the package versions were
too slow to run 200 times inside the bootstrap. `tests/check_cs_risk.R` checks that it gives the same
numbers as `riskRegression::predictRisk()`.

## Example output

*Everything in this section comes from a simulated extract with the same layout as the hospital
files. Hospital codes, cities, patients and all numbers are made up. The simulation was loosely tuned
so that a few broad features fall within published ranges: eGFR declining by roughly 1–3 mL/min/1.73 m²
a year and a little faster in men ([SURDIAGENE](https://pubmed.ncbi.nlm.nih.gov/24773061/)), men having
higher risks of progression and of death ([CRIC](https://pmc.ncbi.nlm.nih.gov/articles/PMC6317604/)),
and mortality of about 3–4% a year. No particular age pattern in the sex difference was built in.
These numbers illustrate the pipeline and should not be read as findings.*

### Figures

![3-year risk of progression and of death before progression by age and sex, and the women minus men difference](example_output/figures/fig1_risk_by_age_and_sex.png)

<p>
<img src="example_output/figures/fig2_egfr_slopes.png" width="48%" alt="Annual eGFR change by age and sex">
<img src="example_output/figures/figS1_hospitals.png" width="48%" alt="Hazard ratio for progression, women vs men, by hospital">
</p>

### Cohort flow

| Step | Patients | Excluded |
|---|---|---|
| Patients in extract (any diabetes code) | 24,000 |  |
| Type 2 diabetes | 23,092 | 908 |
| CKD confirmed at any time | 10,338 | 12,754 |
| CKD first confirmed 1394-1397 (2015-2019) | 5,352 | 4,986 |
| Diabetes coded on or before index | 5,334 | 18 |
| Sex and date of birth recorded | 5,326 | 8 |
| Aged 18+ at index | 5,323 | 3 |
| No dialysis/transplant before index | 5,225 | 98 |
| Baseline eGFR available | 5,214 | 11 |
| Baseline eGFR >= 15 | 5,181 | 33 |
| Alive and under follow-up after index | 5,181 | 0 |

### Baseline characteristics

Median (IQR) or n (%). Full table: [`table1_baseline_by_sex.csv`](example_output/tables/table1_baseline_by_sex.csv).

|   | All | Women | Men |
|---|---|---|---|
| N | 5181 | 2712 | 2469 |
| Age, years | 62.1 (55.3-69.1) | 62.2 (55.5-69.2) | 62.1 (55.3-69.0) |
| Baseline eGFR, mL/min/1.73m2 | 54.3 (45.1-65.5) | 54.6 (45.5-66.4) | 53.9 (44.7-63.9) |
| eGFR category: G2 | 1126 (21.7) | 596 (22.0) | 530 (21.5) |
| eGFR category: G3a | 2338 (45.1) | 1225 (45.2) | 1113 (45.1) |
| eGFR category: G3b | 1055 (20.4) | 522 (19.2) | 533 (21.6) |
| eGFR category: G4 | 233 (4.5) | 131 (4.8) | 102 (4.1) |
| Albuminuria: A2 | 2377 (45.9) | 1257 (46.3) | 1120 (45.4) |
| Albuminuria: A3 | 329 (6.4) | 183 (6.7) | 146 (5.9) |
| Albuminuria: Not measured | 1186 (22.9) | 622 (22.9) | 564 (22.8) |
| HbA1c, % | 8.0 (7.0-9.0) | 8.0 (7.0-9.0) | 8.1 (7.0-9.1) |
| Hypertension | 3101 (59.9) | 1645 (60.7) | 1456 (59.0) |
| Cardiovascular disease | 1272 (24.6) | 596 (22.0) | 676 (27.4) |
| CKD first confirmed by eGFR (not albuminuria) | 3520 (67.9) | 1821 (67.1) | 1699 (68.8) |
| Ever had an N18 (CKD) code | 1645 (31.8) | 832 (30.7) | 813 (32.9) |
| By 3 years: progression | 296 (5.7) | 127 (4.7) | 169 (6.8) |
| By 3 years: death | 587 (11.3) | 261 (9.6) | 326 (13.2) |

### 3-year risk of progression by age

Standardised to the hospital mix, % (95% bootstrap CI), death as a competing event. The last column
shows the women − men difference when deaths are simply censored.

| Age | Women | Men | Women − men | Women − men, deaths censored |
|---|---|---|---|---|
| 45 | 2.9 (1.0 to 4.4) | 7.4 (5.2 to 9.3) | -4.5 (-7.2 to -2.0) | -4.6 (-7.5 to -2.1) |
| 55 | 4.1 (3.0 to 5.6) | 6.9 (5.5 to 8.6) | -2.8 (-4.9 to -1.1) | -3.1 (-5.3 to -1.3) |
| 65 | 5.2 (4.1 to 6.5) | 6.4 (5.1 to 7.8) | -1.2 (-3.0 to 0.9) | -1.5 (-3.3 to 0.8) |
| 75 | 5.8 (4.1 to 7.2) | 6.9 (5.2 to 8.3) | -1.1 (-3.5 to 0.7) | -1.6 (-4.6 to 0.6) |

Age at which the gap is largest (the wide bootstrap interval means the data do not pin down a peak):

| Method | Age | Gap (percentage points) | Bootstrap interval for that age |
|---|---|---|---|
| Death as a competing event (Aalen–Johansen) | 41 | -5 | 41 to 82 |
| Deaths censored (1 − Kaplan–Meier) | 41 | -5.1 | 41 to 82 |

### Hazard ratios, women vs men

Cause-specific Cox models with a sex × age interaction (p = 0.22 for progression, 0.6 for death).

| Age | Progression HR (95% CI) | Death HR (95% CI) |
|---|---|---|
| 45 | 0.38 (0.21 to 0.70) | 0.74 (0.33 to 1.67) |
| 55 | 0.57 (0.39 to 0.84) | 0.56 (0.39 to 0.80) |
| 65 | 0.78 (0.57 to 1.07) | 0.65 (0.53 to 0.81) |
| 75 | 0.80 (0.54 to 1.17) | 0.75 (0.60 to 0.95) |

### eGFR slopes

Annual change in eGFR, mL/min/1.73 m² per year (95% CI), from the mixed model.

| Age | Women | Men |
|---|---|---|
| 45 | -1.60 (-1.96 to -1.25) | -2.98 (-3.36 to -2.59) |
| 55 | -1.67 (-1.94 to -1.41) | -2.66 (-2.94 to -2.38) |
| 65 | -1.47 (-1.71 to -1.24) | -2.36 (-2.61 to -2.11) |
| 75 | -1.12 (-1.42 to -0.82) | -2.28 (-2.61 to -1.95) |

### Sensitivity analyses

3-year risk of progression at age 55, %.

| Analysis | Women | Men | Gap | Age of largest gap |
|---|---|---|---|---|
| Main analysis | 4.1 | 6.9 | -2.8 | 41 |
| 57% eGFR decline | 1.2 | 3.1 | -1.9 | 51 |
| Censored 1 year after last creatinine | 4.7 | 7.5 | -2.8 | 41 |
| Fine–Gray model | 4.1 | 6.9 | -2.8 | 41 |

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

Safiye Ghasemi
