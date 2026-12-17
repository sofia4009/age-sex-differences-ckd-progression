# Cohort creation
#
# Adults with type 2 diabetes whose CKD was first confirmed (KDIGO, > 3 months)
# between 1394/01/01 and 1397/12/29, followed for up to 3 years for kidney
# disease progression. Death before progression is a competing event.
#
# in : hospital exports in data/raw/ (file list below, columns in the README)
# out: data/derived/cohort.rds      one row per patient, baseline + outcomes
#      data/derived/egfr_long.rds   eGFR values during follow-up (slope models)
#      output/tables/cohort_flow.csv

library(dplyr)
library(tidyr)
library(readr)
library(stringr)

source("R/functions.R")

# ---- Settings ----
entry_start <- jalali_to_date("1394/01/01")   # 21 Mar 2015
entry_end   <- jalali_to_date("1397/12/29")   # 20 Mar 2019
horizon     <- round(3 * 365.25)              # follow-up, days
lookback    <- 365                            # window for baseline values, days
lab_grace   <- 365                            # sensitivity: censor this long after last creatinine

dir.create("data/derived", recursive = TRUE, showWarnings = FALSE)
dir.create("output/tables", recursive = TRUE, showWarnings = FALSE)

# Exports from the hospital information system (HIS), the laboratory system
# (LIS) and the civil registry death linkage, all sites stacked in one file each.
raw_files <- c(
  sites     = "hospital_sites.csv",         # hospital_id, city, extract_end
  patients  = "his_patients.csv",           # patient_id, hospital_id, sex, birth_date
  diagnoses = "his_diagnoses_icd10.csv",    # patient_id, hospital_id, dx_date, icd10
  labs      = "lis_lab_results.csv",        # patient_id, hospital_id, sample_date, test_name, result, unit
  deaths    = "civil_registry_deaths.csv"   # patient_id, death_date
)

read_raw <- function(what) {
  read_csv(file.path("data/raw", raw_files[[what]]), col_types = cols(.default = "c"))
}

hospitals <- read_raw("sites") |> mutate(extract_end = jalali_to_date(extract_end))
patients  <- read_raw("patients")
dx        <- read_raw("diagnoses")
labs_raw  <- read_raw("labs")
deaths    <- read_raw("deaths")

# ---- 1. Patients and deaths ----
# A linkage can return more than one record for a person: keep the earliest.
deaths <- deaths |>
  mutate(death_date = jalali_to_date(death_date)) |>
  filter(!is.na(death_date)) |>
  group_by(patient_id) |>
  summarise(death_date = min(death_date), .groups = "drop")

patients <- patients |>
  distinct() |>
  mutate(
    # accept the usual codings: F/M, Female/Male, 2/1
    sex = case_when(
      str_to_lower(sex) %in% c("f", "female", "2") ~ "female",
      str_to_lower(sex) %in% c("m", "male", "1")   ~ "male"
    ),
    birth_date = jalali_to_date(birth_date)
  ) |>
  left_join(deaths, by = "patient_id") |>
  left_join(hospitals, by = "hospital_id")

stopifnot(!anyDuplicated(patients$patient_id))

# ---- 2. Labs ----
labs <- labs_raw |>
  mutate(
    date = jalali_to_date(sample_date),
    name = str_to_lower(test_name),
    test = case_when(
      str_detect(name, "a1c")             ~ "hba1c",
      str_detect(name, "alb|acr")         ~ "uacr",
      str_detect(name, "creat") | name == "cr" ~ "creatinine"
    ),
    value = suppressWarnings(as.numeric(str_remove(result, "^[<>]\\s*"))),
    unit  = str_to_lower(str_remove_all(unit, "\\s"))
  )

# Labs differ in units (creatinine in mg/dL or umol/L, UACR in mg/g or mg/mmol).
# A missing unit is taken to be the one that site usually reports for that test.
usual_unit <- labs |>
  filter(!is.na(unit), !is.na(test)) |>
  count(hospital_id, test, unit) |>
  group_by(hospital_id, test) |>
  slice_max(n, n = 1, with_ties = FALSE) |>
  ungroup() |>
  select(hospital_id, test, usual_unit = unit)

labs <- labs |>
  left_join(usual_unit, by = c("hospital_id", "test")) |>
  mutate(
    unit = coalesce(unit, usual_unit),
    value = case_when(
      test == "creatinine" & str_detect(unit, "mol") ~ value / 88.4,  # -> mg/dL
      test == "uacr" & unit == "mg/mmol"             ~ value * 8.84,  # -> mg/g
      TRUE ~ value
    )
  ) |>
  filter(!is.na(date), !is.na(test), !is.na(value)) |>
  filter(case_when(
    test == "creatinine" ~ between(value, 0.2, 20),
    test == "uacr"       ~ between(value, 0, 10000),
    test == "hba1c"      ~ between(value, 3, 20)
  )) |>
  # same-day repeats are averaged (this also drops exact duplicates)
  group_by(patient_id, test, date) |>
  summarise(value = mean(value), .groups = "drop")

message("labs: ", nrow(labs_raw), " raw rows -> ", nrow(labs), " usable patient-test-days")

egfr <- labs |>
  filter(test == "creatinine") |>
  inner_join(select(patients, patient_id, sex, birth_date), by = "patient_id") |>
  filter(!is.na(sex), !is.na(birth_date)) |>
  mutate(egfr = egfr_ckdepi21(value, as.numeric(date - birth_date) / 365.25,
                              sex == "female")) |>
  select(patient_id, date, egfr)

uacr  <- labs |> filter(test == "uacr")  |> select(patient_id, date, uacr = value)
hba1c <- labs |> filter(test == "hba1c") |> select(patient_id, date, hba1c = value)

# ---- 3. Diagnoses ----
dx <- dx |>
  distinct() |>
  mutate(dx_date = jalali_to_date(dx_date), icd3 = str_sub(icd10, 1, 3))

# Plenty of people carry both E10 and E11 codes. Go with whichever is coded
# more often (ties -> type 2).
dm_type <- dx |>
  filter(icd3 %in% c("E10", "E11")) |>
  group_by(patient_id) |>
  summarise(n_e10 = sum(icd3 == "E10"), n_e11 = sum(icd3 == "E11"), .groups = "drop") |>
  mutate(t2d = n_e11 > 0 & n_e11 >= n_e10)

first_e11 <- dx |>
  filter(icd3 == "E11") |>
  group_by(patient_id) |>
  summarise(first_e11 = min(dx_date), .groups = "drop")

# kidney replacement therapy: ESKD, dialysis, transplant
krt_dx <- dx |>
  filter(str_detect(icd10, "^(N18\\.6|Z49|Z99\\.2|Z94\\.0)")) |>
  select(patient_id, krt_date = dx_date)

# ---- 4. CKD confirmation -> index date ----
# eGFR < 60 or UACR >= 30 mg/g on consecutive tests spanning >= 90 days, with
# no normal result in between. Markers checked separately; index = whichever
# confirms first. Index is the confirming test, not the first abnormal one,
# so nobody is counted as having CKD before we could know it.
ckd <- bind_rows(
  first_sustained(egfr, egfr < 60, 90)  |> mutate(marker = "eGFR"),
  first_sustained(uacr, uacr >= 30, 90) |> mutate(marker = "albuminuria")
) |>
  arrange(patient_id, confirmed) |>
  group_by(patient_id) |>
  summarise(index_date = first(confirmed), ckd_marker = first(marker), .groups = "drop")

prior_krt <- krt_dx |>
  inner_join(ckd, by = "patient_id") |>
  filter(krt_date <= index_date) |>
  distinct(patient_id)

baseline_egfr <- egfr |>
  inner_join(select(ckd, patient_id, index_date), by = "patient_id") |>
  filter(date <= index_date, date > index_date - lookback) |>
  group_by(patient_id) |>
  # median over the past year rather than the index value alone - less
  # sensitive to a single bad result
  summarise(bl_egfr = median(egfr), n_bl_egfr = n(), .groups = "drop")

# ---- 5. Eligibility, step by step ----
flow <- list()
log_step <- function(df, label) {
  flow[[length(flow) + 1]] <<- tibble(step = label, n = n_distinct(df$patient_id))
  df
}

cohort <- patients |>
  log_step("Patients in extract (any diabetes code)") |>
  semi_join(filter(dm_type, t2d), by = "patient_id") |>
  log_step("Type 2 diabetes") |>
  inner_join(ckd, by = "patient_id") |>
  log_step("CKD confirmed at any time") |>
  filter(index_date >= entry_start, index_date <= entry_end) |>
  log_step("CKD first confirmed 1394-1397 (2015-2019)") |>
  left_join(first_e11, by = "patient_id") |>
  filter(first_e11 <= index_date) |>
  log_step("Diabetes coded on or before index") |>
  filter(!is.na(sex), !is.na(birth_date)) |>
  log_step("Sex and date of birth recorded") |>
  mutate(age = as.numeric(index_date - birth_date) / 365.25) |>
  filter(age >= 18) |>
  log_step("Aged 18+ at index") |>
  anti_join(prior_krt, by = "patient_id") |>
  log_step("No dialysis/transplant before index") |>
  inner_join(baseline_egfr, by = "patient_id") |>
  log_step("Baseline eGFR available") |>
  filter(bl_egfr >= 15) |>
  log_step("Baseline eGFR >= 15") |>
  filter(is.na(death_date) | death_date > index_date, extract_end > index_date) |>
  log_step("Alive and under follow-up after index")

flow <- bind_rows(flow) |> mutate(excluded = lag(n) - n)
print(flow, n = Inf)

# ---- 6. Baseline characteristics ----
latest_before <- function(df, var) {
  df |>
    inner_join(select(cohort, patient_id, index_date), by = "patient_id") |>
    filter(date <= index_date, date > index_date - lookback) |>
    group_by(patient_id) |>
    slice_max(date, n = 1, with_ties = FALSE) |>
    ungroup() |>
    select(patient_id, {{ var }})
}

history <- dx |>
  inner_join(select(cohort, patient_id, index_date), by = "patient_id") |>
  group_by(patient_id) |>
  summarise(
    hypertension = any(icd3 %in% paste0("I", 10:15) & dx_date <= index_date),
    cvd = any(icd3 %in% c(paste0("I", 20:25), "I50", paste0("I", 60:69)) &
                dx_date <= index_date),
    ckd_coded = any(icd3 == "N18"),   # descriptive only: how often CKD gets coded
    .groups = "drop"
  )

cohort <- cohort |>
  left_join(latest_before(uacr, uacr), by = "patient_id") |>
  left_join(latest_before(hba1c, hba1c), by = "patient_id") |>
  left_join(history, by = "patient_id") |>
  mutate(
    sex = factor(sex, levels = c("male", "female")),
    egfr_cat = factor(egfr_category(bl_egfr), levels = c("G1", "G2", "G3a", "G3b", "G4")),
    uacr_cat = factor(coalesce(as.character(uacr_category(uacr)), "Not measured"),
                      levels = c("A1", "A2", "A3", "Not measured")),
    across(c(hypertension, cvd, ckd_coded), \(x) coalesce(x, FALSE))
  )

# ---- 7. Outcomes ----
# Progression = sustained >= 40% eGFR decline from baseline, or kidney failure
# (sustained eGFR < 15, or a dialysis/transplant code), whichever is first.
# Sustained = consecutive low values spanning >= 28 days. The run must start
# within the 3 years; the confirming test is allowed up to 90 days later.
# Deaths come from the registry link, so they are captured even after lab
# follow-up stops. Censoring at the last creatinine would throw nearly all of
# them away (people stop having bloods because they died), so the sensitivity
# analysis censors one year after the last creatinine instead.
krt_first <- krt_dx |>
  inner_join(select(cohort, patient_id, index_date), by = "patient_id") |>
  filter(krt_date > index_date) |>
  group_by(patient_id) |>
  summarise(krt_date = min(krt_date), .groups = "drop")

derive_outcome <- function(cohort, drop = 0.40, lab_censoring = FALSE) {
  fu <- egfr |>
    inner_join(select(cohort, patient_id, index_date, bl_egfr), by = "patient_id") |>
    filter(date > index_date, date <= index_date + horizon + 90)

  decline <- first_sustained(fu, egfr <= (1 - drop) * bl_egfr, 28) |>
    select(patient_id, decline_date = run_start)
  kf <- first_sustained(fu, egfr < 15, 28) |>
    select(patient_id, kf_date = run_start)
  last_egfr <- fu |>
    filter(date <= index_date + horizon) |>
    group_by(patient_id) |>
    summarise(last_egfr = max(date), .groups = "drop")

  cohort |>
    select(patient_id, index_date, death_date, extract_end) |>
    left_join(decline, by = "patient_id") |>
    left_join(kf, by = "patient_id") |>
    left_join(krt_first, by = "patient_id") |>
    left_join(last_egfr, by = "patient_id") |>
    mutate(
      prog_date = pmin(decline_date, kf_date, krt_date, na.rm = TRUE),
      fu_end = pmin(index_date + horizon, extract_end),
      fu_end = if (lab_censoring) {
        pmin(fu_end, coalesce(last_egfr, index_date) + lab_grace)
      } else fu_end,
      status = case_when(
        !is.na(prog_date) & prog_date <= fu_end &
          (is.na(death_date) | prog_date <= death_date) ~ "progression",
        !is.na(death_date) & death_date <= fu_end ~ "death",
        TRUE ~ "censored"
      ),
      prog_type = case_when(
        status != "progression" ~ NA_character_,
        prog_date == krt_date ~ "dialysis/transplant",
        prog_date == kf_date  ~ "eGFR < 15",
        TRUE ~ "40% decline"
      ),
      end_date = case_when(status == "progression" ~ prog_date,
                           status == "death" ~ death_date,
                           TRUE ~ fu_end),
      time = as.numeric(end_date - index_date) / 365.25,
      status = factor(status, levels = c("censored", "progression", "death"))
    ) |>
    select(patient_id, time, status, prog_type)
}

out_main <- derive_outcome(cohort)
out_57   <- derive_outcome(cohort, drop = 0.57) |>    # ~ doubling of creatinine
  select(patient_id, time_57 = time, status_57 = status)
out_ll   <- derive_outcome(cohort, lab_censoring = TRUE) |>
  select(patient_id, time_ll = time, status_ll = status)

cohort <- cohort |>
  left_join(out_main, by = "patient_id") |>
  left_join(out_57, by = "patient_id") |>
  left_join(out_ll, by = "patient_id") |>
  select(patient_id, hospital_id, city, sex, age, index_date, ckd_marker,
         bl_egfr, n_bl_egfr, egfr_cat, uacr, uacr_cat, hba1c, hypertension, cvd,
         ckd_coded, time, status, prog_type, time_57, status_57, time_ll, status_ll)

stopifnot(!anyDuplicated(cohort$patient_id), all(cohort$time > 0))

# ---- 8. Repeated eGFR for slope models ----
# Index to end of follow-up; nothing after dialysis/transplant starts.
egfr_long <- egfr |>
  inner_join(select(cohort, patient_id, hospital_id, sex, age, index_date), by = "patient_id") |>
  left_join(select(patients, patient_id, death_date, extract_end), by = "patient_id") |>
  left_join(krt_first, by = "patient_id") |>
  filter(date >= index_date,
         date <= pmin(index_date + horizon, extract_end, death_date, krt_date, na.rm = TRUE)) |>
  mutate(years = as.numeric(date - index_date) / 365.25) |>
  select(patient_id, hospital_id, sex, age, years, egfr)

# ---- Save ----
saveRDS(cohort, "data/derived/cohort.rds")
saveRDS(egfr_long, "data/derived/egfr_long.rds")
write_csv(flow, "output/tables/cohort_flow.csv")

cohort |> count(sex, status) |> print()
message(nrow(cohort), " patients in the cohort; ",
        nrow(egfr_long), " eGFR values in follow-up")
