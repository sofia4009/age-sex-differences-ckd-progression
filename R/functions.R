# Helpers shared by the cohort and analysis scripts.

# ---- Jalali dates ----
# Hospital exports carry Solar Hijri (Jalali) dates as strings, e.g.
# "1398/05/12"; "-" as a separator is accepted too.
# Leap years follow the arithmetic 33-year cycle, which agrees with the
# official calendar for the recent decades we need (1395, 1399, 1403 are leap).
# Older birth dates may be a day out, which doesn't matter here.
# 1 Farvardin 1300 = 21 March 1921.

jalali_leap <- function(y) (y %% 33) %in% c(1, 5, 9, 13, 17, 22, 26, 30)

jy_years <- 1250:1499
jy_start <- cumsum(c(0, 365 + jalali_leap(head(jy_years, -1))))
jy_start <- jy_start - jy_start[jy_years == 1300]   # days from 1 Farvardin 1300
names(jy_start) <- jy_years

jalali_to_date <- function(x) {
  p <- stringr::str_match(x, "^\\s*(\\d{4})[/-](\\d{1,2})[/-](\\d{1,2})\\s*$")
  y <- as.integer(p[, 2])
  m <- as.integer(p[, 3])
  d <- as.integer(p[, 4])
  month_len <- ifelse(m <= 6, 31, ifelse(m <= 11, 30, 29 + jalali_leap(y)))
  ok <- !is.na(y) & y >= 1250 & y <= 1499 & m %in% 1:12 & d >= 1 & d <= month_len
  ok[is.na(ok)] <- FALSE
  doy <- ifelse(m <= 6, (m - 1) * 31, 186 + (m - 7) * 30) + d - 1
  out <- as.Date("1921-03-21") + unname(jy_start[as.character(y)]) + doy
  out[!ok] <- NA
  out
}

# quick checks against known Nowruz dates
stopifnot(
  jalali_to_date("1399/01/01") == as.Date("2020-03-20"),
  jalali_to_date("1400/01/01") == as.Date("2021-03-21"),
  jalali_to_date("1403/12/30") == as.Date("2025-03-20"),
  is.na(jalali_to_date("1398/12/30"))   # 1398 is not a leap year
)

# ---- Kidney function ----
# CKD-EPI 2021 creatinine equation (no race term). scr in mg/dL, age in years.
egfr_ckdepi21 <- function(scr, age, female) {
  k <- ifelse(female, 0.7, 0.9)
  a <- ifelse(female, -0.241, -0.302)
  142 * pmin(scr / k, 1)^a * pmax(scr / k, 1)^-1.2 * 0.9938^age *
    ifelse(female, 1.012, 1)
}

egfr_category <- function(egfr) {
  cut(egfr, c(-Inf, 15, 30, 45, 60, 90, Inf), right = FALSE,
      labels = c("G5", "G4", "G3b", "G3a", "G2", "G1"))
}

uacr_category <- function(uacr) {
  cut(uacr, c(-Inf, 30, 300, Inf), right = FALSE, labels = c("A1", "A2", "A3"))
}

# ---- Absolute risk from two cause-specific Cox models ----
# For each row of `newdata`: risk of progression and of death-before-progression
# by time t (Aalen-Johansen product over the two hazards), plus the "naive"
# risk you get by treating deaths as censored, 1 - prod(1 - dH_prog).
# Both models stratified by hospital_id. Gives the same numbers as
# riskRegression::predictRisk(CSC(...), product.limit = TRUE) but is quick
# enough to sit inside a bootstrap.
cs_risk <- function(fit_prog, fit_death, newdata, t) {
  r1 <- exp(predict(fit_prog,  newdata = newdata, type = "lp", reference = "zero"))
  r2 <- exp(predict(fit_death, newdata = newdata, type = "lp", reference = "zero"))
  # basehaz() moans about the interaction because it builds a curve at the
  # covariate means first; with centered = FALSE we get the zero-covariate
  # baseline, which is what we want
  H1 <- suppressWarnings(survival::basehaz(fit_prog,  centered = FALSE))
  H2 <- suppressWarnings(survival::basehaz(fit_death, centered = FALSE))

  out <- matrix(NA_real_, nrow(newdata), 3, dimnames = list(NULL, c("naive", "prog", "death")))
  for (h in unique(newdata$hospital_id)) {
    rows <- which(newdata$hospital_id == h)
    a <- H1[H1$strata == h, ]
    b <- H2[H2$strata == h, ]
    tt <- sort(unique(c(a$time, b$time)))
    tt <- tt[tt <= t]
    # hazard increments at each event time (rows) for each profile (columns)
    d1 <- outer(diff(c(0, stepfun(a$time, c(0, a$hazard))(tt))), r1[rows])
    d2 <- outer(diff(c(0, stepfun(b$time, c(0, b$hazard))(tt))), r2[rows])
    s <- matrix(apply(1 - d1 - d2, 2, cumprod), nrow = length(tt))
    s_prev <- rbind(1, s[-length(tt), , drop = FALSE])   # event-free just before each time
    out[rows, "prog"]  <- colSums(s_prev * d1)
    out[rows, "death"] <- colSums(s_prev * d2)
    out[rows, "naive"] <- 1 - apply(1 - d1, 2, prod)
  }
  out
}

# ---- Sustained abnormalities ----
# Finds, per patient, the first run of consecutive measurements meeting `flag`
# that lasts at least `min_days` (no normal value in between).
# Returns the date the run started and the date it was confirmed.
# Used for KDIGO chronicity (90 days) and for sustained eGFR decline (28 days).
# `df` needs patient_id and date.
first_sustained <- function(df, flag, min_days) {
  df |>
    dplyr::mutate(flag = {{ flag }}) |>
    dplyr::filter(!is.na(flag)) |>
    dplyr::arrange(patient_id, date) |>
    dplyr::group_by(patient_id) |>
    dplyr::mutate(run = cumsum(flag != dplyr::lag(flag, default = FALSE))) |>
    dplyr::filter(flag) |>
    dplyr::group_by(patient_id, run) |>
    dplyr::mutate(run_start = dplyr::first(date)) |>
    dplyr::filter(as.numeric(date - run_start) >= min_days) |>
    dplyr::group_by(patient_id) |>
    dplyr::summarise(run_start = dplyr::first(run_start),
                     confirmed = dplyr::first(date), .groups = "drop")
}
