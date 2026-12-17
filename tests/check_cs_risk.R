# Checks cs_risk() against riskRegression::predictRisk on the derived cohort.
# Not part of the pipeline; needs riskRegression and prodlim installed.
# Run after R/01_build_cohort.R:  Rscript tests/check_cs_risk.R

library(dplyr)
library(survival)
library(splines)
library(riskRegression)
library(prodlim)

source("R/functions.R")

cohort <- readRDS("data/derived/cohort.rds") |>
  mutate(event = as.integer(status) - 1L)   # 0 censored, 1 progression, 2 death

# CSC() is happier with plain columns than with ns() inside the formula
knots <- quantile(cohort$age, c(1/3, 2/3))
bounds <- range(cohort$age)
add_basis <- function(d) {
  b <- ns(d$age, knots = knots, Boundary.knots = bounds)
  mutate(d, a1 = b[, 1], a2 = b[, 2], a3 = b[, 3])
}
cohort <- add_basis(cohort)

f_prog  <- coxph(Surv(time, event == 1) ~ sex * (a1 + a2 + a3) + strata(hospital_id), data = cohort)
f_death <- coxph(Surv(time, event == 2) ~ sex * (a1 + a2 + a3) + strata(hospital_id), data = cohort)
csc <- CSC(Hist(time, event) ~ sex * (a1 + a2 + a3) + strata(hospital_id), data = cohort)

profiles <- tibble(
  age = c(45, 55, 62, 75, 82),
  sex = factor(c("female", "male", "male", "female", "male"), levels = levels(cohort$sex)),
  hospital_id = rep(sort(unique(cohort$hospital_id)), length.out = 5)
) |>
  add_basis()

ours <- cs_risk(f_prog, f_death, profiles, t = 3)
theirs_prog  <- predictRisk(csc, newdata = profiles, times = 3, cause = 1, product.limit = TRUE)
theirs_death <- predictRisk(csc, newdata = profiles, times = 3, cause = 2, product.limit = TRUE)

print(round(cbind(ours, rr_prog = theirs_prog[, 1], rr_death = theirs_death[, 1]), 4))
stopifnot(
  isTRUE(all.equal(unname(ours[, "prog"]),  unname(theirs_prog[, 1]),  tolerance = 1e-6)),
  isTRUE(all.equal(unname(ours[, "death"]), unname(theirs_death[, 1]), tolerance = 1e-6))
)
message("cs_risk() matches riskRegression")
