# Analysis
#
# Question: in adults with T2D and confirmed CKD, how does the 3-year risk of
# kidney disease progression differ between women and men across age, where
# is the absolute gap largest, and what changes once death before
# progression is accounted for?
#
#   1. Baseline table by sex
#   2. Crude 3-year risks by age band: 1 - KM (deaths censored) vs
#      Aalen-Johansen (death as a competing event)
#   3. Cause-specific Cox models for progression and for death, sex x age
#      spline interaction, stratified by hospital
#   4. Age-specific 3-year risks for women and men, standardised to the
#      cohort's hospital mix, and the women - men difference
#   5. Bootstrap CIs (patients resampled within hospital)
#   6. eGFR slopes from the repeated measurements (mixed model)
#   7. Hospital-by-hospital sex HRs
#   8. Sensitivity analyses
#
# in : data/derived/cohort.rds, data/derived/egfr_long.rds
# out: output/tables/*.csv, output/figures/*.png

library(dplyr)
library(tidyr)
library(readr)
library(ggplot2)
library(patchwork)
library(survival)
library(splines)
library(lme4)

source("R/functions.R")

cohort    <- readRDS("data/derived/cohort.rds")
egfr_long <- readRDS("data/derived/egfr_long.rds")

dir.create("output/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("output/figures", recursive = TRUE, showWarnings = FALSE)

t_star <- 3      # years
n_boot <- as.integer(Sys.getenv("N_BOOT", 200))   # ~1 min; N_BOOT=20 for a quick run
set.seed(1403)

# Put at the top of every figure caption. Empty for the hospital extract; for a
# test run on made-up data, e.g. DATA_NOTE="Simulated data, not study results."
data_note <- Sys.getenv("DATA_NOTE")
cap <- function(...) {
  txt <- paste0(...)
  if (nzchar(data_note)) paste0(data_note, "\n", txt) else txt
}

# only report ages with decent support: 2.5th to 97.5th percentile
ages <- seq(ceiling(quantile(cohort$age, 0.025)), floor(quantile(cohort$age, 0.975)))

# age spline with fixed knots, so every bootstrap refit uses the same basis
age_knots  <- quantile(cohort$age, c(1/3, 2/3))
age_bounds <- range(cohort$age)
age_ns <- function(x) ns(x, knots = age_knots, Boundary.knots = age_bounds)

cohort <- cohort |>
  mutate(age_band = cut(age, c(-Inf, 50, 60, 70, 80, Inf), right = FALSE,
                        labels = c("<50", "50-59", "60-69", "70-79", "80+")))

pct    <- function(x, digits = 1) formatC(100 * x, format = "f", digits = digits)
fmt_ci <- function(est, lo, hi) paste0(pct(est), " (", pct(lo), " to ", pct(hi), ")")

# ---- 1. Baseline characteristics by sex ----
med_iqr <- function(x) {
  q <- quantile(x, c(0.5, 0.25, 0.75), na.rm = TRUE)
  sprintf("%.1f (%.1f-%.1f)", q[1], q[2], q[3])
}
n_pct <- function(x) sprintf("%d (%.1f)", sum(x, na.rm = TRUE), 100 * mean(x, na.rm = TRUE))
by_level <- function(x, label) {
  tibble(variable = paste0(label, ": ", levels(x)),
         value = vapply(levels(x), \(l) n_pct(x == l), character(1)))
}

describe <- function(d) {
  bind_rows(
    tibble(variable = "N", value = format(nrow(d))),
    tibble(variable = "Age, years", value = med_iqr(d$age)),
    by_level(d$age_band, "Age group"),
    by_level(factor(d$city), "City"),
    tibble(variable = "Baseline eGFR, mL/min/1.73m2", value = med_iqr(d$bl_egfr)),
    by_level(d$egfr_cat, "eGFR category"),
    by_level(d$uacr_cat, "Albuminuria"),
    tibble(variable = "HbA1c, %", value = med_iqr(d$hba1c)),
    tibble(variable = "HbA1c not measured", value = n_pct(is.na(d$hba1c))),
    tibble(variable = "Hypertension", value = n_pct(d$hypertension)),
    tibble(variable = "Cardiovascular disease", value = n_pct(d$cvd)),
    tibble(variable = "CKD first confirmed by eGFR (not albuminuria)",
           value = n_pct(d$ckd_marker == "eGFR")),
    tibble(variable = "Ever had an N18 (CKD) code", value = n_pct(d$ckd_coded)),
    by_level(d$status, "By 3 years")
  )
}

table1 <- bind_rows(
  describe(cohort) |> mutate(group = "All"),
  describe(filter(cohort, sex == "female")) |> mutate(group = "Women"),
  describe(filter(cohort, sex == "male")) |> mutate(group = "Men")
) |>
  pivot_wider(names_from = group, values_from = value)

write_csv(table1, "output/tables/table1_baseline_by_sex.csv")

# ---- 2. Crude risks by age band ----
# 1 - KM treats a death as censoring, i.e. as if that person could still have
# progressed afterwards. Aalen-Johansen takes them out of the risk set for good.
crude <- cohort |>
  group_by(age_band, sex) |>
  group_modify(\(d, g) {
    s_km <- summary(survfit(Surv(time, status == "progression") ~ 1, data = d),
                    times = t_star, extend = TRUE)
    s_aj <- summary(survfit(Surv(time, status) ~ 1, data = d), times = t_star, extend = TRUE)
    tibble(n = nrow(d),
           progressions = sum(d$status == "progression"),
           deaths = sum(d$status == "death"),
           naive = 1 - s_km$surv, naive_lo = 1 - s_km$upper, naive_hi = 1 - s_km$lower,
           aj = s_aj$pstate[, 2], aj_lo = s_aj$lower[, 2], aj_hi = s_aj$upper[, 2],
           death = s_aj$pstate[, 3], death_lo = s_aj$lower[, 3], death_hi = s_aj$upper[, 3])
  }) |>
  ungroup()

crude |>
  transmute(age_band, sex, n, progressions, deaths,
            `Progression, deaths censored (%)` = fmt_ci(naive, naive_lo, naive_hi),
            `Progression, death competing (%)` = fmt_ci(aj, aj_lo, aj_hi),
            `Death before progression (%)`     = fmt_ci(death, death_lo, death_hi)) |>
  write_csv("output/tables/table2_crude_risk_by_age_band.csv")

# ---- 3. Cause-specific Cox models ----
fit_models <- function(d) {
  list(
    prog  = coxph(Surv(time, status == "progression") ~ sex * age_ns(age) + strata(hospital_id), data = d),
    death = coxph(Surv(time, status == "death")       ~ sex * age_ns(age) + strata(hospital_id), data = d)
  )
}
fits <- fit_models(cohort)

# Does the sex difference change with age? LR test of the interaction.
lr_interaction <- function(fit, event) {
  f0 <- coxph(as.formula(paste0("Surv(time, status == '", event,
                                "') ~ sex + age_ns(age) + strata(hospital_id)")),
              data = cohort)
  anova(f0, fit)[["Pr(>|Chi|)"]][2]
}
p_int <- c(prog = lr_interaction(fits$prog, "progression"),
           death = lr_interaction(fits$death, "death"))

# Cause-specific HR women vs men at a few ages: exp(b_female + b_int * ns(age))
sex_hr_at <- function(fit, at) {
  b <- coef(fit)
  V <- vcov(fit)
  basis <- age_ns(at)
  L <- cbind(1, matrix(0, length(at), ncol(basis)), basis)  # female, age terms, interaction
  stopifnot(ncol(L) == length(b))
  est <- drop(L %*% b)
  se  <- sqrt(rowSums((L %*% V) * L))
  tibble(age = at, hr = exp(est), lo = exp(est - 1.96 * se), hi = exp(est + 1.96 * se))
}

hr_ages <- c(45, 55, 65, 75)
sex_hr <- bind_rows(
  sex_hr_at(fits$prog,  hr_ages) |> mutate(outcome = "progression", p_interaction = p_int[["prog"]]),
  sex_hr_at(fits$death, hr_ages) |> mutate(outcome = "death",       p_interaction = p_int[["death"]])
)
sex_hr |>
  transmute(outcome, age, `HR women vs men (95% CI)` = sprintf("%.2f (%.2f to %.2f)", hr, lo, hi),
            p_interaction = signif(p_interaction, 2)) |>
  write_csv("output/tables/table4_cause_specific_hr_by_age.csv")

# ---- 4. Standardised risks by age and sex ----
# Predict in every hospital and average with the cohort's hospital mix, so the
# curves describe the 11-hospital population rather than one reference site.
hosp_w <- cohort |> count(hospital_id) |> mutate(w = n / sum(n)) |> select(-n)

grid <- expand_grid(age = ages,
                    sex = factor(c("female", "male"), levels = levels(cohort$sex)),
                    hospital_id = hosp_w$hospital_id)

risk_curves <- function(fits) {
  r <- cs_risk(fits$prog, fits$death, grid, t_star)
  grid |>
    mutate(naive = r[, "naive"], prog = r[, "prog"], death = r[, "death"]) |>
    left_join(hosp_w, by = "hospital_id") |>
    group_by(age, sex) |>
    summarise(across(c(naive, prog, death), \(x) sum(x * w)), .groups = "drop")
}

# women minus men, for the two ways of counting
sex_gap <- function(curves) {
  curves |>
    pivot_wider(id_cols = age, names_from = sex, values_from = c(naive, prog, death)) |>
    transmute(age,
              gap_naive = naive_female - naive_male,
              gap_aj    = prog_female - prog_male)
}

curves <- risk_curves(fits)
gaps   <- sex_gap(curves)

# ---- 5. Bootstrap ----
# Resample patients within hospital, refit both models, redo the curves.
boot <- lapply(seq_len(n_boot), \(i) {
  if (i %% 50 == 0) message("bootstrap ", i, "/", n_boot)
  d <- cohort |> group_by(hospital_id) |> slice_sample(prop = 1, replace = TRUE) |> ungroup()
  risk_curves(fit_models(d)) |> mutate(rep = i)
}) |>
  bind_rows()

lo <- \(x) quantile(x, 0.025)
hi <- \(x) quantile(x, 0.975)

curves_ci <- boot |>
  group_by(age, sex) |>
  summarise(across(c(naive, prog, death), list(lo = lo, hi = hi)), .groups = "drop") |>
  right_join(curves, by = c("age", "sex"))

boot_gaps <- boot |> group_by(rep) |> group_modify(\(d, g) sex_gap(d)) |> ungroup()

gaps_ci <- boot_gaps |>
  group_by(age) |>
  summarise(across(c(gap_naive, gap_aj), list(lo = lo, hi = hi)), .groups = "drop") |>
  right_join(gaps, by = "age")

# Where is the gap largest? Point estimate plus the spread of that age over
# the bootstrap - the location of a peak is much less certain than its height.
peak_summary <- function(col, method) {
  i <- which.max(abs(gaps[[col]]))
  boot_ages <- boot_gaps |>
    group_by(rep) |>
    summarise(a = age[which.max(abs(.data[[col]]))]) |>
    pull(a)
  tibble(method = method, age = gaps$age[i], gap = gaps[[col]][i],
         age_lo = quantile(boot_ages, 0.025), age_hi = quantile(boot_ages, 0.975))
}
peak <- bind_rows(
  peak_summary("gap_aj", "death competing (Aalen-Johansen)"),
  peak_summary("gap_naive", "deaths censored (1 - KM)")
)

table3 <- curves_ci |>
  pivot_wider(id_cols = age, names_from = sex,
              values_from = c(prog, prog_lo, prog_hi, naive, death)) |>
  left_join(gaps_ci, by = "age") |>
  transmute(
    age,
    women_death_competing = fmt_ci(prog_female, prog_lo_female, prog_hi_female),
    men_death_competing   = fmt_ci(prog_male, prog_lo_male, prog_hi_male),
    gap_death_competing   = fmt_ci(gap_aj, gap_aj_lo, gap_aj_hi),
    women_deaths_censored = pct(naive_female),
    men_deaths_censored   = pct(naive_male),
    gap_deaths_censored   = fmt_ci(gap_naive, gap_naive_lo, gap_naive_hi),
    women_death_first     = pct(death_female),
    men_death_first       = pct(death_male)
  )
write_csv(table3, "output/tables/table3_risk_by_age_and_sex.csv")
peak |>
  mutate(gap = round(100 * gap, 1), across(c(age_lo, age_hi), round)) |>
  rename(`gap (percentage points)` = gap, `peak age, bootstrap 2.5%` = age_lo,
         `peak age, bootstrap 97.5%` = age_hi) |>
  write_csv("output/tables/table3b_age_of_largest_gap.csv")

# ---- Figure 1 ----
sex_cols   <- c(female = "#D55E00", male = "#0072B2")   # Okabe-Ito, colour-blind safe
sex_labels <- c(female = "Women", male = "Men")
method_labels <- c("Accounting for death (Aalen-Johansen)", "Ignoring death (1 - Kaplan-Meier)")
caption <- cap("n = ", format(nrow(cohort), big.mark = ","), " patients, ",
               n_distinct(cohort$hospital_id), " hospitals. Shading: 95% bootstrap CI (",
               n_boot, " resamples).")

theme_fig <- theme_classic(base_size = 9) +
  theme(axis.text = element_text(size = 7, colour = "black"),
        legend.text = element_text(size = 8), legend.title = element_blank(),
        plot.title = element_text(size = 9), plot.title.position = "plot",
        plot.caption = element_text(size = 7, hjust = 0, colour = "#6B6B6B"),
        plot.tag = element_text(size = 10, face = "bold"),
        legend.position = "bottom")

pct_axis <- \(x) paste0(100 * x, "%")
age_axis <- scale_x_continuous(breaks = seq(40, 90, 10), expand = expansion(add = 1))

# label the lines directly at the right-hand end rather than with a colour key
end_label <- function(var) {
  geom_text(data = filter(curves, age == max(age)),
            aes(age, .data[[var]], label = sex_labels[as.character(sex)], colour = sex),
            hjust = 0, nudge_x = 1.5, size = 8 / .pt, inherit.aes = FALSE)
}

fig_data <- curves_ci |>
  pivot_longer(c(prog, naive), names_to = "method", values_to = "risk") |>
  mutate(method = factor(method, c("prog", "naive"), method_labels))

p_a <- ggplot(fig_data, aes(age, risk, colour = sex)) +
  geom_ribbon(data = curves_ci, aes(age, ymin = prog_lo, ymax = prog_hi, fill = sex),
              alpha = 0.15, colour = NA, inherit.aes = FALSE) +
  geom_line(aes(linetype = method), linewidth = 0.6) +
  end_label("prog") +
  scale_colour_manual(values = sex_cols, guide = "none") +
  scale_fill_manual(values = sex_cols, guide = "none") +
  scale_linetype_manual(values = c("solid", "22")) +
  scale_y_continuous(labels = pct_axis, limits = c(0, NA)) +
  age_axis +
  coord_cartesian(clip = "off") +
  labs(x = "Age at CKD confirmation (years)", y = "3-year risk", title = "Progression") +
  theme_fig +
  theme(plot.margin = margin(5, 30, 5, 5))

p_b <- ggplot(curves_ci, aes(age, death, colour = sex)) +
  geom_ribbon(aes(ymin = death_lo, ymax = death_hi, fill = sex), alpha = 0.15, colour = NA) +
  geom_line(linewidth = 0.6) +
  end_label("death") +
  scale_colour_manual(values = sex_cols, guide = "none") +
  scale_fill_manual(values = sex_cols, guide = "none") +
  scale_y_continuous(labels = pct_axis, limits = c(0, NA)) +
  age_axis +
  coord_cartesian(clip = "off") +
  labs(x = "Age at CKD confirmation (years)", y = "3-year risk", title = "Death before progression") +
  theme_fig +
  theme(plot.margin = margin(5, 30, 5, 5))

gap_data <- gaps_ci |>
  pivot_longer(c(gap_aj, gap_naive), names_to = "method", values_to = "gap") |>
  mutate(method = factor(method, c("gap_aj", "gap_naive"), method_labels))
peak_aj <- filter(peak, grepl("Aalen", method))
peak_y  <- min(gaps_ci$gap_aj_lo) - 0.015   # note goes under the CI band

p_c <- ggplot(gap_data, aes(age, gap)) +
  geom_hline(yintercept = 0, colour = "#6B6B6B", linewidth = 0.3) +
  geom_ribbon(data = gaps_ci, aes(age, ymin = gap_aj_lo, ymax = gap_aj_hi),
              fill = "black", alpha = 0.10, inherit.aes = FALSE) +
  geom_line(aes(linetype = method), linewidth = 0.6) +
  geom_point(data = peak_aj, size = 1.5) +
  annotate("text", x = peak_aj$age, y = peak_y, size = 8 / .pt,
           label = paste0("largest at age ", peak_aj$age)) +
  scale_linetype_manual(values = c("solid", "22")) +
  scale_y_continuous(labels = \(x) 100 * x) +
  expand_limits(y = peak_y - 0.015) +
  age_axis +
  labs(x = "Age at CKD confirmation (years)", y = "Percentage points",
       title = "Women minus men, progression") +
  theme_fig

fig1 <- (p_a | p_b | p_c) +
  plot_layout(guides = "collect", axis_titles = "collect_x") +
  plot_annotation(tag_levels = "a", caption = caption, theme = theme_fig) &
  theme(legend.position = "bottom")

ggsave("output/figures/fig1_risk_by_age_and_sex.png", fig1, width = 7.2, height = 3, dpi = 400)

# ---- 6. eGFR slopes ----
# Random intercept and slope per patient; hospital as a fixed effect on the
# level. Slope is allowed to depend on sex x age (spline). Trajectories end at
# death or dialysis, so these are slopes among people alive and still being
# tested - a joint longitudinal-survival model would deal with that properly.
egfr_long <- egfr_long |> mutate(hospital_id = factor(hospital_id))

fit_lmm <- lmer(egfr ~ years * sex * age_ns(age) + hospital_id + (years | patient_id),
                data = egfr_long, control = lmerControl(optimizer = "bobyqa"))

# The model is linear in time, so the slope at (age, sex) is the predicted
# eGFR at year 1 minus year 0. Doing it through the design matrix gives SEs
# for free.
slope_at <- function(fit, at) {
  nd <- expand_grid(age = at, sex = factor(c("female", "male"), levels = levels(cohort$sex)))
  tt <- delete.response(terms(fit))
  hosp <- levels(egfr_long$hospital_id)
  X <- function(yrs) {
    d <- mutate(nd, years = yrs, hospital_id = factor(hosp[1], levels = hosp))  # cancels out
    model.matrix(tt, model.frame(tt, d, xlev = list(hospital_id = hosp)))
  }
  L  <- X(1) - X(0)
  b  <- fixef(fit)
  se <- sqrt(rowSums((L %*% as.matrix(vcov(fit))) * L))
  mutate(nd, slope = drop(L %*% b), lo = slope - 1.96 * se, hi = slope + 1.96 * se)
}

slopes <- slope_at(fit_lmm, ages)
slopes |>
  filter(age %% 5 == 0) |>
  transmute(age, sex, `eGFR slope, mL/min/1.73m2 per year (95% CI)` =
              sprintf("%.2f (%.2f to %.2f)", slope, lo, hi)) |>
  write_csv("output/tables/table5_egfr_slopes.csv")

# lines meet at the oldest ages, so label them at 50 where they are apart:
# women above their line, men below theirs
slope_labels <- filter(slopes, age == 50) |>
  mutate(vjust = if_else(slope == max(slope), -1, 2))

fig2 <- ggplot(slopes, aes(age, slope, colour = sex, fill = sex)) +
  geom_hline(yintercept = 0, colour = "#6B6B6B", linewidth = 0.3) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.15, colour = NA) +
  geom_line(linewidth = 0.6) +
  geom_text(data = slope_labels, aes(label = sex_labels[as.character(sex)], vjust = vjust),
            size = 8 / .pt) +
  scale_colour_manual(values = sex_cols, guide = "none") +
  scale_fill_manual(values = sex_cols, guide = "none") +
  age_axis +
  labs(x = "Age at CKD confirmation (years)",
       y = expression("eGFR slope (mL/min/1.73 m"^2*" per year)"),
       title = "Annual eGFR change by age and sex",
       caption = cap(format(nrow(egfr_long), big.mark = ","), " eGFR values, ",
                     format(n_distinct(egfr_long$patient_id), big.mark = ","), " patients.\n",
                     "Shading: 95% CI from the mixed model.")) +
  theme_fig

ggsave("output/figures/fig2_egfr_slopes.png", fig2, width = 3.5, height = 3, dpi = 400)

# ---- 7. Hospitals ----
# Same question within each hospital (age adjusted linearly, as there are
# few events per site), then an inverse-variance I^2.
by_hosp <- cohort |>
  group_by(hospital_id, city) |>
  group_modify(\(d, g) {
    f <- coxph(Surv(time, status == "progression") ~ sex + age, data = d)
    tibble(n = nrow(d), events = sum(d$status == "progression"),
           loghr = coef(f)[["sexfemale"]], se = sqrt(vcov(f)["sexfemale", "sexfemale"]))
  }) |>
  ungroup() |>
  mutate(hr = exp(loghr), lo = exp(loghr - 1.96 * se), hi = exp(loghr + 1.96 * se))

w <- 1 / by_hosp$se^2
pooled_loghr <- sum(w * by_hosp$loghr) / sum(w)
Q  <- sum(w * (by_hosp$loghr - pooled_loghr)^2)
I2 <- max(0, (Q - (nrow(by_hosp) - 1)) / Q)

by_hosp |>
  transmute(hospital_id, city, n, events,
            `HR women vs men (95% CI)` = sprintf("%.2f (%.2f to %.2f)", hr, lo, hi)) |>
  write_csv("output/tables/tableS1_hospitals.csv")

forest <- by_hosp |>
  mutate(label = sprintf("%s, %s (%d events)", hospital_id, city, events)) |>
  bind_rows(tibble(label = "Pooled (fixed effect)", hr = exp(pooled_loghr),
                   lo = exp(pooled_loghr - 1.96 / sqrt(sum(w))),
                   hi = exp(pooled_loghr + 1.96 / sqrt(sum(w))))) |>
  mutate(label = factor(label, rev(label)),
         pooled = grepl("Pooled", label))

figS1 <- ggplot(forest, aes(hr, label)) +
  geom_vline(xintercept = 1, colour = "#6B6B6B", linewidth = 0.3) +
  geom_linerange(aes(xmin = lo, xmax = hi), linewidth = 0.4) +
  geom_point(aes(shape = pooled), size = 1.8, fill = "black") +
  scale_shape_manual(values = c(16, 23), guide = "none") +
  scale_x_log10(breaks = c(0.1, 0.2, 0.5, 1, 2), labels = c("0.1", "0.2", "0.5", "1", "2")) +
  labs(x = "HR for progression, women vs men", y = NULL,
       title = bquote("Sex difference by hospital ("*I^2 == .(round(100 * I2))*"%)"),
       caption = cap("Cause-specific Cox model in each\nhospital, adjusted for age. Log scale.")) +
  theme_fig

ggsave("output/figures/figS1_hospitals.png", figS1, width = 3.5, height = 3, dpi = 400)

# ---- 8. Sensitivity analyses ----
# (a) 57% decline (~ doubling of creatinine) instead of 40%
# (b) censoring one year after the last creatinine (informative testing)
# (c) Fine-Gray model for the progression CIF instead of cause-specific hazards
fine_gray_curves <- function(d) {
  fg <- finegray(Surv(time, status) ~ sex + age + hospital_id + strata(hospital_id),
                 data = d, etype = "progression")
  fit <- coxph(Surv(fgstart, fgstop, fgstatus) ~ sex * age_ns(age) + strata(hospital_id),
               weights = fgwt, data = fg)
  cif <- 1 - summary(survfit(fit, newdata = grid), times = t_star, extend = TRUE)$surv
  grid |>
    mutate(prog = drop(cif)) |>
    left_join(hosp_w, by = "hospital_id") |>
    group_by(age, sex) |>
    summarise(prog = sum(prog * w), .groups = "drop")
}

sens <- list(
  "Main analysis" = curves,
  "57% eGFR decline" = risk_curves(fit_models(mutate(cohort, time = time_57, status = status_57))),
  "Censored 1 year after last creatinine" =
    risk_curves(fit_models(mutate(cohort, time = time_ll, status = status_ll))),
  "Fine-Gray model" = fine_gray_curves(cohort)
)

sens_table <- lapply(names(sens), \(nm) {
  g <- sens[[nm]] |>
    pivot_wider(id_cols = age, names_from = sex, values_from = prog) |>
    mutate(gap = female - male)
  g |>
    filter(age %in% hr_ages) |>
    transmute(analysis = nm, age, women = pct(female), men = pct(male), gap = pct(gap),
              age_largest_gap = g$age[which.max(abs(g$gap))])
}) |>
  bind_rows()

write_csv(sens_table, "output/tables/tableS2_sensitivity.csv")

# ---- Summary for the console ----
main <- filter(peak, method == "death competing (Aalen-Johansen)")
naive_peak <- filter(peak, method == "deaths censored (1 - KM)")
message("\n", nrow(cohort), " patients, ", sum(cohort$status == "progression"),
        " progressions, ", sum(cohort$status == "death"), " deaths before progression")
message(sprintf("Largest women-men gap (death competing): %s points at age %.0f (bootstrap %.0f-%.0f)",
                pct(main$gap), main$age, main$age_lo, main$age_hi))
message(sprintf("Same with deaths censored: %s points at age %.0f (%.0f-%.0f)",
                pct(naive_peak$gap), naive_peak$age, naive_peak$age_lo, naive_peak$age_hi))
message(sprintf("Interaction p (sex x age): progression %.3f, death %.3f; hospital I2 = %.0f%%",
                p_int[["prog"]], p_int[["death"]], 100 * I2))
