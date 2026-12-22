################################################################################
# EHRS transition study (IPODS -> Epic), Department of Visceral Surgery and
# Medicine, Bern University Hospital
#
# Analysis code for:
#   "Clinical and operational impact of an electronic health record system
#    transition in a high-volume surgical department" (npj Digital Medicine)
#
# Transition date (go-live, first post-transition day): 2 March 2024
# Observation window: 1 March 2023 to 28 February 2025
#
# The data cannot be shared (Swiss Human
# Research Act; institutional data protection). This script runs end to end on
# any dataset with the structure described in README.md;
# tests/make_synthetic_data.R creates such a dataset for testing.
#
# Sections
#   0  Setup and paths
#   1  Data preparation and analytical cohort (Figure 2)
#   2  Table 1 (patient characteristics)
#   3  Table 2 and primary endpoint (30-day mortality)
#   4  Figure 1 (monthly procedures by type of surgery)
#   5  Unadjusted weekly ITS (Figures 3 and 4)
#   6  Covariate-adjusted ITS (age, CMI, emergency status)
#   7  Supplementary Table 2 (sensitivity analyses, Sections A to E)
#   8  Emergency re-operations per index procedure
#   9  Grade-specific ITS (Supplementary Table 4, Supplementary Figure 1)
#  10  Multiple imputation of CMI (Supplementary Results)
#  11  Length of stay
#  12  Staff workload (Table 3, Figure 5)
#  13  Mediation and moderation (Supplementary Table 3)
#  14  Comparison with the values reported in the manuscript
################################################################################


#==== 0. Setup and paths ======================================================
suppressPackageStartupMessages({
  library(tidyverse)   # dplyr, tidyr, ggplot2, purrr, stringr, tibble
  library(lubridate)
  library(scales)
  library(broom)
  library(sandwich)    # robust (HC0, HAC) variance estimators
  library(lmtest)
  library(janitor)
  library(readxl)
  library(openxlsx)
  library(mice)
  library(mediation)
})

set.seed(20250921)
options(stringsAsFactors = FALSE, scipen = 999)

# ---- Paths (edit here) -------------------------------------------------------
# Anonymized files created by 00_anonymize.R (see README.md).
# If a workload file does not exist, the workload sections are skipped.
path_data   <- "data/EHRS_cohort_anonymized.csv"
path_aerzte <- "data/workload_physicians_anonymized.csv"
path_pflege <- "data/workload_nursing_anonymized.csv"
# Output folder for tables and figures
if (!exists("out_dir")) out_dir <- "output"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ---- Global parameters -------------------------------------------------------
cutoff_date    <- as.Date("2024-03-02")  # go-live (first post-transition day)
window_start   <- as.Date("2023-03-01")
window_end     <- as.Date("2025-02-28")
week_start_iso <- 1                      # weeks start on Monday
placebo_date   <- as.Date("2023-12-01")
momo_cutoff_date <- cutoff_date          # alias used by the plotting helpers

q_levels   <- c("Q-4","Q-3","Q-2","Q-1","Q1","Q2","Q3","Q4")
pre_quarters <- c("Q-4","Q-3","Q-2","Q-1")

code_labels <- c(
  `1` = "Upper-GI surgery",
  `2` = "Liver and biliary surgery",
  `3` = "Pancreatic surgery",
  `4` = "Colorectal surgery",
  `5` = "Endocrine surgery",
  `6` = "Proctology",
  `7` = "Parietology",
  `8` = "Abdominal transplantation",
  `9` = "Other"
)

grade_names <- c(`1`="I", `2`="II", `3`="IIIa", `4`="IIIb",
                 `5`="IVa", `6`="IVb", `7`="V")

# ---- Helper functions --------------------------------------------------------
to_int <- function(x) suppressWarnings(as.integer(x))

read_input <- function(path) {
  ext <- tolower(tools::file_ext(path))
  switch(ext,
         rds  = readRDS(path),
         csv  = readr::read_csv(path, show_col_types = FALSE),
         xlsx = readxl::read_excel(path),
         xls  = readxl::read_excel(path),
         stop("Unsupported data format: ", ext))
}

make_custom_quarter <- function(d) {
  case_when(
    d >= as.Date("2023-03-01") & d <= as.Date("2023-05-31") ~ "Q-4",
    d >= as.Date("2023-06-01") & d <= as.Date("2023-08-31") ~ "Q-3",
    d >= as.Date("2023-09-01") & d <= as.Date("2023-11-30") ~ "Q-2",
    d >= as.Date("2023-12-01") & d <= as.Date("2024-03-01") ~ "Q-1",
    d >= as.Date("2024-03-02") & d <= as.Date("2024-05-31") ~ "Q1",
    d >= as.Date("2024-06-01") & d <= as.Date("2024-08-31") ~ "Q2",
    d >= as.Date("2024-09-01") & d <= as.Date("2024-11-30") ~ "Q3",
    d >= as.Date("2024-12-01") & d <= as.Date("2025-02-28") ~ "Q4",
    TRUE ~ NA_character_
  )
}

# Weekly (or other) aggregation of a binary outcome
agg_binom <- function(data, event_var, group_vars) {
  ev <- rlang::enquo(event_var)
  data %>%
    group_by(across(all_of(group_vars))) %>%
    summarise(N = n(), events = sum(!!ev, na.rm = TRUE),
              rate = events / N, .groups = "drop")
}
momo_agg_binom <- function(data, event_var, group_var = "week") {
  agg_binom(data, {{ event_var }}, group_var)
}

# Segmented binomial regression on weekly counts
# time_idx = week number, post = week starts on/after go-live,
# time_after = weeks since the first post-transition week
momo_fit_its_binom <- function(count_df, time_col, cutoff_date) {
  count_df <- count_df %>%
    arrange({{ time_col }}) %>%
    mutate(
      time_idx   = row_number(),
      post       = as.integer({{ time_col }} >= cutoff_date),
      time_after = if_else(post == 1L,
                           time_idx - min(time_idx[post == 1L]) + 1L, 0L)
    )
  glm(cbind(events, N - events) ~ time_idx + post + time_after,
      data = count_df, family = binomial())
}

# Coefficients with robust SE; OR = exp(estimate)
coef_table_or <- function(mod, vcov_type = c("HC0", "HAC", "classic")) {
  vcov_type <- match.arg(vcov_type)
  V <- switch(vcov_type,
              HC0     = sandwich::vcovHC(mod, type = "HC0"),
              HAC     = sandwich::vcovHAC(mod),
              classic = vcov(mod))
  tt <- lmtest::coeftest(mod, vcov. = V)
  tibble(term     = rownames(tt),
         estimate = tt[, 1],
         se       = tt[, 2],
         z        = tt[, 3],
         p        = tt[, 4],
         OR       = exp(estimate),
         OR_lo    = exp(estimate - 1.96 * se),
         OR_hi    = exp(estimate + 1.96 * se))
}

# Weekly counts with time indices relative to a cutoff (sensitivity toolkit)
make_weekly_counts <- function(df, outcome_col, cutoff_date, date_var = "date_of_surgery") {
  date_sym <- rlang::sym(date_var)
  y_sym    <- rlang::sym(outcome_col)
  cnt <- df %>%
    mutate(week = floor_date(!!date_sym, "week", week_start = week_start_iso)) %>%
    agg_binom(!!y_sym, "week") %>%
    arrange(week)
  inter_ix <- which(cnt$week >= cutoff_date)[1]
  if (is.na(inter_ix)) stop("cutoff_date outside the weekly range of the data.")
  cnt %>% mutate(
    time_idx   = row_number(),
    post       = as.integer(time_idx >= inter_ix),
    time_after = if_else(post == 1L, time_idx - inter_ix + 1L, 0L),
    inter_ix   = inter_ix
  )
}

add_fourier <- function(df_cnt, K = 1, period_weeks = 52) {
  t <- df_cnt$time_idx
  for (k in seq_len(K)) {
    df_cnt[[paste0("S", k)]] <- sin(2 * pi * k * t / period_weeks)
    df_cnt[[paste0("C", k)]] <- cos(2 * pi * k * t / period_weeks)
  }
  df_cnt
}

extract_core <- function(tab, scenario, outcome) {
  tab %>%
    filter(term %in% c("post", "time_after")) %>%
    transmute(outcome = outcome, scenario = scenario, term, OR, OR_lo, OR_hi, p)
}

# Net post-transition slope: exp(beta_week + beta_time_after), with HC0 SE
net_post_slope <- function(mod, time_var = "week_idx") {
  b <- coef(mod); V <- sandwich::vcovHC(mod, type = "HC0")
  est <- b[time_var] + b["time_after"]
  se  <- sqrt(V[time_var, time_var] + V["time_after", "time_after"] +
                2 * V[time_var, "time_after"])
  tibble(term = "net post-transition slope", estimate = unname(est), se = unname(se),
         z = unname(est / se), p = unname(2 * pnorm(-abs(est / se))),
         OR = exp(unname(est)), OR_lo = exp(unname(est - 1.96 * se)),
         OR_hi = exp(unname(est + 1.96 * se)))
}

# McFadden pseudo-R2 (1 - logLik(model) / logLik(intercept-only model))
mcfadden_r2 <- function(mod) {
  yy <- mod$y; ww <- mod$prior.weights
  m0 <- glm(yy ~ 1, weights = ww, family = mod$family)
  as.numeric(1 - logLik(mod) / logLik(m0))
}

fmt_or <- function(tab, term_name) {
  r <- tab[tab$term == term_name, ]
  sprintf("%.2f (%.2f-%.2f), p=%.3f", r$OR, r$OR_lo, r$OR_hi, r$p)
}

# Plot helper for weekly ITS (Figures 3 and 4, Supplementary Figure 1)
custom_breaks <- as.Date(c("2023-03-01","2023-06-01","2023-09-01","2023-12-01",
                           "2024-03-01","2024-06-01","2024-09-01","2024-12-01","2025-03-01"))
custom_labels <- c("03/2023","06/2023","09/2023","12/2023",
                   "03/2024","06/2024","09/2024","12/2024","03/2025")

theme_ehrs <- function() {
  theme_minimal(base_size = 12) +
    theme(
      legend.position = "top",
      legend.title = element_text(size = 13, face = "bold", color = "black"),
      legend.text  = element_text(size = 12, face = "bold", color = "black"),
      legend.margin = margin(b = 5),
      panel.grid = element_blank(),
      axis.line  = element_line(color = "black", linewidth = 0.8),
      axis.ticks = element_line(color = "black", linewidth = 0.8),
      axis.title.x = element_text(size = 14, face = "bold", color = "black", margin = margin(t = 10)),
      axis.title.y = element_text(size = 14, face = "bold", color = "black", margin = margin(r = 10)),
      axis.text.x = element_text(size = 12, face = "bold", color = "black", angle = 45, hjust = 1, vjust = 1),
      axis.text.y = element_text(size = 12, face = "bold", color = "black"),
      plot.title  = element_text(face = "bold", size = 15, hjust = 0.5)
    )
}

momo_plot_its_pct <- function(model, df_counts, date_col, title = "", y_label = NULL) {
  pred <- predict(model, type = "link", se.fit = TRUE)
  df_counts <- df_counts %>%
    mutate(eta = pred$fit, se = pred$se.fit,
           p = plogis(eta), p_lo = plogis(eta - 1.96 * se), p_hi = plogis(eta + 1.96 * se),
           period = if_else({{ date_col }} < momo_cutoff_date, "pre", "post"))
  ggplot(df_counts, aes(x = {{ date_col }})) +
    geom_point(aes(y = rate), size = 1.8, alpha = 0.8) +
    geom_line(aes(y = p, color = period), linewidth = 1) +
    geom_ribbon(aes(ymin = p_lo, ymax = p_hi, fill = period), alpha = 0.15) +
    geom_vline(xintercept = as.numeric(momo_cutoff_date),
               linetype = "dashed", color = "black", linewidth = 0.6) +
    scale_x_date(limits = c(as.Date("2023-02-01"), as.Date("2025-03-15")),
                 breaks = custom_breaks, labels = custom_labels, expand = c(0, 0)) +
    scale_y_continuous(labels = scales::percent_format(accuracy = 1), limits = c(0, NA)) +
    scale_color_manual(name = "Phase", values = c(pre = "#1f77b4", post = "#d62728"),
                       breaks = c("pre", "post")) +
    scale_fill_manual(name = "Phase", values = c(pre = "#1f77b4", post = "#d62728"),
                      breaks = c("pre", "post")) +
    labs(x = NULL, y = y_label, color = "Phase", fill = "Phase", title = title) +
    theme_ehrs()
}

save_plot <- function(p, name, width = 9, height = 5.5) {
  ggsave(file.path(out_dir, paste0(name, ".png")), p, width = width, height = height, dpi = 300, bg = "white")
  ggsave(file.path(out_dir, paste0(name, ".pdf")), p, width = width, height = height)
}

results <- list()   # tables written to output/EHRS_results.xlsx
check   <- list()   # reproduced values, compared with the manuscript in Section 14
add_check <- function(item, expected, reproduced) {
  check[[length(check) + 1]] <<- tibble(item = item, manuscript = expected,
                                        reproduced = as.character(reproduced))
}


#==== 1. Data preparation and analytical cohort ===============================
# Columns of the anonymized dataset; any other column is rejected
anon_cols <- c("date_of_surgery", "age", "emergency", "revision",
               "kind_of_surgery_coded", "clavien_dindo", "daymixindex", "pflegetage")
df_raw <- read_input(path_data) %>% clean_names()
extra_cols <- setdiff(names(df_raw), anon_cols)
if (length(extra_cols) > 0)
  stop("Input is not the anonymized dataset; unexpected columns: ",
       paste(extra_cols, collapse = ", "), ". Run 00_anonymize.R first.")

momo_df_clean <- df_raw %>%
  mutate(
    date_of_surgery       = as_date(date_of_surgery),
    age                   = suppressWarnings(as.numeric(age)),
    emergency             = to_int(emergency),
    revision              = to_int(revision),
    kind_of_surgery_coded = to_int(kind_of_surgery_coded),
    clavien_dindo_int     = to_int(clavien_dindo),
    daymixindex           = suppressWarnings(as.numeric(daymixindex)),
    pflegetage            = suppressWarnings(as.numeric(pflegetage))
  )

# All procedures in the observation window and exclusion groups (Figure 2)
df_all <- momo_df_clean %>%
  filter(!is.na(date_of_surgery),
         date_of_surgery >= window_start, date_of_surgery <= window_end,
         emergency %in% c(0L, 1L)) %>%
  mutate(
    period = factor(if_else(date_of_surgery < cutoff_date, "pre", "post"), levels = c("pre", "post")),
    excl_group = case_when(
      revision == 1L & emergency == 0L ~ "planned_revision",
      revision == 1L & emergency == 1L ~ "emergency_revision",
      TRUE ~ "included")
  )

# Analytical cohort: index and emergency procedures, revisions excluded
momo_df_core <- df_all %>%
  filter(revision == 0L) %>%
  mutate(
    custom_quarter   = factor(make_custom_quarter(date_of_surgery), levels = q_levels),
    week             = floor_date(date_of_surgery, unit = "week", week_start = week_start_iso),
    mortal           = as.integer(clavien_dindo_int == 7L),   # CD V = 30-day mortality
    any_complication = as.integer(clavien_dindo_int >= 1L),
    high_grade       = as.integer(clavien_dindo_int >= 3L),   # CD >= IIIa
    casemixindex     = daymixindex * pflegetage,              # CMI = DMI x LOS
    los_implausible  = !is.na(pflegetage) & pflegetage > 10000,
    age_plausible    = !is.na(age) & age >= 0 & age <= 110,
    # weekly ITS time variables for the individual-level models
    week_idx   = as.integer(factor(week, levels = sort(unique(week)))),
    post       = as.integer(week >= cutoff_date),
    time_after = if_else(post == 1L, week_idx - min(week_idx[post == 1L]) + 1L, 0L)
  )
df_core <- momo_df_core

# Adjusted analytical sample (complete case): CMI available, plausible LOS, age recorded.
# Note: as in the published analysis, one record with an implausible age value
# (outside 0-110 years) is retained in the adjusted models (n = 3,819). Excluding it
# (n = 3,818) changes the complication estimates only marginally; mortality is unaffected.
df_adj <- momo_df_core %>% filter(!is.na(casemixindex), !los_implausible, !is.na(age))

flow <- df_all %>% count(excl_group, period) %>%
  pivot_wider(names_from = period, values_from = n, values_fill = 0) %>%
  mutate(total = pre + post)
flow_adj <- tibble(
  step = c("All procedures", "Analytical cohort", "CMI missing", "CMI available",
           "Excluded: implausible LOS", "Excluded: missing age (CMI available)",
           "Adjusted sample"),
  n = c(nrow(df_all), nrow(momo_df_core), sum(is.na(momo_df_core$casemixindex)),
        sum(!is.na(momo_df_core$casemixindex)),
        sum(!is.na(momo_df_core$casemixindex) & momo_df_core$los_implausible),
        sum(!is.na(momo_df_core$casemixindex) & !momo_df_core$los_implausible & is.na(momo_df_core$age)),
        nrow(df_adj)))
print(flow); print(flow_adj)
results$Fig2_flow <- flow; results$Fig2_flow_adjusted <- flow_adj

n_pre  <- sum(momo_df_core$period == "pre"); n_post <- sum(momo_df_core$period == "post")
add_check("All procedures (pre/post)", "5,355 (2,657/2,698)",
          sprintf("%d (%d/%d)", nrow(df_all), sum(df_all$period == "pre"), sum(df_all$period == "post")))
add_check("Planned revisions pre/post", "122/147",
          paste(flow$pre[flow$excl_group == "planned_revision"], flow$post[flow$excl_group == "planned_revision"], sep = "/"))
add_check("Emergency revisions pre/post", "187/159",
          paste(flow$pre[flow$excl_group == "emergency_revision"], flow$post[flow$excl_group == "emergency_revision"], sep = "/"))
add_check("Analytical cohort pre/post", "2,348/2,392", paste(n_pre, n_post, sep = "/"))
add_check("CMI missing / available", "915 / 3,825",
          paste(flow_adj$n[3], flow_adj$n[4], sep = " / "))
add_check("Adjusted sample", "3,819", nrow(df_adj))


#==== 2. Table 1 ===============================================================
d_age <- momo_df_core %>% filter(age_plausible)
d_cmi <- momo_df_core %>% filter(!is.na(casemixindex), !los_implausible)
msd <- function(x, d = 1) sprintf(paste0("%.", d, "f ± %.", d, "f"), mean(x), sd(x))

table1 <- bind_rows(
  tibble(variable = "Age (years), mean ± SD",
         overall = msd(d_age$age), pre = msd(d_age$age[d_age$period == "pre"]),
         post = msd(d_age$age[d_age$period == "post"]),
         p = t.test(age ~ period, data = d_age)$p.value,             # Welch
         n = nrow(d_age)),
  tibble(variable = "Case-mix index, mean ± SD",
         overall = msd(d_cmi$casemixindex, 2), pre = msd(d_cmi$casemixindex[d_cmi$period == "pre"], 2),
         post = msd(d_cmi$casemixindex[d_cmi$period == "post"], 2),
         p = wilcox.test(casemixindex ~ period, data = d_cmi)$p.value, # Mann-Whitney
         n = nrow(d_cmi)),
  map_dfr(1:9, function(k) {
    x <- momo_df_core$kind_of_surgery_coded == k
    tibble(variable = code_labels[[as.character(k)]],
           overall = sprintf("%d (%.1f)", sum(x, na.rm = TRUE), 100 * mean(x, na.rm = TRUE)),
           pre  = sprintf("%d (%.1f)", sum(x[momo_df_core$period == "pre"], na.rm = TRUE),
                          100 * mean(x[momo_df_core$period == "pre"], na.rm = TRUE)),
           post = sprintf("%d (%.1f)", sum(x[momo_df_core$period == "post"], na.rm = TRUE),
                          100 * mean(x[momo_df_core$period == "post"], na.rm = TRUE)),
           p = fisher.test(table(momo_df_core$period, x))$p.value,
           n = nrow(momo_df_core))
  })
)
print(table1, n = Inf)
results$Table1 <- table1

emerg_tab <- table(momo_df_core$period, momo_df_core$emergency)
p_emerg   <- chisq.test(emerg_tab)$p.value

add_check("Age mean±SD overall/pre/post, p", "56.3±17.6 / 56.1±17.5 / 56.6±17.8, p=0.270",
          sprintf("%s / %s / %s, p=%.3f", table1$overall[1], table1$pre[1], table1$post[1], table1$p[1]))
add_check("CMI mean±SD overall/pre/post, p", "2.10±2.96 / 2.08±2.70 / 2.12±3.20, p=0.347",
          sprintf("%s / %s / %s, p=%.3f", table1$overall[2], table1$pre[2], table1$post[2], table1$p[2]))
add_check("Emergency procedures pre/post, chi-square p", "705 (30.0%) / 664 (27.8%), p=0.091",
          sprintf("%d (%.1f%%) / %d (%.1f%%), p=%.3f", emerg_tab["pre", "1"], 100 * emerg_tab["pre", "1"] / n_pre,
                  emerg_tab["post", "1"], 100 * emerg_tab["post", "1"] / n_post, p_emerg))


#==== 3. Table 2 and primary endpoint ==========================================
cnt_row <- function(label, x) {
  ft <- fisher.test(table(momo_df_core$period, x))
  tibble(variable = label,
         overall = sprintf("%d (%.1f)", sum(x, na.rm = TRUE), 100 * mean(x, na.rm = TRUE)),
         pre  = sprintf("%d (%.2f)", sum(x[momo_df_core$period == "pre"], na.rm = TRUE),
                        100 * mean(x[momo_df_core$period == "pre"], na.rm = TRUE)),
         post = sprintf("%d (%.2f)", sum(x[momo_df_core$period == "post"], na.rm = TRUE),
                        100 * mean(x[momo_df_core$period == "post"], na.rm = TRUE)),
         p = ft$p.value)
}
d_los <- momo_df_core %>% filter(!is.na(pflegetage), !los_implausible)
table2 <- bind_rows(
  cnt_row("Overall complications (CD >= I)", momo_df_core$any_complication == 1),
  map_dfr(1:7, function(g) cnt_row(paste("Clavien-Dindo grade", grade_names[[as.character(g)]]),
                                   momo_df_core$clavien_dindo_int == g)),
  cnt_row("High-grade complications (CD >= IIIa)", momo_df_core$high_grade == 1),
  tibble(variable = "Length of stay (days), mean ± SD",
         overall = msd(d_los$pflegetage, 2), pre = msd(d_los$pflegetage[d_los$period == "pre"], 2),
         post = msd(d_los$pflegetage[d_los$period == "post"], 2),
         p = wilcox.test(pflegetage ~ period, data = d_los)$p.value)
)
print(table2, n = Inf)
results$Table2 <- table2

# Primary endpoint: 30-day mortality
mort_ft <- fisher.test(table(momo_df_core$period == "post", momo_df_core$mortal))
d0 <- sum(momo_df_core$mortal[momo_df_core$period == "pre"]);  d1 <- sum(momo_df_core$mortal[momo_df_core$period == "post"])
rd <- prop.test(c(d1, d0), c(n_post, n_pre), correct = FALSE)
primary <- tibble(
  deaths_pre = d0, n_pre = n_pre, deaths_post = d1, n_post = n_post,
  risk_diff_pp = 100 * (d1 / n_post - d0 / n_pre),
  rd_lo = 100 * rd$conf.int[1], rd_hi = 100 * rd$conf.int[2],
  OR = unname(mort_ft$estimate), OR_lo = mort_ft$conf.int[1], OR_hi = mort_ft$conf.int[2],
  p_fisher = mort_ft$p.value,
  # protocol-specified non-inferiority margin: 2.0 percentage points
  non_inferior_2pp = 100 * rd$conf.int[2] < 2.0)
print(primary)
results$Primary_endpoint <- primary

grade2_mod <- glm(I(clavien_dindo_int == 2L) ~ period, family = binomial(), data = momo_df_core)
grade2_or  <- exp(c(coef(grade2_mod)[2], confint.default(grade2_mod)[2, ]))

add_check("Mortality pre/post", "53/2,348 (2.26%) vs 59/2,392 (2.47%)",
          sprintf("%d/%d (%.2f%%) vs %d/%d (%.2f%%)", d0, n_pre, 100 * d0 / n_pre, d1, n_post, 100 * d1 / n_post))
add_check("Mortality risk difference (95% CI)", "+0.21 pp (-0.66 to +1.07)",
          sprintf("%+.2f pp (%.2f to %+.2f)", primary$risk_diff_pp, primary$rd_lo, primary$rd_hi))
add_check("Mortality OR (Fisher), p", "1.10 (0.74-1.63), p=0.702",
          sprintf("%.2f (%.2f-%.2f), p=%.3f", primary$OR, primary$OR_lo, primary$OR_hi, primary$p_fisher))
add_check("Overall complications pre/post, p", "490 (20.9) / 608 (25.4), p<0.001",
          sprintf("%s / %s, p=%.4f", table2$pre[1], table2$post[1], table2$p[1]))
add_check("High-grade pre/post, p", "267 (11.4) / 295 (12.3), p=0.323",
          sprintf("%s / %s, p=%.3f", table2$pre[9], table2$post[9], table2$p[9]))
add_check("Grade II OR (logistic regression on phase)", "1.52 (1.21-1.90)",
          sprintf("%.2f (%.2f-%.2f)", grade2_or[1], grade2_or[2], grade2_or[3]))
add_check("LOS mean±SD overall/pre/post, p", "5.79±9.71 / 5.75±9.82 / 5.83±9.59, p=0.277",
          sprintf("%s / %s / %s, p=%.3f", table2$overall[10], table2$pre[10], table2$post[10], table2$p[10]))


#==== 4. Figure 1: monthly procedures by type of surgery =======================
df_monthly_kind <- momo_df_core %>%
  mutate(month = floor_date(date_of_surgery, unit = "month")) %>%
  count(month, kind_of_surgery_coded) %>%
  mutate(kind_label = factor(recode(as.character(kind_of_surgery_coded), !!!code_labels),
                             levels = code_labels))

fig1 <- ggplot(df_monthly_kind, aes(x = month, y = n, fill = kind_label)) +
  geom_col(position = "stack", width = 25) +
  geom_text(data = df_monthly_kind %>% group_by(month) %>% summarise(total = sum(n)),
            aes(x = month, y = total + 5, label = total), inherit.aes = FALSE,
            color = "black", size = 3) +
  geom_vline(xintercept = cutoff_date - days(14), linetype = "dashed", color = "black", linewidth = 1) +
  scale_x_date(date_breaks = "1 month", date_labels = "%b %Y", expand = c(0, 0)) +
  scale_y_continuous(expand = c(0, 0), limits = c(0, 250)) +
  labs(title = "", x = "Month", y = "Absolute numbers of surgery", fill = "Type of surgery") +
  theme_minimal(base_size = 12) +
  theme(axis.line = element_line(color = "black", linewidth = 0.6),
        axis.ticks = element_line(color = "black"),
        axis.text.x = element_text(angle = 45, hjust = 1, color = "black"),
        axis.text.y = element_text(color = "black"),
        panel.grid.minor = element_blank(), panel.grid.major.x = element_blank())
save_plot(fig1, "Figure1_procedures_by_month", width = 11, height = 6)


#==== 5. Unadjusted weekly ITS (Figures 3 and 4) ===============================
mort_week     <- momo_agg_binom(momo_df_core, mortal)
fit_mort_week <- momo_fit_its_binom(mort_week, week, cutoff_date)
comp_week     <- momo_agg_binom(momo_df_core, any_complication)
fit_comp_week <- momo_fit_its_binom(comp_week, week, cutoff_date)
hg_week       <- momo_agg_binom(momo_df_core, high_grade)
fit_hg_week   <- momo_fit_its_binom(hg_week, week, cutoff_date)

its_unadj <- bind_rows(
  coef_table_or(fit_mort_week, "HAC") %>% mutate(outcome = "mortality", se_type = "HAC"),
  coef_table_or(fit_comp_week, "HAC") %>% mutate(outcome = "overall complications", se_type = "HAC"),
  coef_table_or(fit_hg_week,   "HAC") %>% mutate(outcome = "high-grade complications", se_type = "HAC"),
  coef_table_or(fit_mort_week, "classic") %>% mutate(outcome = "mortality", se_type = "model-based"),
  coef_table_or(fit_comp_week, "classic") %>% mutate(outcome = "overall complications", se_type = "model-based"),
  coef_table_or(fit_hg_week,   "classic") %>% mutate(outcome = "high-grade complications", se_type = "model-based")
)
print(its_unadj, n = Inf)
results$ITS_unadjusted_weekly <- its_unadj

t_m_hac <- coef_table_or(fit_mort_week, "HAC");   t_m_cl <- coef_table_or(fit_mort_week, "classic")
t_c_hac <- coef_table_or(fit_comp_week, "HAC")
add_check("Weekly ITS: number of weeks", "105", nrow(mort_week))
add_check("Unadj. ITS mortality pre-slope", "1.01 (0.99-1.03), p=0.214",
          paste("HAC:", fmt_or(t_m_hac, "time_idx"), "| model-based:", fmt_or(t_m_cl, "time_idx")))
add_check("Unadj. ITS mortality level change", "0.86 (0.46-1.59), p=0.621",
          paste("HAC:", fmt_or(t_m_hac, "post"), "| model-based:", fmt_or(t_m_cl, "post")))
add_check("Unadj. ITS mortality slope change", "0.99 (0.97-1.01), p=0.277",
          paste("HAC:", fmt_or(t_m_hac, "time_after"), "| model-based:", fmt_or(t_m_cl, "time_after")))
add_check("Unadj. ITS mortality pseudo-R2", "0.015",
          sprintf("McFadden %.3f | 1-deviance/null deviance %.3f", mcfadden_r2(fit_mort_week),
                  1 - fit_mort_week$deviance / fit_mort_week$null.deviance))
add_check("Unadj. ITS complications pre-slope", "0.99 (0.98-0.99), p<0.01", fmt_or(t_c_hac, "time_idx"))
add_check("Unadj. ITS complications level change", "1.57 (1.00-2.44), p=0.049", fmt_or(t_c_hac, "post"))
add_check("Unadj. ITS complications slope change", "1.02 (1.01-1.03), p=0.034", fmt_or(t_c_hac, "time_after"))

save_plot(momo_plot_its_pct(fit_mort_week, mort_week, week, y_label = "Mortality rate (%)"),
          "Figure3_mortality_ITS")
save_plot(momo_plot_its_pct(fit_comp_week, comp_week, week, y_label = "Overall complication rate (%)"),
          "Figure4a_overall_complications_ITS")
save_plot(momo_plot_its_pct(fit_hg_week, hg_week, week, y_label = "High-grade complication rate (%)"),
          "Figure4b_high_grade_ITS")


#==== 6. Covariate-adjusted ITS (individual level) =============================
fit_adj <- function(outcome, cmi_var = "casemixindex", data = df_adj) {
  glm(as.formula(paste0(outcome, " ~ week_idx + post + time_after + age + ", cmi_var,
                        " + factor(emergency)")),
      family = binomial(), data = data)
}
mort_week_adj <- fit_adj("mortal")
comp_week_adj <- fit_adj("any_complication")
hg_week_adj   <- fit_adj("high_grade")

# Model-based rates 3, 6 and 12 months after transition: predicted probabilities
# averaged over the adjusted sample, with post = 1 and time_after = 13, 26, 52 weeks
first_post_idx <- min(df_adj$week_idx[df_adj$post == 1L])
model_rates <- function(mod, weeks = c(13, 26, 52)) {
  map_dbl(weeks, function(h) {
    nd <- df_adj %>% mutate(post = 1L, time_after = h, week_idx = first_post_idx + h - 1L)
    mean(predict(mod, newdata = nd, type = "response"))
  })
}

adj_tabs <- list(mortal = mort_week_adj, any_complication = comp_week_adj, high_grade = hg_week_adj) %>%
  imap_dfr(function(m, y) bind_rows(coef_table_or(m, "HC0"), net_post_slope(m)) %>%
             mutate(outcome = y, n = nobs(m), mcfadden_r2 = mcfadden_r2(m)))
rates_adj <- tibble(outcome = c("any_complication", "high_grade"),
                    months  = list(c(3, 6, 12)),
                    rate    = list(model_rates(comp_week_adj), model_rates(hg_week_adj))) %>%
  unnest(c(months, rate))
print(adj_tabs, n = Inf); print(rates_adj)
results$ITS_adjusted_CMI <- adj_tabs
results$ITS_adjusted_rates <- rates_adj

# CMI availability among deceased patients
tod <- momo_df_core %>% filter(mortal == 1)
cmi_deaths <- tibble(
  deaths_with_cmi_pre  = sum(!is.na(tod$casemixindex[tod$period == "pre"])),
  deaths_with_cmi_post = sum(!is.na(tod$casemixindex[tod$period == "post"])),
  pct_missing_pre  = 100 * mean(is.na(tod$casemixindex[tod$period == "pre"])),
  pct_missing_post = 100 * mean(is.na(tod$casemixindex[tod$period == "post"])),
  p_fisher = fisher.test(table(tod$period, is.na(tod$casemixindex)))$p.value)
print(cmi_deaths)
results$CMI_missing_deaths <- cmi_deaths

ta <- function(y) adj_tabs %>% filter(outcome == y)
fr <- function(y) rates_adj %>% filter(outcome == y) %>% pull(rate)
add_check("Adj. ITS deaths included (pre/post)", "29 of 112 (8/21)",
          sprintf("%d of %d (%d/%d)", sum(df_adj$mortal), nrow(tod),
                  sum(df_adj$mortal[df_adj$period == "pre"]), sum(df_adj$mortal[df_adj$period == "post"])))
add_check("CMI missing among deaths pre/post, p", "84.9% / 64.4%, p=0.017",
          sprintf("%.1f%% / %.1f%%, p=%.3f", cmi_deaths$pct_missing_pre, cmi_deaths$pct_missing_post, cmi_deaths$p_fisher))
add_check("Adj. mortality level change", "0.85 (0.23-3.20), p=0.813", fmt_or(ta("mortal"), "post"))
add_check("Adj. mortality pre-slope", "1.05 (1.01-1.08), p=0.020 (unrounded 1.045)",
          paste(fmt_or(ta("mortal"), "week_idx"), sprintf("| unrounded %.3f | per year x%.1f",
                ta("mortal")$OR[ta("mortal")$term == "week_idx"], ta("mortal")$OR[ta("mortal")$term == "week_idx"]^52)))
add_check("Adj. mortality slope change", "0.96 (0.92-1.01), p=0.090", fmt_or(ta("mortal"), "time_after"))
add_check("Adj. mortality net post slope", "1.00 (0.98-1.03), p=0.818", fmt_or(ta("mortal"), "net post-transition slope"))
add_check("Adj. mortality: age / CMI / emergency", "1.08 (1.04-1.12) / 1.12 (1.08-1.16) / 5.03 (2.23-11.33)",
          paste(fmt_or(ta("mortal"), "age"), fmt_or(ta("mortal"), "casemixindex"),
                fmt_or(ta("mortal"), "factor(emergency)1"), sep = " / "))
add_check("Adj. mortality McFadden R2", "0.220", sprintf("%.3f", ta("mortal")$mcfadden_r2[1]))
add_check("Adj. complications pre-slope", "0.98 (0.97-0.99), p<0.001", fmt_or(ta("any_complication"), "week_idx"))
add_check("Adj. complications level change", "1.93 (1.33-2.80), p<0.001", fmt_or(ta("any_complication"), "post"))
add_check("Adj. complications slope change", "1.03 (1.02-1.04), p<0.001", fmt_or(ta("any_complication"), "time_after"))
add_check("Adj. complications net post slope", "1.01 (1.00-1.02), p=0.012",
          fmt_or(ta("any_complication"), "net post-transition slope"))
add_check("Adj. complications rates 3/6/12 months", "20.8% / 22.6% / 26.6%",
          paste(sprintf("%.1f%%", 100 * fr("any_complication")), collapse = " / "))
add_check("Adj. complications: CMI / age / emergency", "1.56 (1.40-1.73) / 1.00, p=0.819 / 1.05, p=0.654",
          paste(fmt_or(ta("any_complication"), "casemixindex"), fmt_or(ta("any_complication"), "age"),
                fmt_or(ta("any_complication"), "factor(emergency)1"), sep = " / "))
add_check("Adj. high-grade net post slope", "1.01 (0.99-1.02), p=0.332",
          fmt_or(ta("high_grade"), "net post-transition slope"))
add_check("Adj. high-grade rates 3/6/12 months", "9.1% / 9.6% / 10.6%",
          paste(sprintf("%.1f%%", 100 * fr("high_grade")), collapse = " / "))


#==== 7. Supplementary Table 2: sensitivity analyses ===========================
outcomes <- c("mortal", "high_grade", "any_complication")
sens_results <- list(); aic_results <- list()

for (y in outcomes) {
  # Weekly base model
  wk <- make_weekly_counts(df_core, y, cutoff_date)
  inter_ix <- wk$inter_ix[1]
  mod_base <- glm(cbind(events, N - events) ~ time_idx + post + time_after, family = binomial(), data = wk)
  sens_results[[paste(y, "base")]] <- extract_core(coef_table_or(mod_base, "HAC"), "weekly_base", y)

  # Fourier terms (K = 1, K = 2)
  wk_f1 <- add_fourier(wk, K = 1)
  mod_f1 <- glm(cbind(events, N - events) ~ time_idx + post + time_after + S1 + C1,
                family = binomial(), data = wk_f1)
  sens_results[[paste(y, "f1")]] <- extract_core(coef_table_or(mod_f1, "HAC"), "weekly_fourier_K1", y)
  wk_f2 <- add_fourier(wk, K = 2)
  mod_f2 <- glm(cbind(events, N - events) ~ time_idx + post + time_after + S1 + C1 + S2 + C2,
                family = binomial(), data = wk_f2)
  sens_results[[paste(y, "f2")]] <- extract_core(coef_table_or(mod_f2, "HAC"), "weekly_fourier_K2", y)

  # Month fixed effects
  wk_m <- wk %>% mutate(month = factor(month(week)))
  mod_m <- glm(cbind(events, N - events) ~ time_idx + post + time_after + month,
               family = binomial(), data = wk_m)
  sens_results[[paste(y, "monthFE")]] <- extract_core(coef_table_or(mod_m, "HAC"), "weekly_month_FE", y)

  # Exclusion of +/- 4 weeks around the transition
  w_cut <- wk %>% filter(abs(time_idx - inter_ix) > 4)
  mod_excl <- glm(cbind(events, N - events) ~ time_idx + post + time_after, family = binomial(), data = w_cut)
  sens_results[[paste(y, "excl")]] <- extract_core(coef_table_or(mod_excl, "HAC"), "weekly_exclude_±4w", y)

  # Intervention lag +4 weeks
  wk_lag <- wk %>% mutate(post_lag = as.integer(time_idx >= (inter_ix + 4)),
                          time_after_lag = pmax(0L, time_idx - (inter_ix + 4) + 1L))
  mod_lag <- glm(cbind(events, N - events) ~ time_idx + post_lag + time_after_lag,
                 family = binomial(), data = wk_lag)
  tab_lag <- coef_table_or(mod_lag, "HAC") %>%
    mutate(term = recode(term, post_lag = "post", time_after_lag = "time_after"))
  sens_results[[paste(y, "lag")]] <- extract_core(tab_lag, "weekly_lag_plus4w", y)

  # Intervention shift -4 weeks
  inter_ix2 <- inter_ix - 4L
  wk_shift <- wk %>% mutate(post = as.integer(time_idx >= inter_ix2),
                            time_after = pmax(0L, time_idx - inter_ix2 + 1L))
  mod_shift <- glm(cbind(events, N - events) ~ time_idx + post + time_after, family = binomial(), data = wk_shift)
  sens_results[[paste(y, "shift")]] <- extract_core(coef_table_or(mod_shift, "HAC"), "weekly_shift_cutoff_-4w", y)

  # Placebo intervention date
  wk_pl <- make_weekly_counts(df_core, y, placebo_date)
  mod_pl <- glm(cbind(events, N - events) ~ time_idx + post + time_after, family = binomial(), data = wk_pl)
  sens_results[[paste(y, "placebo")]] <- extract_core(coef_table_or(mod_pl, "HAC"), "weekly_placebo_2023-12-01", y)

  # Quasi-binomial (overdispersion)
  mod_quasi <- glm(cbind(events, N - events) ~ time_idx + post + time_after, family = quasibinomial(), data = wk)
  sens_results[[paste(y, "quasi")]] <- extract_core(coef_table_or(mod_quasi, "classic"), "weekly_quasibinomial", y)

  # Monthly aggregation (March 2024 counts as post)
  mo <- df_core %>%
    mutate(month = floor_date(date_of_surgery, "month")) %>%
    group_by(month) %>%
    summarise(N = n(), events = sum(.data[[y]], na.rm = TRUE), .groups = "drop") %>%
    arrange(month) %>%
    mutate(time_idx = row_number(),
           post = as.integer(month >= floor_date(cutoff_date, "month")),
           time_after = if_else(post == 1L, time_idx - min(time_idx[post == 1L]) + 1L, 0L))
  mod_mo <- glm(cbind(events, N - events) ~ time_idx + post + time_after, family = binomial(), data = mo)
  sens_results[[paste(y, "monthly")]] <- extract_core(coef_table_or(mod_mo, "HAC"), "monthly_base", y)

  # Adjusted individual-level models with Fourier terms (K = 1, K = 2), adjusted sample
  d_f <- df_adj %>% mutate(S1 = sin(2 * pi * week_idx / 52), C1 = cos(2 * pi * week_idx / 52),
                           S2 = sin(4 * pi * week_idx / 52), C2 = cos(4 * pi * week_idx / 52))
  adj_terms <- "age + casemixindex + factor(emergency)"
  mod_adj_f1 <- glm(as.formula(paste(y, "~ week_idx + post + time_after + S1 + C1 +", adj_terms)),
                    family = binomial(), data = d_f)
  sens_results[[paste(y, "adj_f1")]] <- extract_core(coef_table_or(mod_adj_f1, "HC0"), "individual_adj_fourier_K1", y)
  mod_adj_f2 <- glm(as.formula(paste(y, "~ week_idx + post + time_after + S1 + C1 + S2 + C2 +", adj_terms)),
                    family = binomial(), data = d_f)
  sens_results[[paste(y, "adj_f2")]] <- extract_core(coef_table_or(mod_adj_f2, "HC0"), "individual_adj_fourier_K2", y)

  aic_results[[y]] <- tibble(
    outcome = y,
    model = c("base", "fourier_K1", "fourier_K2", "month_FE", "exclude_±4w",
              "lag+4w", "shift_cutoff_-4w", "placebo", "quasibin", "monthly"),
    AIC = c(AIC(mod_base), AIC(mod_f1), AIC(mod_f2), AIC(mod_m), AIC(mod_excl),
            AIC(mod_lag), AIC(mod_shift), AIC(mod_pl), NA_real_, AIC(mod_mo)))
}
its_sensitivity <- bind_rows(sens_results) %>%
  arrange(outcome, scenario, match(term, c("post", "time_after")))
print(its_sensitivity, n = Inf)
results$SuppT2_ABC_sensitivity <- its_sensitivity
results$SuppT2_AIC <- bind_rows(aic_results)

sv <- function(y, sc, tm) {
  r <- its_sensitivity %>% filter(outcome == y, scenario == sc, term == tm)
  sprintf("%.2f (%.2f-%.2f), p=%.3f", r$OR, r$OR_lo, r$OR_hi, r$p)
}
add_check("ST2-A mortality weekly base post", "0.85 (0.46-1.59), p=0.621",
          sv("mortal", "weekly_base", "post"))
add_check("ST2-A mortality adj. Fourier K1 time_after", "0.94 (0.89-1.01), p=0.072",
          sv("mortal", "individual_adj_fourier_K1", "time_after"))
add_check("ST2-B high-grade adj. Fourier K1 post", "1.46 (0.70-3.01), p=0.310",
          sv("high_grade", "individual_adj_fourier_K1", "post"))
add_check("ST2-C complications lag +4w time_after", "1.01 (1.00-1.03), p=0.097",
          sv("any_complication", "weekly_lag_plus4w", "time_after"))
add_check("ST2-C complications placebo time_after", "1.03 (1.01-1.05), p=0.002",
          sv("any_complication", "weekly_placebo_2023-12-01", "time_after"))
add_check("ST2-C complications adj. Fourier K2 post", "2.76 (1.37-5.52), p=0.004",
          sv("any_complication", "individual_adj_fourier_K2", "post"))

# ---- Section D: emergency revisions included (planned revisions excluded) ----
df_sens_revisions <- df_all %>%
  filter(excl_group != "planned_revision") %>%
  mutate(week             = floor_date(date_of_surgery, unit = "week", week_start = week_start_iso),
         mortal           = as.integer(clavien_dindo_int == 7L),
         any_complication = as.integer(clavien_dindo_int >= 1L),
         high_grade       = as.integer(clavien_dindo_int >= 3L))
sens_rev_rates <- df_sens_revisions %>% group_by(period) %>%
  summarise(N = n(), rate_any = mean(any_complication, na.rm = TRUE),
            rate_hg = mean(high_grade, na.rm = TRUE), rate_mort = mean(mortal, na.rm = TRUE), .groups = "drop")
section_D <- map_dfr(c(any_complication = "any_complication", high_grade = "high_grade", mortal = "mortal"),
                     function(y) {
  wk <- agg_binom(df_sens_revisions, .data[[y]], "week")
  extract_core(coef_table_or(momo_fit_its_binom(wk, week, cutoff_date), "HAC"), "incl_emergency_revisions", y)
})
print(sens_rev_rates); print(section_D)
results$SuppT2_D_emergency_revisions <- section_D
results$SuppT2_D_rates <- sens_rev_rates

sd_ <- function(y, tm) { r <- section_D %>% filter(outcome == y, term == tm)
  sprintf("%.2f (%.2f-%.2f), p=%.3f", r$OR, r$OR_lo, r$OR_hi, r$p) }
add_check("ST2-D n; complications % pre/post", "5,086; 19.7% / 24.6%",
          sprintf("%d; %.1f%% / %.1f%%", nrow(df_sens_revisions), 100 * sens_rev_rates$rate_any[1], 100 * sens_rev_rates$rate_any[2]))
add_check("ST2-D complications post / time_after", "1.71 (1.17-2.51), p=0.005 / 1.02, p=0.027",
          paste(sd_("any_complication", "post"), sd_("any_complication", "time_after"), sep = " / "))
add_check("ST2-D high-grade post; mortality post", "1.31, p=0.150; 0.94, p=0.851",
          paste(sd_("high_grade", "post"), sd_("mortal", "post"), sep = "; "))

# ---- Section E: DMI instead of CMI as case-mix covariate ----
section_E <- map_dfr(outcomes, function(y) {
  m <- fit_adj(y, cmi_var = "daymixindex")
  bind_rows(coef_table_or(m, "HC0"), net_post_slope(m)) %>% mutate(outcome = y, n = nobs(m))
})
print(section_E %>% filter(term %in% c("post", "time_after", "net post-transition slope")))
results$SuppT2_E_DMI <- section_E

se_ <- function(y, tm) fmt_or(section_E %>% filter(outcome == y), tm)
add_check("ST2-E mortality post / time_after", "1.17 (0.33-4.16), p=0.806 / 0.94 (0.89-0.98), p=0.010",
          paste(se_("mortal", "post"), se_("mortal", "time_after"), sep = " / "))
add_check("ST2-E mortality net post slope", "0.99 (0.97-1.01), p=0.354", se_("mortal", "net post-transition slope"))
add_check("ST2-E complications post", "1.88 (1.36-2.62), p<0.001", se_("any_complication", "post"))
add_check("ST2-E high-grade post", "1.51 (0.98-2.33), p=0.061", se_("high_grade", "post"))


#==== 8. Emergency re-operations per index procedure ===========================
rv <- table(df_all$excl_group, df_all$period)
reop_test <- poisson.test(x = c(rv["emergency_revision", "post"], rv["emergency_revision", "pre"]),
                          T = c(rv["included", "post"], rv["included", "pre"]))
wk_rev <- df_all %>%
  mutate(week = floor_date(date_of_surgery, "week", week_start = week_start_iso)) %>%
  group_by(week) %>%
  summarise(index = sum(excl_group == "included"), reop = sum(excl_group == "emergency_revision"),
            .groups = "drop") %>%
  filter(index > 0) %>% arrange(week) %>%
  mutate(time_idx = row_number(), post = as.integer(week >= cutoff_date),
         time_after = if_else(post == 1L, time_idx - min(time_idx[post == 1L]) + 1L, 0L))
m_rev <- glm(reop ~ time_idx + post + time_after + offset(log(index)), family = poisson(), data = wk_rev)
reop_its <- coef_table_or(m_rev, "HAC") %>% rename(RR = OR, RR_lo = OR_lo, RR_hi = OR_hi)
print(reop_test); print(reop_its)
results$Reoperations_ITS <- reop_its

add_check("Emergency re-operations: rate ratio", "0.83 (0.67-1.04), p=0.096",
          sprintf("%.2f (%.2f-%.2f), p=%.3f", reop_test$estimate, reop_test$conf.int[1], reop_test$conf.int[2], reop_test$p.value))
add_check("Re-operations ITS level / slope", "1.22 (0.74-2.04), p=0.44 / 0.98 (0.96-1.00), p=0.037",
          paste(with(reop_its[reop_its$term == "post", ], sprintf("%.2f (%.2f-%.2f), p=%.3f", RR, RR_lo, RR_hi, p)),
                with(reop_its[reop_its$term == "time_after", ], sprintf("%.2f (%.3f-%.3f), p=%.3f", RR, RR_lo, RR_hi, p)),
                sep = " / "))


#==== 9. Grade-specific ITS (Supplementary Table 4 and Figure 1) ===============
grade_fits <- map(1:7, function(g) {
  df_week <- momo_agg_binom(momo_df_core %>% mutate(cd_event = as.integer(clavien_dindo_int == g)), cd_event)
  list(df_week = df_week, fit = momo_fit_its_binom(df_week, week, cutoff_date))
})
term_lab <- c("(Intercept)" = "Intercept (baseline level)", time_idx = "Pre-intervention trend",
              post = "Level change at EHRS transition", time_after = "Post-intervention trend change")
sup_table4 <- map2_dfr(grade_fits, 1:7, function(gf, g) {
  hac <- coef_table_or(gf$fit, "HAC")   # HAC standard errors (as published)
  tibble(Grade = grade_names[[as.character(g)]], term = term_lab[hac$term],
         OR = hac$OR, CI_low = hac$OR_lo, CI_high = hac$OR_hi,
         SE = hac$se, z = hac$z, p = hac$p)
})
print(sup_table4, n = Inf)
results$SuppT4_grade_ITS <- sup_table4

g1 <- sup_table4 %>% filter(Grade == "I", term == "Level change at EHRS transition")
add_check("ST4 grade I level change", "4.540 (1.250-16.500), SE 0.659, p=0.022",
          sprintf("%.3f (%.3f-%.3f), SE %.3f, p=%.3f", g1$OR, g1$CI_low, g1$CI_high, g1$SE, g1$p))
g5 <- sup_table4 %>% filter(Grade == "V", term == "Level change at EHRS transition")
add_check("ST4 grade V level change", "0.855 (0.459-1.590), SE 0.317, p=0.621",
          sprintf("%.3f (%.3f-%.3f), SE %.3f, p=%.3f", g5$OR, g5$CI_low, g5$CI_high, g5$SE, g5$p))

plot_data_all <- map2_dfr(grade_fits, 1:7, function(gf, g) {
  pred <- predict(gf$fit, type = "link", se.fit = TRUE)
  gf$df_week %>% arrange(week) %>%
    mutate(Grade = g, p = plogis(pred$fit), p_lo = plogis(pred$fit - 1.96 * pred$se.fit),
           p_hi = plogis(pred$fit + 1.96 * pred$se.fit),
           period = if_else(week < cutoff_date, "pre", "post"))
})
grade_labels <- c(`1` = "Grade I", `2` = "Grade II", `3` = "Grade IIIa", `4` = "Grade IIIb",
                  `5` = "Grade IVa", `6` = "Grade IVb", `7` = "Grade V (Mortality)")
p_supp_fig1 <- ggplot(plot_data_all, aes(x = week)) +
  geom_point(aes(y = rate), size = 1.3, alpha = 0.7) +
  geom_line(aes(y = p, color = period), linewidth = 0.9) +
  geom_ribbon(aes(ymin = p_lo, ymax = p_hi, fill = period), alpha = 0.15) +
  geom_vline(xintercept = as.numeric(cutoff_date), linetype = "dashed", color = "black", linewidth = 0.5) +
  scale_x_date(limits = c(as.Date("2023-02-01"), as.Date("2025-03-15")),
               breaks = custom_breaks, labels = custom_labels, expand = c(0, 0)) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 0.1), limits = c(0, NA)) +
  scale_color_manual(name = "Phase", values = c(pre = "#1f77b4", post = "#d62728"), breaks = c("pre", "post")) +
  scale_fill_manual(name = "Phase", values = c(pre = "#1f77b4", post = "#d62728"), breaks = c("pre", "post")) +
  facet_wrap(~ Grade, ncol = 3, scales = "free_y", labeller = labeller(Grade = grade_labels)) +
  labs(x = NULL, y = "Weekly complication rate (%)", title = "") +
  theme_ehrs() +
  theme(axis.text.x = element_text(size = 9, face = "bold", color = "black", angle = 45, hjust = 1, vjust = 1),
        axis.text.y = element_text(size = 10, face = "bold", color = "black"),
        strip.text = element_text(face = "bold", size = 11))
save_plot(p_supp_fig1, "SupplementaryFigure1_grade_ITS", width = 12, height = 10)


#==== 10. Multiple imputation of CMI ==========================================
# CMI imputed by predictive mean matching (m = 20, maxit = 10); outcomes are
# predictors of CMI; implausible LOS and age excluded; missing CMI retained.
df_mice_in <- momo_df_core %>%
  filter(!los_implausible, age_plausible) %>%
  transmute(mortal, any_complication, high_grade, week_idx, post, time_after,
            age_v = age, casemixindex, emerg_v = emergency,
            op_type = factor(kind_of_surgery_coded), period)

pm <- mice::make.predictorMatrix(df_mice_in)
pm["casemixindex", "casemixindex"] <- 0
pm[c("post", "time_after", "week_idx"), ] <- 0
pm["casemixindex", c("mortal", "any_complication", "high_grade")] <- 1
mm <- mice::make.method(df_mice_in)
mm["casemixindex"] <- "pmm"
mm[names(mm) != "casemixindex"] <- ""

set.seed(20250921)
imp <- mice::mice(df_mice_in, m = 20, maxit = 10, method = mm,
                  predictorMatrix = pm, printFlag = FALSE, seed = 20250921)
pool_out <- function(outcome) {
  fit <- with(imp, glm(as.formula(paste0(outcome,
           " ~ week_idx + post + time_after + age_v + casemixindex + factor(emerg_v)")),
           family = binomial()))
  summary(mice::pool(fit), conf.int = TRUE, exponentiate = TRUE) %>%
    filter(term %in% c("post", "time_after")) %>%
    transmute(outcome, term, OR = estimate, lo = `2.5 %`, hi = `97.5 %`, p = p.value)
}
mice_final <- bind_rows(pool_out("mortal"), pool_out("any_complication"), pool_out("high_grade"))
print(mice_final)
results$MICE <- mice_final

mf <- function(y, tm) { r <- mice_final %>% filter(outcome == y, term == tm)
  sprintf("%.3f (%.3f-%.3f), p=%.3f", r$OR, r$lo, r$hi, r$p) }
add_check("MICE n / missing CMI", "4,733", sprintf("%d / %d", nrow(df_mice_in), sum(is.na(df_mice_in$casemixindex))))
add_check("MICE mortality post / time_after", "0.742, p=0.457 / 0.990, p=0.485",
          paste(mf("mortal", "post"), mf("mortal", "time_after"), sep = " / "))
add_check("MICE complications post / time_after", "1.605 (1.166-2.210), p=0.004 / 1.027, p<0.001",
          paste(mf("any_complication", "post"), mf("any_complication", "time_after"), sep = " / "))
add_check("MICE high-grade post / time_after", "0.971, p=0.895 / 1.015 (1.001-1.030), p=0.040",
          paste(mf("high_grade", "post"), mf("high_grade", "time_after"), sep = " / "))


#==== 11. Length of stay ======================================================
# Weekly mean LOS, log-transformed, weighted by the number of procedures, HAC SE;
# the adjusted model uses mean DMI (not CMI, which contains LOS).
los_week_agg <- momo_df_core %>%
  filter(!los_implausible) %>%
  group_by(week) %>%
  summarise(N = n(), mean_los = mean(pflegetage, na.rm = TRUE),
            mean_age = mean(age, na.rm = TRUE), mean_dmi = mean(daymixindex, na.rm = TRUE),
            prop_emerg = mean(emergency == 1, na.rm = TRUE), .groups = "drop") %>%
  arrange(week) %>%
  mutate(time_idx = row_number(), post = as.integer(week >= cutoff_date),
         time_after = if_else(post == 1L, time_idx - min(time_idx[post == 1L]) + 1L, 0L))
los_unadj <- lm(log1p(mean_los) ~ time_idx + post + time_after, data = los_week_agg, weights = N)
los_adj   <- lm(log1p(mean_los) ~ time_idx + post + time_after + mean_age + mean_dmi + prop_emerg,
                data = los_week_agg, weights = N)
los_tabs <- bind_rows(coef_table_or(los_unadj, "HAC") %>% mutate(model = "unadjusted"),
                      coef_table_or(los_adj, "HAC") %>% mutate(model = "adjusted (DMI)")) %>%
  dplyr::select(model, term, estimate, se, p)   # estimates on the log(1 + LOS) scale
print(los_tabs, n = Inf)
results$LOS_ITS <- los_tabs

lp <- function(md, tm) sprintf("%.3f", los_tabs$p[los_tabs$model == md & los_tabs$term == tm])
add_check("LOS unadj. ITS p: pre / level / slope", "0.270 / 0.021 / <0.001",
          paste(lp("unadjusted", "time_idx"), lp("unadjusted", "post"), lp("unadjusted", "time_after"), sep = " / "))
add_check("LOS adj. ITS p: pre / level / slope", "0.463 / 0.005 / <0.001",
          paste(lp("adjusted (DMI)", "time_idx"), lp("adjusted (DMI)", "post"), lp("adjusted (DMI)", "time_after"), sep = " / "))
add_check("LOS adj. ITS p: DMI / age / emergency", "<0.001 / 0.020 / 0.374",
          paste(lp("adjusted (DMI)", "mean_dmi"), lp("adjusted (DMI)", "mean_age"), lp("adjusted (DMI)", "prop_emerg"), sep = " / "))

# Quarterly mean DMI and complication rate
cmi_comp <- momo_df_core %>% group_by(custom_quarter) %>%
  summarise(mean_cmi = mean(daymixindex, na.rm = TRUE), comp_rate = mean(any_complication, na.rm = TRUE),
            emerg_rate = mean(emergency == 1, na.rm = TRUE), .groups = "drop")
cor_cmi_comp <- cor.test(cmi_comp$mean_cmi, cmi_comp$comp_rate)
results$Quarterly_DMI_complications <- cmi_comp
add_check("Quarterly DMI vs complication rate, r", "0.168", sprintf("%.3f", cor_cmi_comp$estimate))


#==== 12. Staff workload (Table 3, Figure 5) ==================================
# Anonymized workload records (one row per person and quarter, no identifiers),
# created by 00_anonymize.R from the quarterly time-logging exports.
quarter_labels <- c("Q-4" = "03/2023", "Q-3" = "06/2023", "Q-2" = "09/2023", "Q-1" = "12/2023",
                    "Q1" = "03/2024", "Q2" = "06/2024", "Q3" = "09/2024", "Q4" = "12/2024")
cut_idx <- which(q_levels == "Q1")

# Table 3 per staff category: mean headcount per quarter, mean contracted hours
# per person and quarter, observed (Ist) and expected (Soll) hours per phase
table3_block <- function(d, role_col, ist_col, soll_col) {
  d %>%
    mutate(phase = if_else(custom_quarter %in% pre_quarters, "pre", "post")) %>%
    group_by(phase, role = .data[[role_col]], custom_quarter) %>%
    summarise(n_personen = n(), ist_q = sum(.data[[ist_col]], na.rm = TRUE),
              soll_q = sum(.data[[soll_col]], na.rm = TRUE), .groups = "drop") %>%
    group_by(phase, role) %>%
    summarise(n_records = sum(n_personen), n_per_quarter = mean(n_personen),
              mean_soll_pp = sum(soll_q) / sum(n_personen),
              observed_hours = sum(ist_q), expected_hours = sum(soll_q),
              delta_pct = 100 * (sum(ist_q) - sum(soll_q)) / sum(soll_q), .groups = "drop") %>%
    arrange(role, factor(phase, levels = c("pre", "post")))
}

# Phase comparison of the relative deviation from contracted hours per person.
# The manuscript reports the estimate of model A; models B and C are printed
# for comparison only.
workload_phase_models <- function(d, delta_pct_col, w_col, role_col) {
  d <- d %>% mutate(phase = factor(if_else(custom_quarter %in% pre_quarters, "pre", "post"),
                                   levels = c("pre", "post")))
  fits <- list(
    A_weighted_by_contracted_hours = lm(as.formula(paste(delta_pct_col, "~ phase")), data = d, weights = d[[w_col]]),
    B_unweighted = lm(as.formula(paste(delta_pct_col, "~ phase")), data = d),
    C_unweighted_adjusted_category = if (n_distinct(d[[role_col]]) > 1)
      lm(as.formula(paste(delta_pct_col, "~ phase +", role_col)), data = d))
  fits <- compact(fits)
  imap_dfr(fits, function(m, nm) {
    ct <- coeftest(m, vcov. = vcovHC(m, type = "HC0"))["phasepost", ]
    tibble(model = nm, estimate_pp = ct[1], lo = ct[1] - 1.96 * ct[2], hi = ct[1] + 1.96 * ct[2], p = ct[4])
  })
}

has_aerzte <- file.exists(path_aerzte)
has_pflege <- file.exists(path_pflege)

if (has_aerzte) {
  # ---- Physicians ----
  df <- readr::read_csv(path_aerzte, show_col_types = FALSE) %>%
    dplyr::select(custom_quarter, Kategorie, IstZeit, Sollzeit) %>%
    mutate(custom_quarter = factor(custom_quarter, levels = q_levels),
           across(c(IstZeit, Sollzeit), ~ suppressWarnings(as.numeric(.x))))
  collapse_kategorie <- function(k) {
    ifelse(k %in% c("OA1", "OA2"), "OA", ifelse(k %in% c("AA", "AA1", "AA2", "AAs"), "AA", k))
  }
  df <- df %>%
    mutate(Kategorie_collapsed = collapse_kategorie(Kategorie),
           Ist_Soll_Ratio = ifelse(Sollzeit > 0, IstZeit / Sollzeit, NA_real_),
           Delta_rel      = Ist_Soll_Ratio - 1,
           Delta_pct      = 100 * Delta_rel) %>%
    filter(!is.na(custom_quarter), !is.na(Kategorie_collapsed)) %>%
    mutate(Kategorie_label = recode(Kategorie_collapsed, AA = "Junior residents",
                                    OA = "Attending physicians", OASV = "Chief residents"))

  # Quarterly means weighted by contracted hours (Figure 5a)
  agg_q <- df %>% group_by(custom_quarter, Kategorie_label) %>%
    summarise(n = n(), mean_ratio = weighted.mean(Ist_Soll_Ratio, w = Sollzeit, na.rm = TRUE),
              mean_delta = weighted.mean(Delta_rel, w = Sollzeit, na.rm = TRUE), .groups = "drop") %>%
    arrange(custom_quarter)
  aerzte_lt_map    <- c("Junior residents" = "solid", "Chief residents" = "dotted", "Attending physicians" = "dashed")
  aerzte_shape_map <- c("Junior residents" = 16, "Chief residents" = 15, "Attending physicians" = 17)
  leg_levels_aerzte <- intersect(names(aerzte_lt_map), unique(agg_q$Kategorie_label))
  p_delta <- agg_q %>% mutate(mean_delta_pct = 100 * mean_delta) %>%
    ggplot(aes(x = custom_quarter, y = mean_delta_pct, group = Kategorie_label,
               linetype = Kategorie_label, shape = Kategorie_label)) +
    geom_hline(yintercept = 0, linetype = "longdash") +
    geom_line(linewidth = 1, color = "grey20") + geom_point(size = 2.5, color = "grey20") +
    geom_vline(xintercept = cut_idx, linetype = "dashed", color = "black", linewidth = 0.8) +
    scale_linetype_manual(values = aerzte_lt_map[leg_levels_aerzte], breaks = leg_levels_aerzte, name = "Category") +
    scale_shape_manual(values = aerzte_shape_map[leg_levels_aerzte], breaks = leg_levels_aerzte, name = "Category") +
    scale_x_discrete(labels = quarter_labels, drop = FALSE) +
    scale_y_continuous(limits = c(-10, 10), breaks = seq(-10, 10, by = 2), labels = function(x) paste0(x, "%")) +
    labs(title = "", x = "", y = "Relative delta (weighted mean) [%]") + theme_ehrs()
  save_plot(p_delta, "Figure5a_physician_workload")

  table3_aerzte <- table3_block(df, "Kategorie_label", "IstZeit", "Sollzeit")
  print(table3_aerzte); results$Table3_physicians <- table3_aerzte
  wl_aerzte <- workload_phase_models(df, "Delta_pct", "Sollzeit", "Kategorie_label")
  print(wl_aerzte); results$Workload_phase_physicians <- wl_aerzte
  add_check("Physician records pre/post", "179/192",
            paste(sum(table3_aerzte$n_records[table3_aerzte$phase == "pre"]),
                  sum(table3_aerzte$n_records[table3_aerzte$phase == "post"]), sep = "/"))
  add_check("Physicians phase effect (pp per person)", "-0.81 (-1.90 to +0.28), p=0.147",
            paste(sprintf("%s: %.2f (%.2f to %.2f), p=%.3f", substr(wl_aerzte$model, 1, 1),
                          wl_aerzte$estimate_pp, wl_aerzte$lo, wl_aerzte$hi, wl_aerzte$p), collapse = " | "))
  jr <- table3_aerzte %>% filter(role == "Junior residents")
  add_check("Table 3 junior residents n/quarter, h/person pre->post", "31.5 -> 32.5; 487h -> 446h",
            sprintf("%.1f -> %.1f; %.0fh -> %.0fh", jr$n_per_quarter[1], jr$n_per_quarter[2], jr$mean_soll_pp[1], jr$mean_soll_pp[2]))
  add_check("Table 3 junior residents obs/exp pre", "61,960 / 61,379 (+0.9%)",
            sprintf("%.0f / %.0f (%+.1f%%)", jr$observed_hours[1], jr$expected_hours[1], jr$delta_pct[1]))
} else message("Physician workload files not found: Section 12 (physicians) and 13 skipped.")

if (has_pflege) {
  # ---- Nursing staff ----
  df_pf <- readr::read_csv(path_pflege, show_col_types = FALSE) %>%
    dplyr::select(custom_quarter, kategorie, ist_zeit, sollzeit) %>%
    mutate(custom_quarter = factor(custom_quarter, levels = q_levels),
           across(c(ist_zeit, sollzeit), ~ suppressWarnings(as.numeric(.x)))) %>%
    filter(!is.na(custom_quarter))
  col_ist  <- "ist_zeit"
  col_soll <- "sollzeit"
  collapse_kategorie_pflege <- function(k) {
    ku <- toupper(trimws(ifelse(is.na(k), "", k)))
    case_when(ku == "DPFP" ~ "Registered nurses",
              ku == "FAGE" ~ "Healthcare assistants",
              ku %in% c("FEPF", "PE") | str_detect(ku, "FACHEXPERTINNEN PFLEGE") ~ "Clinical nurse specialists",
              TRUE ~ NA_character_)
  }
  df_pf <- df_pf %>%
    mutate(role = collapse_kategorie_pflege(kategorie),
           ist_soll_ratio = ifelse(.data[[col_soll]] > 0, .data[[col_ist]] / .data[[col_soll]], NA_real_),
           delta_pct = 100 * (ist_soll_ratio - 1)) %>%
    filter(!is.na(role))

  # Quarterly aggregate: sum(Ist) / sum(Soll) - 1 (Figure 5b)
  df_plot <- df_pf %>% group_by(custom_quarter, role) %>%
    summarise(ist_sum = sum(.data[[col_ist]], na.rm = TRUE), soll_sum = sum(.data[[col_soll]], na.rm = TRUE),
              .groups = "drop") %>%
    mutate(delta_pct = 100 * (ist_sum / soll_sum - 1)) %>% arrange(custom_quarter, role)
  pflege_lt_map    <- c("Registered nurses" = "solid", "Healthcare assistants" = "dashed", "Clinical nurse specialists" = "dotted")
  pflege_shape_map <- c("Registered nurses" = 16, "Healthcare assistants" = 17, "Clinical nurse specialists" = 15)
  gg_pflege_rel_delta <- ggplot(df_plot, aes(x = custom_quarter, y = delta_pct, group = role,
                                             linetype = role, shape = role)) +
    geom_hline(yintercept = 0, linetype = "longdash") +
    geom_line(color = "grey20", linewidth = 1) + geom_point(color = "grey20", size = 2.5) +
    geom_vline(xintercept = cut_idx, linetype = "dashed", color = "black", linewidth = 0.8) +
    scale_linetype_manual(values = pflege_lt_map, name = "Category") +
    scale_shape_manual(values = pflege_shape_map, name = "Category") +
    scale_x_discrete(labels = quarter_labels, drop = FALSE) +
    scale_y_continuous(limits = c(-10, 10), breaks = seq(-10, 10, by = 2), labels = function(x) paste0(x, "%")) +
    labs(x = "", y = "Relative delta (weighted mean) [%]", title = "") + theme_ehrs()
  save_plot(gg_pflege_rel_delta, "Figure5b_nursing_workload")

  table3_pflege <- table3_block(df_pf, "role", col_ist, col_soll)
  print(table3_pflege); results$Table3_nursing <- table3_pflege
  wl_pflege <- workload_phase_models(df_pf, "delta_pct", col_soll, "role")
  wl_rn     <- workload_phase_models(df_pf %>% filter(role == "Registered nurses"), "delta_pct", col_soll, "role")
  print(wl_pflege); print(wl_rn)
  results$Workload_phase_nursing <- bind_rows(wl_pflege %>% mutate(group = "all nursing"),
                                              wl_rn %>% mutate(group = "registered nurses"))
  add_check("Nursing records pre/post", "473/619",
            paste(sum(table3_pflege$n_records[table3_pflege$phase == "pre"]),
                  sum(table3_pflege$n_records[table3_pflege$phase == "post"]), sep = "/"))
  add_check("Nursing phase effect (pp per person)", "-2.00 (-3.24 to -0.77), p<0.001",
            paste(sprintf("%s: %.2f (%.2f to %.2f), p=%.3f", substr(wl_pflege$model, 1, 1),
                          wl_pflege$estimate_pp, wl_pflege$lo, wl_pflege$hi, wl_pflege$p), collapse = " | "))
  add_check("Registered nurses phase effect", "-2.25 pp, p=0.003",
            paste(sprintf("%s: %.2f, p=%.3f", substr(wl_rn$model, 1, 1), wl_rn$estimate_pp, wl_rn$p), collapse = " | "))
  rn <- table3_pflege %>% filter(role == "Registered nurses")
  add_check("Table 3 registered nurses n/quarter, h/person pre->post", "80.5 -> 101; 258h -> 285h",
            sprintf("%.1f -> %.1f; %.0fh -> %.0fh", rn$n_per_quarter[1], rn$n_per_quarter[2], rn$mean_soll_pp[1], rn$mean_soll_pp[2]))
} else message("Nursing workload files not found: Section 12 (nursing) and 13 skipped.")


#==== 13. Mediation and moderation (Supplementary Table 3) ====================
mort_q <- df_core %>% group_by(custom_quarter) %>%
  summarise(deaths = sum(mortal, na.rm = TRUE), N = n(), .groups = "drop") %>%
  mutate(post = if_else(custom_quarter %in% c("Q1", "Q2", "Q3", "Q4"), 1, 0),
         time_index = as.numeric(factor(custom_quarter, levels = q_levels)))

summarise_mediation <- function(med) {
  s <- summary(med)
  tibble(parameter = c("ACME", "ADE", "Total effect", "Proportion mediated"),
         estimate = c(s$d.avg, s$z.avg, s$tau.coef, s$n.avg),
         lo = c(s$d.avg.ci[1], s$z.avg.ci[1], s$tau.ci[1], s$n.avg.ci[1]),
         hi = c(s$d.avg.ci[2], s$z.avg.ci[2], s$tau.ci[2], s$n.avg.ci[2]),
         p  = c(s$d.avg.p, s$z.avg.p, s$tau.p, s$n.avg.p))
}
moderation_table <- function(mod) {
  ct <- coeftest(mod, vcov. = vcovHC(mod, type = "HC0"))
  tibble(term = rownames(ct), estimate = ct[, 1], se = ct[, 2], p = ct[, 4]) %>%
    filter(!term %in% c("(Intercept)", "age", "casemixindex", "factor(emergency)1"))
}

if (has_aerzte) {
  # Mediation: physician workload, quarterly (8 time points), 1,000 simulations
  agg_q_mediator <- agg_q %>% group_by(custom_quarter) %>%
    summarise(workload_mean = weighted.mean(mean_delta, w = n, na.rm = TRUE), .groups = "drop")
  mort_q_merged <- mort_q %>% left_join(agg_q_mediator, by = "custom_quarter")
  set.seed(20250921)
  mediate_fit <- mediate(
    model.m = lm(workload_mean ~ post + time_index, data = mort_q_merged),
    model.y = glm(cbind(deaths, N - deaths) ~ post + time_index + workload_mean,
                  family = binomial(), data = mort_q_merged),
    treat = "post", mediator = "workload_mean", sims = 1000)
  med_aerzte <- summarise_mediation(mediate_fit)

  # Moderation: post x physician workload, adjusted sample, HC0
  agg_q_mod <- df %>% group_by(custom_quarter) %>%
    summarise(workload_mean = weighted.mean(Delta_rel, w = Sollzeit, na.rm = TRUE), .groups = "drop")
  df_mod <- df_adj %>% left_join(agg_q_mod, by = "custom_quarter")
  mort_week_mod <- glm(mortal ~ week_idx + post + time_after + workload_mean + post:workload_mean +
                         age + casemixindex + factor(emergency), family = binomial(), data = df_mod)
  mod_aerzte <- moderation_table(mort_week_mod)
  print(med_aerzte); print(mod_aerzte)
  results$SuppT3_A_mediation_physicians <- med_aerzte
  results$SuppT3_C_moderation_physicians <- mod_aerzte
  add_check("ST3-A physician ACME (simulation-based)", "0.0047 (-0.0082 to 0.0265), p=0.550",
            sprintf("%.4f (%.4f to %.4f), p=%.3f", med_aerzte$estimate[1], med_aerzte$lo[1], med_aerzte$hi[1], med_aerzte$p[1]))
  ia <- mod_aerzte %>% filter(term == "post:workload_mean")
  add_check("ST3-C post x physician workload", "40.89 (53.98), p=0.449",
            sprintf("%.2f (%.2f), p=%.3f", ia$estimate, ia$se, ia$p))
}

if (has_pflege) {
  agg_q_pflege <- df_plot %>% group_by(custom_quarter) %>%
    summarise(workload_mean_pflege = weighted.mean(delta_pct / 100, w = soll_sum, na.rm = TRUE), .groups = "drop")
  mort_q_merged_pflege <- mort_q %>% left_join(agg_q_pflege, by = "custom_quarter")
  set.seed(20250921)
  mediate_fit_pflege <- mediate(
    model.m = lm(workload_mean_pflege ~ post + time_index, data = mort_q_merged_pflege),
    model.y = glm(cbind(deaths, N - deaths) ~ post + time_index + workload_mean_pflege,
                  family = binomial(), data = mort_q_merged_pflege),
    treat = "post", mediator = "workload_mean_pflege", sims = 1000)
  med_pflege <- summarise_mediation(mediate_fit_pflege)

  df_mod_pf <- df_adj %>% left_join(agg_q_pflege, by = "custom_quarter")
  mort_week_mod_pflege <- glm(mortal ~ week_idx + post + time_after + workload_mean_pflege +
                                post:workload_mean_pflege + age + casemixindex + factor(emergency),
                              family = binomial(), data = df_mod_pf)
  mod_pflege <- moderation_table(mort_week_mod_pflege)
  print(med_pflege); print(mod_pflege)
  results$SuppT3_B_mediation_nursing <- med_pflege
  results$SuppT3_C_moderation_nursing <- mod_pflege
  add_check("ST3-B nursing ACME (simulation-based)", "0.00064 (-0.0094 to 0.0126), p=0.882",
            sprintf("%.5f (%.4f to %.4f), p=%.3f", med_pflege$estimate[1], med_pflege$lo[1], med_pflege$hi[1], med_pflege$p[1]))
  ip <- mod_pflege %>% filter(term == "post:workload_mean_pflege")
  add_check("ST3-C post x nursing workload", "-54.88 (68.92), p=0.426",
            sprintf("%.2f (%.2f), p=%.3f", ip$estimate, ip$se, ip$p))
}


#==== 14. Comparison with the values reported in the manuscript ===============
verification <- bind_rows(check)
print(verification, n = Inf, width = Inf)
results$Verification <- verification
readr::write_csv(verification, file.path(out_dir, "verification_vs_manuscript.csv"))

wb <- createWorkbook()
for (nm in names(results)) {
  sh <- substr(nm, 1, 31)
  addWorksheet(wb, sh)
  writeData(wb, sh, as.data.frame(results[[nm]]))
}
saveWorkbook(wb, file.path(out_dir, "EHRS_results.xlsx"), overwrite = TRUE)

writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
message("Done. Results in: ", normalizePath(out_dir))
