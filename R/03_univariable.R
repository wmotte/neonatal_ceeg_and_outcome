#!/usr/bin/env Rscript
#
# 03_univariable.R
#
# Willem M. (Wim) Otte, w.m.otte@umcutrecht.nl
#
# For every outcome x cEEG feature:
#   (a) crude OR, continuous features per 1 SD (standardised), binary as is
#   (b) Benjamini-Hochberg FDR across the 14 features within each outcome
#   (c) OR adjusted for PMA at cEEG
#   (d) OR adjusted for PMA at cEEG and vigilance state
# Firth-penalised logistic regression (logistf) with profile-likelihood CIs,
# because several cells are (quasi-)separated (e.g. recorded seizures vs
# cognition gave an OR of 6.96e4 in the original Table 3).
# Available-case analysis: no imputation is needed for one-feature models.
# For comparison, (e) repeats (a) on the originally imputed features.
# The predictors of the clinical model get the crude Firth OR as well: one row per
# level for categorical predictors (versus the reference level), with the
# penalised likelihood-ratio test of the whole variable. FDR across the 6
# clinical predictors within each outcome, separate from the cEEG features.
# tab3_revised_univariable.tsv holds the crude ORs only; tab_univariable_or.tsv
# keeps the adjusted ORs.
# ==============================================================================

if (!exists("CFG")) source(file.path("R", "00_config.R"))
suppressPackageStartupMessages({ library(logistf) })
dat <- readRDS(file.path(CFG$dir_derived, "analysis_data.rds"))

std <- function(x) (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE)

fit_or <- function(df, outcome, feature, adjust = character()) {
  d <- df |> select(all_of(c(outcome, feature, adjust))) |> drop_na()
  if (!all(d[[feature]] %in% c(0, 1))) d[[feature]] <- std(d[[feature]])
  f <- reformulate(c(feature, adjust), response = outcome)
  m <- logistf(f, data = d, control = logistf.control(maxit = 200),
               plcontrol = logistf.control(maxit = 400))
  i <- which(names(coef(m)) == feature)
  tibble(n = nrow(d), events = sum(d[[outcome]]),
         or = exp(coef(m)[i]), lo = exp(m$ci.lower[i]), hi = exp(m$ci.upper[i]),
         p = m$prob[i])
}

grid <- expand_grid(outcome = names(CFG$outcomes), feature = names(CFG$eeg_all))
uni <- grid |>
  mutate(crude   = map2(outcome, feature, ~ fit_or(dat, .x, .y)),
         adj_pma = map2(outcome, feature, ~ fit_or(dat, .x, .y, "pma")),
         adj_pma_vig = map2(outcome, feature, ~ fit_or(dat, .x, .y, c("pma", "vigilance")))) |>
  pivot_longer(c(crude, adj_pma, adj_pma_vig), names_to = "model", values_to = "res") |>
  unnest(res) |>
  group_by(outcome, model) |>
  mutate(q_fdr = p.adjust(p, method = "BH")) |>
  ungroup() |>
  mutate(label = CFG$eeg_all[feature],
         scale = if_else(feature %in% names(CFG$eeg_visual), "binary", "per SD"))

# (e) crude on the originally imputed features, mirroring the submitted Table 3
imp <- dat |>
  mutate(across(all_of(names(CFG$eeg_quant)), ~ replace_na(.x, median(.x, na.rm = TRUE))),
         bgp_abnormal = replace_na(bgp_abnormal, 0L), asymmetry = replace_na(asymmetry, 0L))
uni_imp <- grid |>
  mutate(res = map2(outcome, feature, ~ fit_or(imp, .x, .y))) |> unnest(res) |>
  group_by(outcome) |> mutate(q_fdr = p.adjust(p, "BH")) |> ungroup() |>
  mutate(model = "crude_imputed", label = CFG$eeg_all[feature],
         scale = if_else(feature %in% names(CFG$eeg_visual), "binary", "per SD"))

uni_all <- bind_rows(uni, uni_imp)
write_tsv(uni_all, file.path(CFG$dir_tab, "tab_univariable_or.tsv"))

# ---- Clinical predictors -----------------------------------------------------
fit_or_clin <- function(df, outcome, feature) {
  d <- df |> select(all_of(c(outcome, feature))) |> drop_na()
  x <- d[[feature]]
  is_bin <- !is.factor(x) && all(x %in% c(0, 1))
  scale <- if (is.factor(x)) paste("vs", levels(x)[1]) else if (is_bin) "binary"
           else sprintf("per SD (%.1f weeks)", sd(x))
  if (!is.factor(x) && !is_bin) d[[feature]] <- std(x)
  ctrl <- logistf.control(maxit = 200)
  m <- logistf(reformulate(feature, response = outcome), data = d, control = ctrl,
               plcontrol = logistf.control(maxit = 400))
  # test all coefficients except the intercept (index 1) jointly
  p_all <- unname(logistftest(m, test = seq_along(coef(m))[-1], control = ctrl)$prob)
  if (length(coef(m)) == 2) stopifnot(abs(p_all - m$prob[2]) < 1e-3)
  tibble(level = if (is.factor(x)) levels(x)[-1] else "", scale = scale,
         n = nrow(d), events = sum(d[[outcome]]),
         n_level = if (is.factor(x)) as.integer(table(x)[-1]) else if (is_bin) sum(x) else NA_integer_,
         events_level = if (is.factor(x)) as.integer(tapply(d[[outcome]], x, sum, default = 0)[-1])
                        else if (is_bin) sum(d[[outcome]][x == 1]) else NA_integer_,
         or = exp(coef(m)[-1]), lo = exp(m$ci.lower[-1]), hi = exp(m$ci.upper[-1]), p = m$prob[-1],
         p_overall = p_all)
}
uni_clin <- expand_grid(outcome = names(CFG$outcomes), feature = names(CFG$clin)) |>
  mutate(res = map2(outcome, feature, ~ fit_or_clin(dat, .x, .y)))
uni_clin <- uni_clin |>
  mutate(p_overall = map_dbl(res, ~ .x$p_overall[1])) |>
  group_by(outcome) |> mutate(q_fdr = p.adjust(p_overall, "BH")) |> ungroup() |>
  mutate(res = map(res, ~ select(.x, -p_overall))) |> unnest(res) |>
  mutate(label = CFG$clin[feature])
write_tsv(uni_clin, file.path(CFG$dir_tab, "tab_univariable_or_clinical.tsv"))

# ---- Compact manuscript-style table (crude) ----------------------------------
fmt_or <- function(or, lo, hi) {
  f <- function(x) if_else(x >= 1000, formatC(x, format = "e", digits = 1), sprintf("%.2f", x))
  sprintf("%s (%s-%s)", f(or), f(lo), f(hi))
}
fmt_p  <- function(p) if_else(p < 0.001, "<0.001", sprintf("%.3f", p))
tab3 <- bind_rows(
  uni |> filter(model == "crude") |>
    mutate(block = "cEEG feature", level = "", p_overall = p),
  uni_clin |> mutate(block = "Clinical variable")) |>
  transmute(outcome, block, feature, label, level, scale = str_remove(scale, " \\(.*"),
            n_events = sprintf("%d/%d", events, n), or = fmt_or(or, lo, hi),
            p = fmt_p(p), p_overall = fmt_p(p_overall), q = fmt_p(q_fdr)) |>
  pivot_wider(names_from = outcome, values_from = c(n_events, or, p, p_overall, q),
              names_glue = "{outcome}_{.value}", names_vary = "slowest")
write_tsv(tab3, file.path(CFG$dir_tab, "tab3_revised_univariable.tsv"), na = "")

saveRDS(uni_all, file.path(CFG$dir_derived, "univariable.rds"))
message("[03] univariable ORs written")
