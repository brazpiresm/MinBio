##============================================================================##
## 06_imputation_cv.R
## Leave-one-study-out cross-validation of SD imputation 
##============================================================================##

source("00_functions.R")
library(readr)
library(ggplot2)

FILES <- list(
  richness  = "data/Richness.xlsx",
  abundance = "data/Abundance.xlsx",
  mines     = "data/Mines.xlsx"
)

RANDOM_SPECS <- list(
  richness  = list(~ 1 | Study_ID / Mine_ID),
  abundance = list(~ 1 | Study_ID / Mine_ID, ~ 1 | binomial_name)
)

METHODS <- c("Bracken", "Median", "HotDeck", "Poisson")

OUTDIR <- dir_make(file.path("results", "imputation_cv"))
set.seed(1)  

loo_impute <- function(dat, type, method) {
  sd_col  <- paste0("SD_", type)
  studies <- unique(dat$Study_ID[!is.na(dat[[sd_col]])])
  
  bind_rows(lapply(studies, function(s) {
    held <- dat$Effect_ID[dat$Study_ID == s & !is.na(dat[[sd_col]])]
    tmp  <- dat
    tmp[[sd_col]][tmp$Effect_ID %in% held] <- NA
    invisible(capture.output(suppressMessages(
      imp <- impute_within_group(tmp, "SD", type, "realm", method = method)
    )))
    data.frame(Effect_ID = held, Study_ID = s, type = type, method = method,
               realm  = dat$realm[match(held, dat$Effect_ID)],
               SD_obs = dat[[sd_col]][match(held, dat$Effect_ID)],
               SD_loo = imp[[sd_col]][match(held, imp$Effect_ID)])
  }))
}


loo_all    <- list()
pooled_all <- list()

for (outcome in c("richness", "abundance")) {
  
  t0 <- prep_data(FILES[[outcome]], outcome = outcome, mines_path = FILES$mines)
  t0 <- impute_within_group(t0, "N", "disturbed", "realm", method = "Median")
  t0 <- impute_within_group(t0, "N", "control",   "realm", method = "Median")
  
  # Leave-one-study-out imputed SDs
  loo <- bind_rows(lapply(METHODS, function(m) {
    bind_rows(loo_impute(t0, "disturbed", m), loo_impute(t0, "control", m))
  }))
  loo_all[[outcome]] <- mutate(loo, outcome = outcome)
  
  # Realm-level models on records with both SDs observed:
  # observed SDs vs leave-one-study-out imputed SDs
  both <- filter(t0, !is.na(SD_disturbed), !is.na(SD_control))
  
  pooled_all[[outcome]] <- bind_rows(lapply(METHODS, function(m) {
    imp <- loo %>%
      filter(method == m) %>%
      select(Effect_ID, type, SD_loo) %>%
      tidyr::pivot_wider(names_from = type, values_from = SD_loo,
                         names_prefix = "loo_")
    d <- inner_join(both, imp, by = "Effect_ID") %>%
      filter(is.finite(loo_disturbed), is.finite(loo_control))
    
    d_obs <- set_sampling_variance(d)
    d_imp <- set_sampling_variance(mutate(d, SD_disturbed = loo_disturbed,
                                          SD_control   = loo_control))
    full_join(
      fit_all_strata_robust(d_obs, "realm", RANDOM_SPECS[[outcome]]) %>%
        select(stratum, k, n_studies, log_RR, ci_lower, ci_upper),
      fit_all_strata_robust(d_imp, "realm", RANDOM_SPECS[[outcome]]) %>%
        select(stratum, log_RR, ci_lower, ci_upper),
      by = "stratum", suffix = c("_obs", "_loo")
    ) %>%
      mutate(outcome = outcome, method = m)
  }))
}


##============================================================================##
## Tables ----
##============================================================================##

loo_all <- bind_rows(loo_all) %>% filter(SD_obs > 0, SD_loo > 0)

sd_agreement <- loo_all %>%
  group_by(outcome, method, realm, type) %>%
  summarise(n_records = n(),
            n_studies = n_distinct(Study_ID),
            RMSE_log10 = round(sqrt(mean((log10(SD_loo) - log10(SD_obs))^2)), 2),
            bias_log10 = round(mean(log10(SD_loo) - log10(SD_obs)), 2),
            .groups = "drop") %>%
  arrange(outcome, realm, type, method)


pooled <- bind_rows(pooled_all) %>%
  rename(realm = stratum) %>%
  mutate(same_conclusion =
           sign(log_RR_obs) == sign(log_RR_loo) &
           (ci_lower_obs > 0 | ci_upper_obs < 0) ==
           (ci_lower_loo > 0 | ci_upper_loo < 0)) %>%
  relocate(outcome, realm, method)

write_csv(sd_agreement, file.path(OUTDIR, "cv_SD_agreement.csv"))
write_csv(pooled,       file.path(OUTDIR, "cv_pooled_realm.csv"))
print(as.data.frame(sd_agreement))
print(as.data.frame(pooled))




## Final summary table:

sd_summary <- sd_agreement %>%
  mutate(RMSE_bias = sprintf("%.2f (%+.2f)", RMSE_log10, bias_log10)) %>%
  select(outcome, realm, method, type, n_records, RMSE_bias) %>%
  pivot_wider(names_from = type, values_from = c(n_records, RMSE_bias))

summary_cv <- pooled %>%
  left_join(sd_summary, by = c("outcome", "realm", "method")) %>%
  transmute(
    `Outcome / realm` = paste(outcome, realm, sep = " · "),
    Method = method,
    `SDs C/D` = paste(n_records_control, n_records_disturbed, sep = "/"),
    `RMSE (bias) C` = RMSE_bias_control,
    `RMSE (bias) D` = RMSE_bias_disturbed,
    `k (studies)` = sprintf("%d (%d)", k, n_studies),
    `Observed lnRR (95% CI)` = sprintf("%.2f (%.2f, %.2f)",
                                       log_RR_obs, ci_lower_obs, ci_upper_obs),
    `Imputed lnRR (95% CI)` = sprintf("%.2f (%.2f, %.2f)",
                                      log_RR_loo, ci_lower_loo, ci_upper_loo)
  )

writexl::write_xlsx(summary_cv, file.path(OUTDIR, "cv_summary.xlsx"))
