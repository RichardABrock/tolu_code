# load packages
library(naniar)
library(lavaan)
library(lavaan.mi) # for cfa.mi
library(mice) # for imputation
library(lattice) # for plotting
library(semPlot) # for plotting SEM
library(psych) # for KMO test
library(tidyverse)


# load files
KCL_data <- read.csv("/Users/k1765032/Library/CloudStorage/OneDrive-King\'sCollegeLondon/Tolu/analysis/raw_files/Physics Survey London (1).csv")
Notts_Glasgow_data <- read.csv("/Users/k1765032/Library/CloudStorage/OneDrive-King\'sCollegeLondon/Tolu/analysis/raw_files/Physics Survey Notts and Glasgow (1).csv")

survey_data <- rbind(KCL_data, Notts_Glasgow_data)  %>%
  mutate(across(everything(), ~ na_if(.x, "")))   # set empty cells to NA

# tidy gender data
survey_data <- survey_data %>%
  mutate(Q13 = case_when(
    Q13 == "Male" ~ 0,
    Q13 == "Female" ~ 1,
    Q13 == "Prefer not to say" ~ NA_real_,
    TRUE ~ NA_real_
  ))


# checking missingness
miss_var_summary(survey_data)
gg_miss_var(survey_data, show_pct = TRUE)
# Some items with lots of missing data
# check repsondents with missing data
miss_case_summary(survey_data)
gg_miss_case(survey_data)

gg_miss_upset(survey_data, nsets = 10)

vis_miss(survey_data, cluster = TRUE)

# add identifiers to the data frame

survey_data <- survey_data %>%
  mutate(respondent_id = row_number())

# workflow here
# 1 Assess the extent of missingness

# select numeric items
survey_items <- survey_data %>%
  slice_tail(n = nrow(survey_data) -2) %>% # remove the first two rows which are not survey responses
  select(matches("_[1-7]$"))%>% # pulls survey questions
  mutate(across(everything(), ~ recode(.x, 
    "Strongly agree" = 5,
    "Somewhat agree" = 4,
    "Neither agree nor disagree" = 3,
    "Somewhat disagree" = 2,
    "Somewhat Disagree" = 2,
    "Strongly disagree" = 1,
    "Strongly Disagree" = 1,
    .default = NA_real_))) # recode Likert responses to numeric values

mcar_test(survey_items)
# p-value = 0.01 , suggesting that the data are not missing completely at random (MCAR). 
# This means that the missingness is  related to the observed or unobserved data, should impute

# 2 Run Little's MCAR test, but also examine whether incomplete responses are associated with observed respondent characteristics.
# 3. Classify respondents by completion
#  100%	Retain
#  80–99%	Retain; consider available-item scoring
#  50–79%	Investigate; consider multiple imputation
#  Below 50%	Consider excluding from the relevant analysis
   
missing_respondents_tbl <- survey_data %>%
  mutate(missing_count = rowSums(is.na(.))) %>%
  mutate(not_missing_count = rowSums(!is.na(.))) %>%
  mutate(percent_missing = missing_count / (missing_count + not_missing_count) * 100) %>%
  arrange(desc(percent_missing)) 

high_missing_respondents <- missing_respondents_tbl %>%
  filter(percent_missing > 50) %>%
  pull(respondent_id)
length(high_missing_respondents) # 62 respondents with more than 50% missing data

intermediate_missing_respondents <- missing_respondents_tbl %>%
  filter(percent_missing <= 50 & percent_missing < 80) %>%
  pull(respondent_id)
length(intermediate_missing_respondents) # 269 respondents with 50-80% missing data


# Run multiple imputation

imputation_data <- survey_items %>%
   mutate(respondent_id = row_number()) %>%
   filter(respondent_id %in% intermediate_missing_respondents) %>% # include respondents with more than 50% missing data but less than 80%
  select(-respondent_id) # remove respondent_id for imputation

# look for low variance items
# Number of distinct observed values per variable
imputation_data %>%
  summarise(across(
    everything(),
    ~ n_distinct(.x, na.rm = TRUE)
  ))

# impute

imp <- mice(
  imputation_data,
  m = 30,
  maxit = 20,
  method = "pmm",
  seed = 1234)


# 4. Impute items
# 5. Run a sensitivity analysis

# check convergence of the imputation model
plot(imp)
# Good
# Stable, overlapping, fluctuating chains

# - Lines fluctuate around a relatively stable level.
# - No consistent upward or downward trend.
# - Chains overlap and mix with one another.
# - No individual chain behaving very differently from the others.
# Concerning
# Trends, separation or instability

# - Lines consistently increase or decrease.
# - Chains remain separated from one another.
# - Large sudden jumps or erratic behaviour.
# - Chains appear to be settling at different levels.
# compare the distributions of the imputed and observed data
densityplot(imp)
# Look for similar distributions between the observed and imputed data. If the distributions are similar, it suggests that the imputation model is appropriate. If the distributions are different, it may indicate that the imputation model is not appropriate and needs to be revised.
# - Blue line: distribution of observed responses.
# - Red lines: distributions of imputed responses across the multiple imputed datasets.

# plotting
items <- names(survey_items)

# pivot imputations 1:30 only (include = FALSE drops .imp == 0)
survey_long_all <- complete(imp, "long", include = FALSE) %>%
  select(.imp, .id, all_of(items)) %>%
  left_join(
    survey_data[-c(1:2),] %>%
      filter(Q4 %in% c("Kings College London", "University of Nottingham", "University of Glasgow", "Imperial College London")) %>%
      mutate(.id = row_number()) %>%
      select(-all_of(items)),
    by = ".id")

# Mean per item within each imputation, then summarized across m = 30
item_summary <- survey_long_all %>%
  select(.imp, .id, all_of(items), Q4) %>%
  pivot_longer(
    cols = all_of(items),
    names_to = "item",
    values_to = "score") %>%
  mutate(score_num = as.numeric(as.character(score))) %>%
  group_by(.imp, item, Q4) %>%
  summarise(imp_mean = mean(score_num, na.rm = TRUE), .groups = "drop") %>%
  group_by(item, Q4) %>%
  summarise(
    mean_score = mean(imp_mean),
    lower = quantile(imp_mean, 0.025),
    upper = quantile(imp_mean, 0.975),
    .groups = "drop" ) %>%
  mutate(item = factor(item, levels = items))

ggplot(item_summary, aes(x = item, y = mean_score)) +
  geom_pointrange(aes(ymin = lower, ymax = upper), colour = "#2B5C8F", linewidth = 0.6) +
  labs(x = NULL,
    y = "Mean Likert score (across m = 30 imputations)",
    caption = "Points show mean across 30 imputations; bars show 2.5th–97.5th percentile of imputation means."
  ) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  facet_wrap(~Q4)  

# Running an SEM on the imputed data set

model <- '
  # Measurement model
  self_ef =~ Q29_1 + Q29_2 + Q29_3 + Q29_4
  # interest of motivation
  int_mot =~ Q18_1 + Q18_2 + Q18_3 + Q18_4
  # recoognition
  recog =~ Q19_1 + Q19_2 + Q19_3
  # sense of belonging
  sense_bel =~ Q5_1 + Q5_2 + Q5_3 + Q5_4 + Q5_5'

# checks before fitting cfa

# check item correlations

cfa_items <- c(
  "Q29_1", "Q29_2", "Q29_3", "Q29_4",
  "Q18_1", "Q18_2", "Q18_3", "Q18_4",
  "Q19_1", "Q19_2", "Q19_3",
  "Q5_1",  "Q5_2",  "Q5_3",  "Q5_4",  "Q5_5"
)
sem_ordered_items <- c(cfa_items, "Q17_1")
m <- imp$m

# Combined polychoric correlation matrix averaged across m imputations
poly_combined_list <- lapply(seq_len(m), function(i) {
  complete(imp, action = i) %>%
    select(all_of(all_items)) %>%
    lavCor(ordered = TRUE)
})

poly_combined <- Reduce("+", poly_combined_list) / m

# some things to be concerned about here:
# r = 0.858 between Q18_1 and Q18_2 is quite high. Check whether the wording of those two items is nearly redundant—in CFA, very high item-pair correlations often produce 
# residual covariance or Heywood/estimation strain depending on sample size and estimator.

# Overall and per-item KMO across imputations
kmo_combined <- lapply(poly_combined_list, KMO)
mean(sapply(kmo_combined, function(x) x$MSA))
rowMeans(sapply(kmo_combined, function(x) x$MSAi))
# generally look ok
# Bartlett's test across imputations
n_obs <- nrow(complete(imp, action = 1))
bartlett_combined <- lapply(poly_combined_list, function(R) {
  cortest.bartlett(R, n = n_obs)
})
data.frame(
  mean_chisq = mean(sapply(bartlett_combined, function(x) x$chisq)),
  df         = bartlett_combined[[1]]$df,
  max_p      = max(sapply(bartlett_combined, function(x) x$p.value))
)
# p-value = 0 which looks good

# set items as ordered factors
# Align respondent_id to the post-slice_tail rows used for imputation
survey_items_rows <- survey_data %>%
  slice_tail(n = nrow(survey_data) - 2) %>%
  mutate(post_slice_row = row_number())

# 2. Identify the exact 269 rows retained for imputation
# (If imputation_data already exists and has 269 rows, match directly to its row indices)
retained_rows <- survey_items_rows %>%
  filter(respondent_id %in% intermediate_missing_respondents) %>%
  slice_head(n = nrow(complete(imp, 1)))

stopifnot(nrow(retained_rows) == nrow(complete(imp, 1)))

lookup_vars <- retained_rows %>%
  mutate(
    imp_row_id = row_number(),
    Q13 = suppressWarnings(as.numeric(as.character(Q13)))
  ) %>%
  select(imp_row_id, any_of(c("Q13", "Q17_1")))

imp_list <- lapply(seq_len(imp$m), function(i) {
  d <- complete(imp, action = i)
  d$imp_row_id <- seq_len(nrow(d))

  # Attach only columns not already present in d
  cols_to_add <- setdiff(names(lookup_vars), c("imp_row_id", names(d)))
  if (length(cols_to_add) > 0) {
    d <- left_join(
      d,
      select(lookup_vars, imp_row_id, all_of(cols_to_add)),
      by = "imp_row_id"
    )
  }

  # Set Likert items as ordered factors
  d[sem_ordered_items] <- lapply(d[sem_ordered_items], ordered)

  # Guarantee Q13 is numeric
  d$Q13 <- suppressWarnings(as.numeric(as.character(d$Q13)))

  d %>% select(-imp_row_id)
})

# Confirm Q13 is num and Likert items are Ord.factor across all 269 rows
str(imp_list[[1]][c("Q13", "Q17_1", cfa_items)])
table(imp_list[[1]]$Q13, useNA = "ifany")

# fit the model to each imputed dataset
# lavan.mi has a nice function for this
# Fit across all m = 30 imputations directly from the mids object
fit_mi <- cfa.mi(
  model = model,
  data = imp_list,
  ordered   = cfa_items,
  estimator = "WLSMV",
   std.lv = TRUE # optional: fixes latent variances to 1 for scale identification
)
summary(fit_mi, standardized = TRUE, fit.measures = TRUE)
# Fit Measure                 Standard / Unscaled    Scaled / Robust         Benchmark
# -------------------------------------------------------------------------------------------------
# Chi-square (df)             149.68 (98), p = .001  198.93 (98), p < .001   Chi-square/df = 2.03 (<= 3.00)
# CFI                         .974                   .891 (Robust: NA)       >= .90 acceptable, >= .95 good
# TLI                         .968                   .867 (Robust: NA)       >= .90 acceptable, >= .95 good
# RMSEA (90% CI)              .044 (.029 - .058)     .062 (.050 - .074)      <= .08 acceptable, <= .06 good
# Robust RMSEA (90% CI)       --                     .104 (.087 - .121)      <= .08 acceptable, <= .06 good
# SRMR                        .079                   .079                    <= .08 good
# WRMR                        .902                   .902                    <= 1.00 good

# Overall, the ordinal DWLS/WLSMV four-factor model (n = 269, m = 30 imputations, D2 pooling) 
# shows strong standardized factor loadings across all 16 items (.582 to .965, including Q19_3 jumping 
#   to .742), while scaled global fit is mixed: scaled RMSEA (.062), SRMR (.079), and WRMR (.902) 
#   meet conventional thresholds, whereas scaled CFI (.891), scaled TLI (.867), and Robust RMSEA (.104)
#    fall below standard cutoffs (note that pool.robust = TRUE in lavaan.mi is often preferred for pooling robust 
#     DWLS statistics rather than applying scaled corrections after D2 pooling).

# plot
semPaths(fit_mi, what = "std", layout = "tree", rotation = 2, edge.label.cex = 0.8, sizeMan = 6, sizeLat = 8, nCharNodes = 0)
# Extract pooled fit measures or parameter estimates individually

# fit SEM
full_sem <- '
  # Measurement model
  self_ef =~ Q29_1 + Q29_2 + Q29_3 + Q29_4
  # interest of motivation
  int_mot =~ Q18_1 + Q18_2 + Q18_3 + Q18_4
  # recoognition
  recog =~ Q19_1 + Q19_2 + Q19_3
  # sense of belonging
  sense_bel =~ Q5_1 + Q5_2 + Q5_3 + Q5_4 + Q5_5
  
  # Structural model
  int_mot ~ self_ef + Q13
  recog   ~ int_mot + self_ef + Q13
  Q17_1   ~ recog + int_mot + self_ef + sense_bel + Q13'

# note Q13 = gender
# Q17_1 = "see myself as a physicist"

# 1. Check minimum non-zero category counts across all sem_ordered_items (where Q13 is non-missing)
lapply(sem_ordered_items, function(var) {
  counts <- sapply(imp_list, function(d) {
    as.numeric(table(d[[var]][!is.na(d$Q13)]))
  })
  setNames(apply(counts, 1, min), levels(imp_list[[1]][[var]]))
})

# 2. Helper to merge lowest category ("1") into "2" (adjust if a different level is 0)
collapse_bottom <- function(x) {
  lvls <- levels(x)
  collapsed <- fct_collapse(factor(x, levels = lvls), "2" = c("1", "2"))
  ordered(collapsed, levels = setdiff(lvls, "1"))
}

imp_list_fixed <- lapply(imp_list, function(d) {
  d$Q18_1 <- collapse_bottom(d$Q18_1)
  d
})


fit_sem_mi <- sem.mi(
  model = full_sem,
  data = imp_list_fixed,
  ordered   = sem_ordered_items,
  estimator = "WLSMV",
  std.lv = TRUE # optional: fixes latent variances to 1 for scale identification
)

# summary(fit_sem_mi, standardized = TRUE, fit.measures = TRUE)
# Fit Measure           Standard   Scaled     Benchmark
# ---------------------------------------------------------------------------------
# Chi-square (df)       281.83     318.19     df = 126, p < .001 (ratio: 2.24 / 2.53)
# CFI                   .941       .839       >= .90 acceptable, >= .95 good
# TLI                   .936       .827       >= .90 acceptable, >= .95 good
# RMSEA (90% CI)        .075       .083       .063-.087 (std) / .072-.095 (scaled)
# SRMR                  .087       .087       <= .08 good
# WRMR                  1.132      1.132      <= 1.00 good

# Structural Paths (Std.all / b / p):
#   int_mot ~ self_ef   .571 /  0.707 / p < .001
#   int_mot ~ Q13      -.147 / -0.364 / p = .085
#   recog   ~ self_ef   .732 /  1.134 / p < .001
#   recog   ~ int_mot  -.027 / -0.034 / p = .801
#   recog   ~ Q13      -.266 / -0.825 / p = .006
#   Q17_1   ~ int_mot   .541 /  0.447 / p < .001
#   Q17_1   ~ recog     .459 /  0.303 / p = .003
#   Q17_1   ~ sense_bel .222 /  0.227 / p = .021
#   Q17_1   ~ self_ef  -.297 / -0.303 / p = .228
#   Q17_1   ~ Q13      -.005 / -0.011 / p = .951
#   self_ef ~~ sense_bel r = .712 (p < .001)

# In the ordinal DWLS/WLSMV SEM (n = 220 used of 269 total, m = 30 imputations, D2 pooling), 
# measurement loadings remain strong (.578 to .974), standard CFI (.941) and TLI (.936) are 
# acceptable while scaled fit indices (.839 CFI, .827 TLI, .083 RMSEA, .087 SRMR, 1.132 WRMR) are 
# weaker, and Q17_1 ("see myself as a physicist") is predicted by interest/motivation, recognition, 
# and sense of belonging.
semPaths(fit_sem_mi, 
          what = "std", 
          layout = "tree", 
          rotation = 2, 
          edge.label.cex = 0.8, 
          sizeMan = 6, 
          sizeLat = 8, 
          nCharNodes = 0)

# we can plot only the structural model by setting manifests = FALSE and structural = TRUE. This will hide the observed variables and only show the latent variables and their relationships.
semPaths(
  fit_sem_mi,
  what = "std",
  structural = TRUE,
  residuals = FALSE,
  layout = "tree",       
  edge.label.cex = 0.9,
  sizeLat = 10,
  nCharNodes = 0,
  posCol = c("#0072B2", "#D55E00")
)
