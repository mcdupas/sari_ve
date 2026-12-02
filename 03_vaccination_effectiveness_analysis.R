# =============================================================================
# 03_vaccination_effectiveness_analysis.R
# VEBIS training project - influenza A(H1N1)pdm09 (synthetic data)
# =============================================================================

# vaccine effectiveness analysis for influenza A(H1N1)pdm09 using synthetic data
# VE = (1 - aOR) * 100, where aOR is the adjusted odds ratio
#                       of vaccination among cases vs controls
# aOR: cofounder-adjusted odds ratio of vaccination among cases vs controls
#      from logistic regression model.
#      adjuster for age, sex, at least one condition, onset date and country


# 1. Load required packages ----------------------------------------------------
library(dplyr)
library(ggplot2)

# 2. Load data -----------------------------------------------------------------
h1n1_cd1 <- readRDS("data/processed/H1N1_CD1.rds")
h1n1_cd2 <- readRDS("data/processed/H1N1_CD2.rds")


# 3. Prepare data for logistic regression -------------------------------------

# replace "Negative" with 0 and "Positive" with 1 in the flu_result column
h1n1_cd1 <- h1n1_cd1 %>%
  mutate(test_positive = ifelse(flu_result == "Negative", 0, 1))

h1n1_cd2 <- h1n1_cd2 %>%
  mutate(test_positive = ifelse(flu_result == "Negative", 0, 1))

# add a column comorbidity if the patient has at least one condition:
# "diabetes", "heart_disease", "lung_disease",
# "asthma", "immunodeficiency"
h1n1_cd1 <- h1n1_cd1 %>%
  mutate(comorbidity = ifelse(diabetes == 1 |
                                heart_disease == 1 |
                                lung_disease == 1 |
                                asthma == 1 |
                                immunodeficiency == 1, 1, 0))

h1n1_cd2 <- h1n1_cd2 %>%
  mutate(comorbidity = ifelse(diabetes == 1 |
                                heart_disease == 1 |
                                lung_disease == 1 |
                                asthma == 1 |
                                immunodeficiency == 1, 1, 0))

# add a new column for age group: 65–74, 75–84, 85–94, ≥95 yo
h1n1_cd1 <- h1n1_cd1 %>%
  mutate(age_group2 = case_when(
    age >= 65 & age <= 74 ~ "65-74",
    age >= 75 & age <= 84 ~ "75-84",
    age >= 85 & age <= 94 ~ "85-94",
    age >= 95 ~ "95+"
  ))


# add a new column with onset month (1–12) from onset date
h1n1_cd1 <- h1n1_cd1 %>%
  mutate(onset_month = as.numeric(format(as.Date(onset_date), "%m")))


# Verify the contingency table
table(h1n1_cd1$vaccinated, h1n1_cd1$test_positive)

# 4. Function to calculate VE and 95% CI
vaccine_effectiveness <- function(model, variable) {
  beta <- coef(model)[variable]
  SE <- summary(model)$coefficients[variable, "Std. Error"]

  # Odds ratio and 95% CI
  OR <- exp(beta)
  L <- exp(beta - 1.96 * SE)
  U <- exp(beta + 1.96 * SE)

  # Vaccine effectiveness and 95% CI
  VE <- (1 - OR) * 100
  VE_lower <- (1 - U) * 100
  VE_upper <- (1 - L) * 100

  list(VE = VE, VE_lower = VE_lower, VE_upper = VE_upper)
}

# 5. Unadjusted vaccine effectiveness
model_non_adj_cd1 <- glm(
  test_positive ~ vaccinated,
  data = h1n1_cd1,
  family = binomial(link = "logit")
)

summary(model_non_adj_cd1)


# Regression coefficient and standard error
ve <- vaccine_effectiveness(model_non_adj_cd1, "vaccinated")
# Display results
sprintf(
  "VE = %.1f%% (95%% CI: %.1f%% to %.1f%%)",
  ve$VE, ve$VE_lower, ve$VE_upper
)

# 6. Adjusted models and AIC comparison
# Model 1: linear age and onset date
model1 <- glm(
  test_positive ~ vaccinated + age + sex +
    comorbidity + onset_date + country,
  data = h1n1_cd1,
  family = binomial
)

# Model 2: categorical age
model2 <- glm(
  test_positive ~ vaccinated + age_group2 + sex +
    comorbidity + onset_date + country,
  data = h1n1_cd1,
  family = binomial
)

# Model 3: RCS with 3 knots
model3 <- glm(
  test_positive ~ vaccinated + ns(age, df = 2) +
    sex + comorbidity + onset_date + country,
  data = h1n1_cd1,
  family = binomial
)

# Model 4: RCS with 4 knots
model4 <- glm(
  test_positive ~ vaccinated + ns(age, df = 3) +
    sex + comorbidity + onset_date + country,
  data = h1n1_cd1,
  family = binomial
)

# Model 5: RCS with 5 knots
model5 <- glm(
  test_positive ~ vaccinated + ns(age, df = 4) +
    sex + comorbidity + onset_date + country,
  data = h1n1_cd1,
  family = binomial
)

# Compare models using AIC
AIC(model1, model2, model3, model4, model5)

# Select the best model based on AIC (lowest AIC value)
best_model <- which.min(AIC(model1, model2, model3, model4, model5))
best_model_name <- c("model1", "model2", "model3", "model4", "model5")[best_model]

# Test onset date as a categorical term vs. RCS
# "Onset date was modelled as a RCS (3–5 knots) or
# a categorical term based on month."

model_onset_cat <- glm(
  test_positive ~ vaccinated + ns(age, df = 4) + sex +
    comorbidity + factor(onset_month) + country,
  data = h1n1_cd1,
  family = binomial
)

# RCS with 3 knots
model_onset_rcs3 <- glm(
  test_positive ~ vaccinated + ns(age, df = 4) + sex +
    comorbidity + ns(onset_date, df = 2) + country,
  data = h1n1_cd1,
  family = binomial
)

# RCS with 4 knots
model_onset_rcs4 <- glm(
  test_positive ~ vaccinated + ns(age, df = 4) + sex +
    comorbidity + ns(onset_date, df = 3) + country,
  data = h1n1_cd1,
  family = binomial
)

# RCS with 5 knots
model_onset_rcs5 <- glm(
  test_positive ~ vaccinated + ns(age, df = 4) + sex +
    comorbidity + ns(onset_date, df = 4) + country,
  data = h1n1_cd1,
  family = binomial
)

# Compare all models
AIC(
  model_onset_cat,
  model_onset_rcs3,
  model_onset_rcs4,
  model_onset_rcs5
)


######### Adjusted logistic regression with confounders
model_adj_cd1 <- glm(test_positive ~ vaccinated +
                       age + sex + comorbidity + onset_date + country,
                     data = h1n1_cd1, family = binomial(link = "logit"))

summary(model_adj_cd1)

# Vaccine effectiveness and 95% CI
ve_adj <- vaccine_effectiveness(model_adj_cd1, "vaccinated")

# Display results
sprintf(
  "Adjusted VE = %.1f%% (95%% CI: %.1f%% to %.1f%%)",
  ve_adj$VE, ve_adj$VE_lower, ve_adj$VE_upper
)


