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

h1n1_cd2 <- h1n1_cd2 %>%
  mutate(age_group2 = case_when(
    age >= 65 & age <= 74 ~ "65-74",
    age >= 75 & age <= 84 ~ "75-84",
    age >= 85 & age <= 94 ~ "85-94",
    age >= 95 ~ "95+"
  ))


# add a new column with onset month (1–12) from onset date
h1n1_cd1 <- h1n1_cd1 %>%
  mutate(onset_month = format(onset_date, "%Y-%m"))

h1n1_cd2 <- h1n1_cd2 %>%
  mutate(onset_month = format(onset_date, "%Y-%m"))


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
# Function to test all combinations of age and onset date options
test_models <- function(data, options_age, options_onset) {
  # Create an empty table to store AIC results
  aic_results <- data.frame()

  # Test all combinations
  for (age_option in options_age) {
    for (onset_option in options_onset) {

      model_formula <- as.formula(paste(
        "test_positive ~ vaccinated +", age_option,
        "+ sex + comorbidity +",
        onset_option, "+ country"
      ))

      model <- glm(
        model_formula,
        data = data,
        family = binomial
      )

      # Save AIC results
      aic_results <- rbind(
        aic_results,
        data.frame(
          age = age_option,
          onset = onset_option,
          AIC = AIC(model),
          n = nobs(model)
        )
      )
    }
  }
  return(aic_results)
}

# Define age and onset date options
options_age <- c(
  "age",
  "age_group2",
  "splines::ns(age, df = 2)",
  "splines::ns(age, df = 3)",
  "splines::ns(age, df = 4)"
)

options_onset <- c(
  "factor(onset_month)",
  "splines::ns(onset_date, df = 2)",
  "splines::ns(onset_date, df = 3)",
  "splines::ns(onset_date, df = 4)"
)


# Sort models by AIC
aic_results <- test_models(h1n1_cd1, options_age, options_onset) %>%
  arrange(AIC)

# Select best combination
best_age <- aic_results$age[1]
best_onset <- aic_results$onset[1]

# Create final model formula
best_formula <- as.formula(paste(
  "test_positive ~ vaccinated +", best_age,
  "+ sex + comorbidity +",
  best_onset, "+ country"
))

# Fit the final model
best_model_cd1 <- glm(
  best_formula,
  data = h1n1_cd1,
  family = binomial
)

summary(best_model_cd1)


ve_adj_cd1 <- vaccine_effectiveness(
  best_model_cd1,
  "vaccinated"
)

sprintf(
  "Adjusted VE = %.1f%% (95%% CI: %.1f%% to %.1f%%)",
  ve_adj_cd1$VE,
  ve_adj_cd1$VE_lower,
  ve_adj_cd1$VE_upper
)

# Replicate for CD2 dataset
model_non_adj_cd2 <- glm(
  test_positive ~ vaccinated,
  data = h1n1_cd2,
  family = binomial
)

ve_non_adj_cd2 <- vaccine_effectiveness(
  model_non_adj_cd2,
  "vaccinated"
)



aic_results_cd2 <- test_models(h1n1_cd2, options_age, options_onset) %>%
  arrange(AIC)

best_age_cd2 <- aic_results_cd2$age[1]
best_onset_cd2 <- aic_results_cd2$onset[1]

best_formula_cd2 <- as.formula(paste(
  "test_positive ~ vaccinated +", best_age_cd2,
  "+ sex + comorbidity +",
  best_onset_cd2, "+ country"
))

best_model_cd2 <- glm(
  best_formula_cd2,
  data = h1n1_cd2,
  family = binomial
)

summary(best_model_cd2)

ve_adj_cd2 <- vaccine_effectiveness(
  best_model_cd2,
  "vaccinated"
)

sprintf(
  "Adjusted VE = %.1f%% (95%% CI: %.1f%% to %.1f%%)",
  ve_adj_cd2$VE,
  ve_adj_cd2$VE_lower,
  ve_adj_cd2$VE_upper
)


# 7. Compare vaccine effectiveness between CD1 and CD2 ------------

results <- data.frame(
  definition = c("SARI-CD1", "SARI-CD2"),
  n = c(nrow(h1n1_cd1), nrow(h1n1_cd2)),
  cases = c(
    sum(h1n1_cd1$test_positive),
    sum(h1n1_cd2$test_positive)
  ),
  VE = c(ve_adj_cd1$VE, ve_adj_cd2$VE),
  CI_lower = c(ve_adj_cd1$VE_lower, ve_adj_cd2$VE_lower),
  CI_upper = c(ve_adj_cd1$VE_upper, ve_adj_cd2$VE_upper)
)

print(results)

# Difference in VE between CD2 and CD1
ve_difference <- ve_adj_cd2$VE - ve_adj_cd1$VE

cat("VE difference:", round(ve_difference, 1),
    "percentage points\n")
    