# DeLong
ROC performance of individual cytokines and combined panels
#1. Load packages
library(dplyr)
library(pROC)
library(boot)
library(tibble)


#2. Import and prepare patient-level data
raw <- read.csv(
  "patients-cty-readings.csv",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

# Remove empty columns
raw <- raw[, names(raw) != ""]

dat_all <- raw %>%
  transmute(
    Patient_ID,

    # Non-GI is reference; GI is positive event
    Cancer_site = factor(
      Cancer_site,
      levels = c("Non-GI", "GI")
    ),

    TNF = as.numeric(`TNF-α`),
    IP10 = as.numeric(`IP-10`),
    IL1b = as.numeric(`IL-1β`)
  )

#Check the data:  
table(dat_all$Cancer_site)

summary(dat_all[c("TNF", "IP10", "IL1b")])

colSums(is.na(dat_all))


#3. Create separate complete-case datasets
dat_ip10 <- dat_all %>%
  filter(
    !is.na(Cancer_site),
    !is.na(TNF),
    !is.na(IP10)
  ) %>%
  mutate(
    log_TNF = log1p(TNF),
    log_IP10 = log1p(IP10)
  )

dat_il1b <- dat_all %>%
  filter(
    !is.na(Cancer_site),
    !is.na(TNF),
    !is.na(IL1b)
  ) %>%
  mutate(
    log_TNF = log1p(TNF),
    log_IL1b = log1p(IL1b)
  )

#Check sample sizes:
nrow(dat_ip10)
table(dat_ip10$Cancer_site)

nrow(dat_il1b)
table(dat_il1b$Cancer_site)

#4. Fit models for TNF-α + IP-10
#4.1 Single-marker models
m_tnf_ip10_single <- glm(
  Cancer_site ~ log_TNF,
  data = dat_ip10,
  family = binomial
)

m_ip10_single <- glm(
  Cancer_site ~ log_IP10,
  data = dat_ip10,
  family = binomial
)

#4.2 Combined panel model
m_tnf_ip10_panel <- glm(
  Cancer_site ~ log_TNF + log_IP10,
  data = dat_ip10,
  family = binomial
)

#5. Fit models for TNF-α + IL-1β
#5.1 Single-marker models
m_tnf_il1b_single <- glm(
  Cancer_site ~ log_TNF,
  data = dat_il1b,
  family = binomial
)

m_il1b_single <- glm(
  Cancer_site ~ log_IL1b,
  data = dat_il1b,
  family = binomial
)

#5.2 Combined panel model
m_tnf_il1b_panel <- glm(
  Cancer_site ~ log_TNF + log_IL1b,
  data = dat_il1b,
  family = binomial
)

#6. Obtain odds ratios; TNF-α + IP-10
exp(
  cbind(
    OR = coef(m_tnf_ip10_panel),
    confint.default(m_tnf_ip10_panel)
  )
)

#Obtain odds ratios; TNF-α + IL-1β
exp(
  cbind(
    OR = coef(m_tnf_il1b_panel),
    confint.default(m_tnf_il1b_panel)
  )
)


#7. Calculate predicted probabilities; ip10
dat_ip10 <- dat_ip10 %>%
  mutate(
    p_tnf = predict(
      m_tnf_ip10_single,
      newdata = dat_ip10,
      type = "response"
    ),

    p_ip10 = predict(
      m_ip10_single,
      newdata = dat_ip10,
      type = "response"
    ),

    p_panel = predict(
      m_tnf_ip10_panel,
      newdata = dat_ip10,
      type = "response"
    )
  )
#il1b  
dat_il1b <- dat_il1b %>%
  mutate(
    p_tnf = predict(
      m_tnf_il1b_single,
      newdata = dat_il1b,
      type = "response"
    ),

    p_il1b = predict(
      m_il1b_single,
      newdata = dat_il1b,
      type = "response"
    ),

    p_panel = predict(
      m_tnf_il1b_panel,
      newdata = dat_il1b,
      type = "response"
    )
  )  
  
#8. Create ROC curves; TNF-α + IP-10  
roc_tnf_ip10_tnf <- roc(
  dat_ip10$Cancer_site,
  dat_ip10$p_tnf,
  quiet = TRUE
)

roc_tnf_ip10_ip10 <- roc(
  dat_ip10$Cancer_site,
  dat_ip10$p_ip10,
  quiet = TRUE
)

roc_tnf_ip10_panel <- roc(
  dat_ip10$Cancer_site,
  dat_ip10$p_panel,
  quiet = TRUE
)

#Create ROC curves; TNF-α + IL-1β
roc_tnf_il1b_tnf <- roc(
  dat_il1b$Cancer_site,
  dat_il1b$p_tnf,
  quiet = TRUE
)

roc_tnf_il1b_il1b <- roc(
  dat_il1b$Cancer_site,
  dat_il1b$p_il1b,
  quiet = TRUE
)

roc_tnf_il1b_panel <- roc(
  dat_il1b$Cancer_site,
  dat_il1b$p_panel,
  quiet = TRUE
)

#9. AUC and confidence intervals

auc_summary <- function(roc_object, model_name, n_patients) {
  
  ci <- ci.auc(roc_object)
  
  data.frame(
    Model = model_name,
    N = n_patients,
    AUC = as.numeric(auc(roc_object)),
    CI_low = as.numeric(ci[1]),
    CI_high = as.numeric(ci[3])
  )
}

#TNF-α + IP-10 results
auc_ip10_results <- rbind(
  auc_summary(
    roc_tnf_ip10_tnf,
    "TNF-alpha alone",
    nrow(dat_ip10)
  ),

  auc_summary(
    roc_tnf_ip10_ip10,
    "IP-10 alone",
    nrow(dat_ip10)
  ),

  auc_summary(
    roc_tnf_ip10_panel,
    "TNF-alpha + IP-10",
    nrow(dat_ip10)
  )
)

auc_ip10_results

#TNF-α + IL-1β results
auc_il1b_results <- rbind(
  auc_summary(
    roc_tnf_il1b_tnf,
    "TNF-alpha alone",
    nrow(dat_il1b)
  ),

  auc_summary(
    roc_tnf_il1b_il1b,
    "IL-1beta alone",
    nrow(dat_il1b)
  ),

  auc_summary(
    roc_tnf_il1b_panel,
    "TNF-alpha + IL-1beta",
    nrow(dat_il1b)
  )
)

auc_il1b_results

#10. Sensitivity, specificity, and likelihood ratios
#Function for cutoff and likelihood ratios
get_diagnostic_results <- function(
    roc_object,
    model_name,
    n_patients
) {
  
  best <- coords(
    roc_object,
    x = "best",
    best.method = "youden",
    ret = c(
      "threshold",
      "sensitivity",
      "specificity"
    ),
    transpose = FALSE
  )
  
  sensitivity <- best$sensitivity[1]
  specificity <- best$specificity[1]
  
  LR_positive <- sensitivity / (1 - specificity)
  LR_negative <- (1 - sensitivity) / specificity
  
  data.frame(
    Model = model_name,
    N = n_patients,
    Cutoff = best$threshold[1],
    Sensitivity = sensitivity,
    Specificity = specificity,
    LR_positive = LR_positive,
    LR_negative = LR_negative
  )
}

#TNF-α + IP-10 diagnostic results
diagnostic_ip10_results <- rbind(
  get_diagnostic_results(
    roc_tnf_ip10_tnf,
    "TNF-alpha alone",
    nrow(dat_ip10)
  ),

  get_diagnostic_results(
    roc_tnf_ip10_ip10,
    "IP-10 alone",
    nrow(dat_ip10)
  ),

  get_diagnostic_results(
    roc_tnf_ip10_panel,
    "TNF-alpha + IP-10",
    nrow(dat_ip10)
  )
)

diagnostic_ip10_results

#TNF-α + IL-1β diagnostic results
diagnostic_il1b_results <- rbind(
  get_diagnostic_results(
    roc_tnf_il1b_tnf,
    "TNF-alpha alone",
    nrow(dat_il1b)
  ),

  get_diagnostic_results(
    roc_tnf_il1b_il1b,
    "IL-1beta alone",
    nrow(dat_il1b)
  ),

  get_diagnostic_results(
    roc_tnf_il1b_panel,
    "TNF-alpha + IL-1beta",
    nrow(dat_il1b)
  )
)

diagnostic_il1b_results

#11. Paired DeLong tests;TNF-α + IP-10
delong_ip10_panel_vs_tnf <- roc.test(
  roc_tnf_ip10_panel,
  roc_tnf_ip10_tnf,
  method = "delong",
  paired = TRUE
)

delong_ip10_panel_vs_ip10 <- roc.test(
  roc_tnf_ip10_panel,
  roc_tnf_ip10_ip10,
  method = "delong",
  paired = TRUE
)

delong_ip10_panel_vs_tnf
delong_ip10_panel_vs_ip10

#Paired DeLong tests;TNF-α + IL-1β
delong_il1b_panel_vs_tnf <- roc.test(
  roc_tnf_il1b_panel,
  roc_tnf_il1b_tnf,
  method = "delong",
  paired = TRUE
)

delong_il1b_panel_vs_il1b <- roc.test(
  roc_tnf_il1b_panel,
  roc_tnf_il1b_il1b,
  method = "delong",
  paired = TRUE
)

delong_il1b_panel_vs_tnf
delong_il1b_panel_vs_il1b


#12. Bootstrap comparison of AUCs

bootstrap_auc_difference <- function(
    data,
    model_formula_1,
    model_formula_2,
    R = 2000
) {
  
  statistic <- function(data, indices) {
    
    d <- data[indices, , drop = FALSE]
    
    model_1 <- glm(
      model_formula_1,
      data = d,
      family = binomial
    )
    
    model_2 <- glm(
      model_formula_2,
      data = d,
      family = binomial
    )
    
    pred_1 <- predict(
      model_1,
      newdata = d,
      type = "response"
    )
    
    pred_2 <- predict(
      model_2,
      newdata = d,
      type = "response"
    )
    
    auc_1 <- as.numeric(
      auc(
        roc(d$Cancer_site, pred_1, quiet = TRUE)
      )
    )
    
    auc_2 <- as.numeric(
      auc(
        roc(d$Cancer_site, pred_2, quiet = TRUE)
      )
    )
    
    auc_1 - auc_2
  }
  
  boot(
    data = data,
    statistic = statistic,
    R = R
  )
}

#Bootstrap comparison: TNF-α + IP-10 versus TNF-α
set.seed(123)

boot_ip10_vs_tnf <- bootstrap_auc_difference(
  data = dat_ip10,
  model_formula_1 = Cancer_site ~ log_TNF + log_IP10,
  model_formula_2 = Cancer_site ~ log_TNF,
  R = 2000
)

boot_ip10_vs_tnf
boot.ci(
  boot_ip10_vs_tnf,
  type = c("perc", "bca")
)

#Bootstrap comparison: TNF-α + IP-10 versus IP-10
set.seed(123)

boot_ip10_vs_ip10 <- bootstrap_auc_difference(
  data = dat_ip10,
  model_formula_1 = Cancer_site ~ log_TNF + log_IP10,
  model_formula_2 = Cancer_site ~ log_IP10,
  R = 2000
)

boot_ip10_vs_ip10
boot.ci(
  boot_ip10_vs_ip10,
  type = c("perc", "bca")
)

#Bootstrap comparison: TNF-α + IL-1β versus TNF-α
set.seed(123)

boot_il1b_vs_tnf <- bootstrap_auc_difference(
  data = dat_il1b,
  model_formula_1 = Cancer_site ~ log_TNF + log_IL1b,
  model_formula_2 = Cancer_site ~ log_TNF,
  R = 2000
)

boot_il1b_vs_tnf
boot.ci(
  boot_il1b_vs_tnf,
  type = c("perc", "bca")
)

#Bootstrap comparison: TNF-α + IL-1β versus IL-1β
set.seed(123)

boot_il1b_vs_il1b <- bootstrap_auc_difference(
  data = dat_il1b,
  model_formula_1 = Cancer_site ~ log_TNF + log_IL1b,
  model_formula_2 = Cancer_site ~ log_IL1b,
  R = 2000
)

boot_il1b_vs_il1b
boot.ci(
  boot_il1b_vs_il1b,
  type = c("perc", "bca")
)


#13. Bootstrap optimism correction

optimism_corrected_auc <- function(
    data,
    formula,
    B = 2000
) {
  
  apparent_model <- glm(
    formula,
    data = data,
    family = binomial
  )
  
  apparent_pred <- predict(
    apparent_model,
    newdata = data,
    type = "response"
  )
  
  apparent_auc <- as.numeric(
    auc(
      roc(data$Cancer_site, apparent_pred, quiet = TRUE)
    )
  )
  
  optimism <- numeric(B)
  
  for (b in seq_len(B)) {
    
    index <- sample(
      seq_len(nrow(data)),
      replace = TRUE
    )
    
    train <- data[index, , drop = FALSE]
    test <- data[-unique(index), , drop = FALSE]
    
    if (
      nrow(test) < 5 ||
      length(unique(train$Cancer_site)) < 2 ||
      length(unique(test$Cancer_site)) < 2
    ) {
      optimism[b] <- NA
      next
    }
    
    fit <- glm(
      formula,
      data = train,
      family = binomial
    )
    
    train_pred <- predict(
      fit,
      newdata = train,
      type = "response"
    )
    
    test_pred <- predict(
      fit,
      newdata = test,
      type = "response"
    )
    
    train_auc <- as.numeric(
      auc(
        roc(train$Cancer_site, train_pred, quiet = TRUE)
      )
    )
    
    test_auc <- as.numeric(
      auc(
        roc(test$Cancer_site, test_pred, quiet = TRUE)
      )
    )
    
    optimism[b] <- train_auc - test_auc
  }
  
  mean_optimism <- mean(
    optimism,
    na.rm = TRUE
  )
  
  corrected_auc <- apparent_auc - mean_optimism
  
  data.frame(
    Apparent_AUC = apparent_auc,
    Mean_Optimism = mean_optimism,
    Optimism_Corrected_AUC = corrected_auc,
    Valid_Bootstrap_Replicates = sum(!is.na(optimism))
  )
}

#TNF-α + IP-10 optimism correction

set.seed(123)

optimism_ip10 <- optimism_corrected_auc(
  data = dat_ip10,
  formula = Cancer_site ~ log_TNF + log_IP10,
  B = 2000
)

optimism_ip10

#TNF-α + IL-1β optimism correction

set.seed(123)

optimism_il1b <- optimism_corrected_auc(
  data = dat_il1b,
  formula = Cancer_site ~ log_TNF + log_IL1b,
  B = 2000
)

optimism_il1b

#14. Plot the ROC curves;TNF-α + IP-10
png(
  filename = "ROC_TNF_IP10.png",
  width = 2000,
  height = 1800,
  res = 300
)

plot(
  roc_tnf_ip10_tnf,
  col = "blue",
  lwd = 3,
  main = "TNF-alpha and IP-10 ROC curves"
)

plot(
  roc_tnf_ip10_ip10,
  col = "red",
  lwd = 3,
  add = TRUE
)

plot(
  roc_tnf_ip10_panel,
  col = "darkgreen",
  lwd = 3,
  add = TRUE
)

abline(
  a = 0,
  b = 1,
  lty = 2,
  col = "gray50"
)

legend(
  "bottomright",
  legend = c(
    "TNF-alpha",
    "IP-10",
    "TNF-alpha + IP-10"
  ),
  col = c(
    "blue",
    "red",
    "darkgreen"
  ),
  lwd = 3,
  bty = "n"
)

dev.off()

#TNF-α + IL-1β
png(
  filename = "ROC_TNF_IL1beta.png",
  width = 2000,
  height = 1800,
  res = 300
)

plot(
  roc_tnf_il1b_tnf,
  col = "blue",
  lwd = 3,
  main = "TNF-alpha and IL-1beta ROC curves"
)

plot(
  roc_tnf_il1b_il1b,
  col = "orange",
  lwd = 3,
  add = TRUE
)

plot(
  roc_tnf_il1b_panel,
  col = "darkgreen",
  lwd = 3,
  add = TRUE
)

abline(
  a = 0,
  b = 1,
  lty = 2,
  col = "gray50"
)

legend(
  "bottomright",
  legend = c(
    "TNF-alpha",
    "IL-1beta",
    "TNF-alpha + IL-1beta"
  ),
  col = c(
    "blue",
    "orange",
    "darkgreen"
  ),
  lwd = 3,
  bty = "n"
)

dev.off()


##re5sults as tables:

#1. AUC table
auc_table <- function(roc_object, model_name, data) {
  
  ci <- ci.auc(roc_object)
  
  data.frame(
    Model = model_name,
    N = nrow(data),
    AUC = round(as.numeric(auc(roc_object)), 3),
    CI_low = round(as.numeric(ci[1]), 3),
    CI_high = round(as.numeric(ci[3]), 3)
  )
}

#TNF-α + IP-10
auc_ip10 <- rbind(
  auc_table(
    roc_tnf_ip10_tnf,
    "TNF-alpha alone",
    dat_ip10
  ),
  auc_table(
    roc_tnf_ip10_ip10,
    "IP-10 alone",
    dat_ip10
  ),
  auc_table(
    roc_tnf_ip10_panel,
    "TNF-alpha + IP-10",
    dat_ip10
  )
)
#TNF-α + IL-1β
auc_il1b <- rbind(
  auc_table(
    roc_tnf_il1b_tnf,
    "TNF-alpha alone",
    dat_il1b
  ),
  auc_table(
    roc_tnf_il1b_il1b,
    "IL-1beta alone",
    dat_il1b
  ),
  auc_table(
    roc_tnf_il1b_panel,
    "TNF-alpha + IL-1beta",
    dat_il1b
  )
)

#View both tables:

auc_ip10
auc_il1b

#2. Sensitivity, specificity, cutoff, LR+ and LR− table

diagnostic_table <- function(
    roc_object,
    model_name,
    data
) {
  
  best <- coords(
    roc_object,
    x = "best",
    best.method = "youden",
    ret = c(
      "threshold",
      "sensitivity",
      "specificity"
    ),
    transpose = FALSE
  )
  
  sensitivity <- best$sensitivity[1]
  specificity <- best$specificity[1]
  
  LR_positive <- sensitivity / (1 - specificity)
  LR_negative <- (1 - sensitivity) / specificity
  
  data.frame(
    Model = model_name,
    N = nrow(data),
    Cutoff = round(best$threshold[1], 3),
    Sensitivity = round(sensitivity, 3),
    Specificity = round(specificity, 3),
    LR_positive = round(LR_positive, 3),
    LR_negative = round(LR_negative, 3)
  )
}
#TNF-α + IP-10
diagnostic_ip10 <- rbind(
  diagnostic_table(
    roc_tnf_ip10_tnf,
    "TNF-alpha alone",
    dat_ip10
  ),
  diagnostic_table(
    roc_tnf_ip10_ip10,
    "IP-10 alone",
    dat_ip10
  ),
  diagnostic_table(
    roc_tnf_ip10_panel,
    "TNF-alpha + IP-10",
    dat_ip10
  )
)
#TNF-α + IL-1β
diagnostic_il1b <- rbind(
  diagnostic_table(
    roc_tnf_il1b_tnf,
    "TNF-alpha alone",
    dat_il1b
  ),
  diagnostic_table(
    roc_tnf_il1b_il1b,
    "IL-1beta alone",
    dat_il1b
  ),
  diagnostic_table(
    roc_tnf_il1b_panel,
    "TNF-alpha + IL-1beta",
    dat_il1b
  )
)

#View the tables:

diagnostic_ip10
diagnostic_il1b

#3. Combined manuscript table for AUC and diagnostic performance
performance_ip10 <- merge(
  auc_ip10,
  diagnostic_ip10,
  by = c("Model", "N")
)

performance_il1b <- merge(
  auc_il1b,
  diagnostic_il1b,
  by = c("Model", "N")
)

performance_ip10
performance_il1b

#To make one combined table:

performance_all <- rbind(
  cbind(Panel = "TNF-alpha + IP-10", performance_ip10),
  cbind(Panel = "TNF-alpha + IL-1beta", performance_il1b)
)

performance_all

#
4. DeLong comparison table
delong_table <- function(
    roc_panel,
    roc_single,
    panel_name,
    single_name
) {
  
  test <- roc.test(
    roc_panel,
    roc_single,
    method = "delong",
    paired = TRUE
  )
  
  data.frame(
    Panel = panel_name,
    Comparison = paste(
      panel_name,
      "versus",
      single_name
    ),
    Panel_AUC = round(as.numeric(auc(roc_panel)), 3),
    Single_AUC = round(as.numeric(auc(roc_single)), 3),
    AUC_difference = round(
      as.numeric(auc(roc_panel)) -
        as.numeric(auc(roc_single)),
      3
    ),
    DeLong_p = round(test$p.value, 4)
  )
}

#TNF-α + IP-10 DeLong results
delong_ip10 <- rbind(
  delong_table(
    roc_tnf_ip10_panel,
    roc_tnf_ip10_tnf,
    "TNF-alpha + IP-10",
    "TNF-alpha"
  ),
  delong_table(
    roc_tnf_ip10_panel,
    roc_tnf_ip10_ip10,
    "TNF-alpha + IP-10",
    "IP-10"
  )
)

#TNF-α + IL-1β DeLong results
delong_il1b <- rbind(
  delong_table(
    roc_tnf_il1b_panel,
    roc_tnf_il1b_tnf,
    "TNF-alpha + IL-1beta",
    "TNF-alpha"
  ),
  delong_table(
    roc_tnf_il1b_panel,
    roc_tnf_il1b_il1b,
    "TNF-alpha + IL-1beta",
    "IL-1beta"
  )
)

#Combined table:

delong_all <- rbind(
  delong_ip10,
  delong_il1b
)

delong_all

#5. Bootstrap table
#Assuming you already created:

boot_ip10_vs_tnf
boot_ip10_vs_ip10
boot_il1b_vs_tnf
boot_il1b_vs_il1b

#Use:

bootstrap_table <- function(
    boot_object,
    panel_name,
    comparison_name
) {
  
  percentile_ci <- boot.ci(
    boot_object,
    type = "perc"
  )
  
  bca_ci <- boot.ci(
    boot_object,
    type = "bca"
  )
  
  data.frame(
    Panel = panel_name,
    Comparison = comparison_name,
    Observed_AUC_difference =
      round(boot_object$t0, 3),
    Bootstrap_bias =
      round(mean(boot_object$t) - boot_object$t0, 3),
    Bootstrap_SE =
      round(sd(boot_object$t), 3),
    Percentile_low =
      round(percentile_ci$percent[4], 3),
    Percentile_high =
      round(percentile_ci$percent[5], 3),
    BCa_low =
      round(bca_ci$bca[4], 3),
    BCa_high =
      round(bca_ci$bca[5], 3)
  )
}

#Create the bootstrap table:

bootstrap_all <- rbind(
  bootstrap_table(
    boot_ip10_vs_tnf,
    "TNF-alpha + IP-10",
    "Panel versus TNF-alpha"
  ),
  bootstrap_table(
    boot_ip10_vs_ip10,
    "TNF-alpha + IP-10",
    "Panel versus IP-10"
  ),
  bootstrap_table(
    boot_il1b_vs_tnf,
    "TNF-alpha + IL-1beta",
    "Panel versus TNF-alpha"
  ),
  bootstrap_table(
    boot_il1b_vs_il1b,
    "TNF-alpha + IL-1beta",
    "Panel versus IL-1beta"
  )
)

bootstrap_all

#6. Odds-ratio table
or_table <- function(model, panel_name) {
  
  coefficient_table <- summary(model)$coefficients
  
  result <- data.frame(
    Predictor = rownames(coefficient_table),
    Estimate = coefficient_table[, "Estimate"],
    SE = coefficient_table[, "Std. Error"],
    P_value = coefficient_table[, "Pr(>|z|)"]
  )
  
  result$OR <- exp(result$Estimate)
  result$CI_low <- exp(
    result$Estimate - 1.96 * result$SE
  )
  result$CI_high <- exp(
    result$Estimate + 1.96 * result$SE
  )
  
  result$Panel <- panel_name
  
  result <- result[, c(
    "Panel",
    "Predictor",
    "OR",
    "CI_low",
    "CI_high",
    "P_value"
  )]
  
  result$OR <- round(result$OR, 3)
  result$CI_low <- round(result$CI_low, 3)
  result$CI_high <- round(result$CI_high, 3)
  result$P_value <- round(result$P_value, 4)
  
  result
}

#Create the odds-ratio table:

or_all <- rbind(
  or_table(
    m_tnf_ip10_panel,
    "TNF-alpha + IP-10"
  ),
  or_table(
    m_tnf_il1b_panel,
    "TNF-alpha + IL-1beta"
  )
)

or_all


#7. Export all tables to CSV
write.csv(
  performance_all,
  "Table_biomarker_performance.csv",
  row.names = FALSE
)

write.csv(
  delong_all,
  "Table_DeLong_comparisons.csv",
  row.names = FALSE
)

write.csv(
  bootstrap_all,
  "Table_bootstrap_comparisons.csv",
  row.names = FALSE
)

write.csv(
  or_all,
  "Table_logistic_regression_ORs.csv",
  row.names = FALSE
)
