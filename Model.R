library(glmnet)
library(survival)
library(survminer)
library(timeROC)
library(ggplot2)
library(ggsci)
library(dplyr)

set.seed(2021)  # Fixed seed for exact 7:3 train/validation split reproducibility

# ==================== 1. Load expression matrix and clinical data ====================
# Replace these with your actual file paths if needed
exp_matrix <- read.csv("image_features_matrix.csv", row.names = 1, check.names = FALSE)  # All extracted image features
cli_data   <- read.delim("clinical_survival_data.txt", row.names = 1, check.names = FALSE)

# Ensure matching samples
common_samples <- intersect(rownames(exp_matrix), rownames(cli_data))
exp_matrix <- exp_matrix[common_samples, ]
cli_data   <- cli_data[common_samples, ]

# Clinical: convert days to years and rename
cli_data$OS.time <- cli_data$OS.time / 365
colnames(cli_data)[which(colnames(cli_data) == "OS.time")] <- "time"
colnames(cli_data)[which(colnames(cli_data) == "OS")]      <- "status"

# ==================== 2. 7:3 random split (exactly as in manuscript) ====================
train_idx <- sample(1:nrow(exp_matrix), size = 0.7 * nrow(exp_matrix))
train_exp <- exp_matrix[train_idx, ]
test_exp  <- exp_matrix[-train_idx, ]
train_cli <- cli_data[train_idx, ]
test_cli  <- cli_data[-train_idx, ]

# ==================== 3. Final 9 features after Boruta (hard-coded from Supplementary Table S7) ====================
final_9_features <- c("resnet1524", "resnet1517", "resnet954", "resnet1363",
                      "resnet1658", "resnet1587",
                      "SD_BBMinX", "SD_Loc_MIx_H", "SD_BBMaxX")

x_train <- as.matrix(train_exp[, final_9_features])
x_test  <- as.matrix(test_exp[,  final_9_features])
y_train <- Surv(train_cli$time, train_cli$status)

# ==================== 4. Ridge Cox regression (alpha=0) with 5-fold CV ====================
cv_ridge <- cv.glmnet(x_train, y_train, 
                      family = "cox", 
                      alpha = 0,          # Ridge regression
                      nfolds = 5,
                      type.measure = "C") # C-index optimized

# Best lambda
best_lambda <- cv_ridge$lambda.min

# Final model coefficients (exactly matching Table 2)
final_coefs <- coef(cv_ridge, s = "lambda.min")
coef_table <- as.data.frame(as.matrix(final_coefs))
colnames(coef_table) <- "Ridge_coefficient"
write.csv(coef_table, "Table2_Coefficients.csv", quote = FALSE)

print("Final 9 features and Ridge coefficients (Table 2):")
print(coef_table)

# Save final trained model
saveRDS(cv_ridge, file = "Final_Ridge_Model.rds")

# ==================== 5. Calculate IPS (Image-derived Prognostic Score) ====================
train_ips <- predict(cv_ridge, newx = x_train, s = "lambda.min", type = "link")[,1]
test_ips  <- predict(cv_ridge, newx = x_test,  s = "lambda.min", type = "link")[,1]

# Risk stratification using median of training cohort (as in manuscript)
median_cutoff <- median(train_ips)

train_risk <- data.frame(
  time = train_cli$time,
  status = train_cli$status,
  IPS = train_ips,
  Risk_group = ifelse(train_ips > median_cutoff, "High", "Low"),
  row.names = rownames(train_cli)
)

test_risk <- data.frame(
  time = test_cli$time,
  status = test_cli$status,
  IPS = test_ips,
  Risk_group = ifelse(test_ips > median_cutoff, "High", "Low"),
  row.names = rownames(test_cli)
)

# Save risk files
write.table(train_risk, "risk_training_cohort.txt",  sep = "\t", quote = FALSE, col.names = NA)
write.table(test_risk,  "risk_validation_cohort.txt", sep = "\t", quote = FALSE, col.names = NA)

# ==================== 6. KM plots (optional, for visual confirmation) ====================
plot_km <- function(data, title) {
  fit <- survfit(Surv(time, status) ~ Risk_group, data = data)
  ggsurvplot(fit, data = data,
             palette = c("#BB0021FF", "#008280FF"),
             pval = TRUE, pval.coord = c(0.1, 0.1),
             risk.table = TRUE,
             legend.title = "Risk Group",
             legend.labs = c("High", "Low"),
             xlab = "Time (years)",
             title = title,
             ggtheme = theme_bw())
}

# Uncomment to generate figures identical to manuscript Figure 5F & 5H
# km_train <- plot_km(train_risk, "Training Cohort")
# km_test  <- plot_km(test_risk,  "Validation Cohort")
# print(km_train)
# print(km_test)

# ==================== 7. Session info for full reproducibility ====================
writeLines(capture.output(sessionInfo()), "sessionInfo.txt")

cat("\n=== IPS model reproduction completed ===\n")
cat("Final model and all results have been saved.\n")
cat("Table 2 coefficients are in: Table2_Coefficients.csv\n")
cat("Training IPS & risk groups: risk_training_cohort.txt\n")
cat("Validation IPS & risk groups: risk_validation_cohort.txt\n")