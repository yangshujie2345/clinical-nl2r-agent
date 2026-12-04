# 加载必需的包
library(tidyverse)
library(data.table)
library(janitor)
library(lubridate)
library(readxl)
library(openxlsx)
library(jsonlite)
library(DBI)
library(RPostgres)
library(RSQLite)
library(odbc)
library(MASS)
library(glmnet)
library(caret)
library(tidymodels)
library(leaps)
library(psych)
library(survival)
library(survminer)
library(rms)
library(pROC)
library(cmprsk)
library(forestplot)
library(gtsummary)
library(kableExtra)
library(plotly)
library(ggrepel)
library(broom)
library(modelr)
library(timeROC)  # 若未安装请使用 install.packages("timeROC")

# ---------- 路径定义 ----------
data_path <- ""
output_dir <- ""
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

# ---------- 1. 数据读取与预处理 ----------
raw <- fread(data_path, data.table = FALSE)

# 转换类型，定义 MSALD 人群 (maf_5 >= 0)，保留所需变量
df <- raw %>%
  dplyr::mutate(
    permth_int = as.numeric(permth_int),
    mortstat   = as.numeric(mortstat),
    sex        = as.factor(sex),
    race_ethnicity = as.factor(race_ethnicity),
    dplyr::across(
      c(age, bmi, waist_circumference, sbp, dbp,
        total_cholesterol, serum_triglycerides, 
        fasting_blood_glucose, aspartate_aminotransferase,
        alanine_aminotransferase, alkaline_phosphatase,
        gamma_glutamyl_transferase, platelet, total_bilirubin,
        total_protein, creatinine, blood_urea_nitrogen),
      ~ as.numeric(as.character(.))
    )
  ) %>%
  dplyr::filter(maf_5 >= 0) %>%                     # MSALD 人群
  dplyr::filter(!is.na(permth_int), !is.na(mortstat))

# 筛选所需变量并删除缺失值
df_sub <- df %>%
  dplyr::select(
    mortstat, permth_int,
    age, sex, race_ethnicity,
    bmi, waist_circumference,
    sbp, dbp,
    total_cholesterol, serum_triglycerides,  fasting_blood_glucose,
    aspartate_aminotransferase, alanine_aminotransferase,
    alkaline_phosphatase, gamma_glutamyl_transferase,
    platelet, total_bilirubin, total_protein,
    creatinine, blood_urea_nitrogen
  ) %>%
  tidyr::drop_na()

cat("MSALD 人群完整病例数:", nrow(df_sub), "\n")

# ---------- 2. rms 环境初始化 ----------
dd <- rms::datadist(df_sub)
options(datadist = "dd")

# ---------- 3. 候选变量名称 ----------
candidate_vars <- c(
  "age", "sex", "race_ethnicity",
  "bmi", "waist_circumference",
  "sbp", "dbp",
  "total_cholesterol", "serum_triglycerides",  
  "fasting_blood_glucose",
  "aspartate_aminotransferase", "alanine_aminotransferase",
  "alkaline_phosphatase", "gamma_glutamyl_transferase",
  "platelet", "total_bilirubin", "total_protein",
  "creatinine", "blood_urea_nitrogen"
)

# ---------- 4. 全模型拟合 ----------
full_formula <- as.formula(
  paste("Surv(permth_int, mortstat) ~",
        paste(candidate_vars, collapse = " + "))
)
full_cph <- rms::cph(full_formula, data = df_sub,
                     x = TRUE, y = TRUE, surv = TRUE,
                     iter.max = 100)   # 显式设置迭代上限

# ---------- 5. 向后逐步回归 (p 值剔除, sls=0.05) ----------
bw <- rms::fastbw(full_cph, rule = "p", sls = 0.05, type = "residual")
cat("\n逐步回归结果：\n")
print(bw)

final_vars <- bw$names.kept
cat("\n最终入选变量:\n")
print(final_vars)

# 如果没有变量保留则报错
if (length(final_vars) == 0) {
  stop("逐步回归后无变量保留，分析终止。")
}

# ---------- 6. 最终模型拟合 ----------
final_formula <- as.formula(
  paste("Surv(permth_int, mortstat) ~",
        paste(final_vars, collapse = " + "))
)

# rms::cph 用于后续校准曲线和 VIF 计算
final_cph <- rms::cph(final_formula, data = df_sub,
                      x = TRUE, y = TRUE, surv = TRUE,
                      iter.max = 100)

# survival::coxph 用于标准的 broom::tidy 提取
final_cox <- survival::coxph(final_formula, data = df_sub)

# ---------- 7. 输出 1: 变量、HR、95%CI、p 值 ----------
hr_table <- broom::tidy(final_cox, exponentiate = TRUE, conf.int = TRUE) %>%
  dplyr::rename(
    HR        = estimate,
    Lower_95  = conf.low,
    Upper_95  = conf.high,
    P_value   = p.value
  ) %>%
  dplyr::select(term, HR, Lower_95, Upper_95, P_value)

cat("\n--- 最终模型系数表 ---\n")
print(hr_table)
write.csv(hr_table, file.path(output_dir, "final_model_HR_table.csv"), row.names = FALSE)

# ---------- 8. 输出 2: 模型整体性能 ----------
# C-index (concordance)
conc <- survival::concordance(final_cox)
c_index <- conc$concordance
c_se    <- sqrt(conc$var)
c_lower <- c_index - 1.96 * c_se
c_upper <- c_index + 1.96 * c_se
cat("\nC-index:", round(c_index, 4),
    " 95%CI:", round(c_lower, 4), "-", round(c_upper, 4), "\n")

# AIC, BIC
aic_val <- stats::AIC(final_cox)
bic_val <- stats::BIC(final_cox)
cat("AIC:", round(aic_val, 2), "  BIC:", round(bic_val, 2), "\n")

performance_df <- data.frame(
  Metric = c("C-index", "C-index_lower", "C-index_upper", "AIC", "BIC"),
  Value  = c(c_index, c_lower, c_upper, aic_val, bic_val)
)
write.csv(performance_df, file.path(output_dir, "model_performance.csv"), row.names = FALSE)

# ---------- 9. 输出 3: 时间依赖 ROC (timeROC) ----------
# 计算风险得分
risk_score <- predict(final_cox, type = "risk")

max_time <- max(df_sub$permth_int, na.rm = TRUE)

# 定义时间节点：5年(60月)、10年(120月)，以及最大可行随访时间
t1 <- 60
t2 <- 120
# 如果最长随访 >= 240 月（20年）则用240，否则用 max_time - 1（确保小于最大随访）
if (max_time >= 240) {
  t3 <- 240
} else {
  t3 <- max_time - 1
}
# 确保 t3 大于 t2，否则调整
if (t3 <= t2) {
  t3 <- max_time - 1
  if (t3 <= t1) {
    # 若数据随访很短，只保留可用的时间点
    t3 <- max_time - 1
  }
}

times_vec <- unique(c(t1, t2, t3))
# 只保留 <= max_time 且 > 0 的时间点
times_vec <- times_vec[times_vec > 0 & times_vec <= max_time]
if (length(times_vec) < 2) {
  # 若可用时间点少于两个，增加一个中间点
  times_vec <- c(30, 60, 90)  # 应急处理
  times_vec <- times_vec[times_vec > 0 & times_vec <= max_time]
}

cat("用于 timeROC 的时间点(月):", times_vec, "\n")

roc_res <- timeROC::timeROC(
  T       = df_sub$permth_int,
  delta   = df_sub$mortstat,
  marker  = risk_score,
  cause   = 1,
  times   = times_vec,
  iid     = TRUE
)

auc_vals <- roc_res$AUC
cat("各时间点 AUC:\n")
for (i in seq_along(times_vec)) {
  cat("  ", times_vec[i], "月:", round(auc_vals[i], 4), "\n")
}

# 绘图
colors <- c("red", "blue", "green", "purple", "orange")  # 足够颜色
pdf(file.path(output_dir, "time_dependent_roc.pdf"), width = 7, height = 7)
plot(roc_res, time = times_vec[1], col = colors[1], lwd = 2,
     title = "Time-dependent ROC Curves")
if (length(times_vec) >= 2) {
  for (i in 2:length(times_vec)) {
    plot(roc_res, time = times_vec[i], col = colors[i], lwd = 2, add = TRUE)
  }
}
legend("bottomright",
       legend = paste0(times_vec, " months (AUC=", round(auc_vals, 3), ")"),
       col = colors[1:length(times_vec)], lwd = 2)
dev.off()

png(file.path(output_dir, "time_dependent_roc.png"), width = 700, height = 700)
plot(roc_res, time = times_vec[1], col = colors[1], lwd = 2,
     title = "Time-dependent ROC Curves")
if (length(times_vec) >= 2) {
  for (i in 2:length(times_vec)) {
    plot(roc_res, time = times_vec[i], col = colors[i], lwd = 2, add = TRUE)
  }
}
legend("bottomright",
       legend = paste0(times_vec, " months (AUC=", round(auc_vals, 3), ")"),
       col = colors[1:length(times_vec)], lwd = 2)
dev.off()

# ---------- 10. 输出 4: 校准曲线 (使用 rms::calibrate, 放入 tryCatch) ----------
tryCatch(
  expr = {
    cal_obj <- rms::calibrate(final_cph, B = 100)   # 100 次 bootstrap
    pdf(file.path(output_dir, "calibration_curve.pdf"), width = 7, height = 7)
    plot(cal_obj,
         xlab = "Predicted Survival Probability",
         ylab = "Observed Survival Probability",
         main = "Calibration Curve (at 5 years)")
    dev.off()
    
    png(file.path(output_dir, "calibration_curve.png"), width = 700, height = 700)
    plot(cal_obj,
         xlab = "Predicted Survival Probability",
         ylab = "Observed Survival Probability",
         main = "Calibration Curve (at 5 years)")
    dev.off()
  },
  error = function(e) {
    cat("校准曲线生成失败，错误信息：", e$message, "\n")
  }
)

# ---------- 11. 输出 5: Schoenfeld 残差检验 ----------
zph_obj <- survival::cox.zph(final_cox)
cat("\n--- Schoenfeld 残差检验 ---\n")
print(zph_obj)

zph_df <- data.frame(
  Variable = rownames(zph_obj$table),
  Chisq    = zph_obj$table[, "chisq"],
  df       = zph_obj$table[, "df"],
  P        = zph_obj$table[, "p"]
)
write.csv(zph_df, file.path(output_dir, "schoenfeld_test.csv"), row.names = FALSE)

# ---------- 12. 输出 6: 多重共线性 (VIF) ----------
if (length(final_vars) > 1) {
  # 使用 car::vif 或 rms::vif，此处用 rms::vif 因为已经加载且基于 cph 对象
  vif_vals <- tryCatch(
    rms::vif(final_cph),
    error = function(e) {
      cat("VIF 计算失败，错误：", e$message, "\n")
      return(NULL)
    }
  )
  if (!is.null(vif_vals)) {
    cat("\n--- VIF ---\n")
    print(vif_vals)
    vif_df <- data.frame(Variable = names(vif_vals), VIF = vif_vals)
    write.csv(vif_df, file.path(output_dir, "vif.csv"), row.names = FALSE)
  }
} else {
  cat("\n仅一个变量，不计算 VIF。\n")
}

cat("\n全部分析完成。结果已保存至:", output_dir, "\n")
