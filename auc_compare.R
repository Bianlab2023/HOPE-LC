# ============================================================
# 通用 AUC 比较函数（配对 bootstrap）
# 支持 survivalROC (NNE) 与 timeROC (IPCW)
# ============================================================

compare_auc_boot <- function(time, event, marker1, marker2, t0,
                             B = 1000, seed = 42,
                             method = c("survivalROC", "timeROC"),
                             span_factor = 0.25) {
  method <- match.arg(method)
  set.seed(seed)
  n <- length(time)
  
  auc_one <- function(idx, marker) {
    t_idx <- time[idx]; e_idx <- event[idx]; m_idx <- marker[idx]
    if (method == "survivalROC") {
      fit <- tryCatch(
        survivalROC::survivalROC(
          Stime = t_idx, status = e_idx, marker = m_idx,
          predict.time = t0, method = "NNE",
          span = span_factor * length(idx)^(-0.20)),
        error = function(e) NULL)
      if (is.null(fit)) return(NA)
      return(fit$AUC)
    } else {
      fit <- tryCatch(
        timeROC::timeROC(T = t_idx, delta = e_idx, marker = m_idx,
                         cause = 1, times = t0, iid = FALSE),
        error = function(e) NULL)
      if (is.null(fit)) return(NA)
      return(fit$AUC[length(fit$AUC)])
    }
  }
  
  auc1 <- auc_one(seq_len(n), marker1)
  auc2 <- auc_one(seq_len(n), marker2)
  delta_obs <- auc1 - auc2
  
  deltas <- numeric(B)
  for (b in seq_len(B)) {
    idx <- sample(seq_len(n), n, replace = TRUE)
    a1 <- auc_one(idx, marker1)
    a2 <- auc_one(idx, marker2)
    deltas[b] <- a1 - a2
  }
  
  ci <- quantile(deltas, c(0.025, 0.975), na.rm = TRUE)
  p <- 2 * min(mean(deltas <= 0, na.rm = TRUE),
               mean(deltas >= 0, na.rm = TRUE))
  p <- min(p, 1)
  
  list(auc1 = auc1, auc2 = auc2,
       delta = delta_obs, ci = ci, p = p,
       delta_boot = deltas)
}

# ============================================================
# 调用示例：测试集三个模型两两比较
# 前提：dat_test, risk_ers_test, risk_clin_test, risk_both_test 已存在
# ============================================================

cmp_ers_clin <- compare_auc_boot(
  time = dat_test$OS_time, event = dat_test$OS_status,
  marker1 = risk_ers_test, marker2 = risk_clin_test,
  t0 = 3*12, B = 1000, method = "survivalROC")

cmp_ers_both <- compare_auc_boot(
  time = dat_test$OS_time, event = dat_test$OS_status,
  marker1 = risk_ers_test, marker2 = risk_both_test,
  t0 = 3, B = 1000, method = "survivalROC")

cmp_clin_both <- compare_auc_boot(
  time = dat_test$OS_time, event = dat_test$OS_status,
  marker1 = risk_clin_test, marker2 = risk_both_test,
  t0 = 3, B = 1000, method = "survivalROC")

cat(sprintf("ERS vs Clinical:        ΔAUC = %.3f (95%% CI %.3f to %.3f), p = %.3f\n",
            cmp_ers_clin$delta, cmp_ers_clin$ci[1], cmp_ers_clin$ci[2], cmp_ers_clin$p))
cat(sprintf("ERS vs ERS+Clinical:    ΔAUC = %.3f (95%% CI %.3f to %.3f), p = %.3f\n",
            cmp_ers_both$delta, cmp_ers_both$ci[1], cmp_ers_both$ci[2], cmp_ers_both$p))
cat(sprintf("Clinical vs ERS+Clin:   ΔAUC = %.3f (95%% CI %.3f to %.3f), p = %.3f\n",
            cmp_clin_both$delta, cmp_clin_both$ci[1], cmp_clin_both$ci[2], cmp_clin_both$p))