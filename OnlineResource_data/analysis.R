# ==============================================================================
# Analysis script
# Remote Laboratories in Undergraduate Differential Equations:
# A Pretest-Posttest Study in Distance Higher Education
# Journal: Digital Experiences in Mathematics Education
#
# Input : dataset_anonymized.csv  (one row per student; items coded 0/1)
#         ID        arbitrary row number
#         SEMESTRE  cohort (20241 = 2024-I, 20242 = 2024-II, 20251 = 2025-I,
#                   20252 = 2025-II)
#         NOTAPRE, NOTAPOST       total scores, 0-10 (pretest, posttest)
#         P1.PRE ... P5.POST      item responses (1 = correct option selected)
# Output: tables and figures printed to the console and saved in ./output
#
# Run in the folder that contains the CSV. R 4.6.0 or later is needed for the
# confidence interval of the pseudomedian, because earlier versions of
# wilcox.test() drop the zero differences before computing it. All other
# results are the same in earlier versions.
# ==============================================================================

pkgs <- c("dplyr", "tidyr", "ggplot2", "lme4")
missing_pkgs <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs) > 0) {
  stop("Install these packages first: ", paste(missing_pkgs, collapse = ", "))
}
library(dplyr); library(tidyr); library(ggplot2); library(lme4)
dir.create("output", showWarnings = FALSE)

# ------------------------------------------------------------------------------
# 1. Data import and checks
# ------------------------------------------------------------------------------
raw <- read.csv("dataset_anonymized.csv", check.names = FALSE)
item_cols <- c(paste0("P", 1:5, ".PRE"), paste0("P", 1:5, ".POST"))
stopifnot(all(c("ID", "SEMESTRE", "NOTAPRE", "NOTAPOST", item_cols) %in% names(raw)))

dat <- raw %>%
  mutate(
    cohort = factor(recode(as.character(SEMESTRE),
                           "20241" = "2024-I", "20242" = "2024-II",
                           "20251" = "2025-I", "20252" = "2025-II"),
                    levels = c("2024-I", "2024-II", "2025-I", "2025-II")),
    student = factor(paste(cohort, ID, sep = "_")),
    change = NOTAPOST - NOTAPRE,
    zero_total = NOTAPRE == 0 | NOTAPOST == 0
  )
stopifnot(all(unlist(dat[item_cols]) %in% c(0, 1)))
stopifnot(!anyNA(dat[c("NOTAPRE", "NOTAPOST", item_cols)]))
stopifnot(all(dat$NOTAPRE  == 2 * rowSums(dat[paste0("P", 1:5, ".PRE")])))
stopifnot(all(dat$NOTAPOST == 2 * rowSums(dat[paste0("P", 1:5, ".POST")])))
cat("Students:", nrow(dat), "\n")

# ------------------------------------------------------------------------------
# 2. Total scores by cohort and overall
# ------------------------------------------------------------------------------
summ <- function(d) d %>% summarise(
  n = n(),
  pre_mean = mean(NOTAPRE), pre_sd = sd(NOTAPRE),
  pre_med = median(NOTAPRE), pre_q1 = quantile(NOTAPRE, .25), pre_q3 = quantile(NOTAPRE, .75),
  post_mean = mean(NOTAPOST), post_sd = sd(NOTAPOST),
  post_med = median(NOTAPOST), post_q1 = quantile(NOTAPOST, .25), post_q3 = quantile(NOTAPOST, .75),
  mean_change = mean(change), n_post10 = sum(NOTAPOST == 10), n_pre10 = sum(NOTAPRE == 10))
tab_total <- bind_rows(
  dat %>% group_by(cohort) %>% summ() %>% mutate(group = as.character(cohort)) %>% select(-cohort),
  dat %>% summ() %>% mutate(group = "Total"))
print(as.data.frame(tab_total), digits = 3)
write.csv(tab_total, "output/table_scores_by_cohort.csv", row.names = FALSE)

cat("Students who rose / stayed equal / fell:",
    sum(dat$change > 0), sum(dat$change == 0), sum(dat$change < 0), "\n")

share <- dat %>% group_by(cohort) %>%
  summarise(points = sum(change), .groups = "drop") %>%
  mutate(percent = 100 * points / sum(points))
print(as.data.frame(share), digits = 3)

# Students with a total score of 0 on at least one test
cat("Students with a zero total:\n")
print(dat %>% filter(zero_total) %>% select(ID, cohort, NOTAPRE, NOTAPOST, change))

# Internal consistency (KR-20)
kr20 <- function(m) {
  m <- as.matrix(m); k <- ncol(m); n <- nrow(m); p <- colMeans(m)
  k / (k - 1) * (1 - sum(p * (1 - p)) * n / (n - 1) / var(rowSums(m)))
}
cat("KR-20 pretest:", round(kr20(dat[paste0("P", 1:5, ".PRE")]), 2),
    "| posttest:", round(kr20(dat[paste0("P", 1:5, ".POST")]), 2), "\n")

# ------------------------------------------------------------------------------
# 3. Paired comparison of total scores, with sensitivity analyses
# ------------------------------------------------------------------------------
rank_biserial <- function(d) {
  d <- d[d != 0]; r <- rank(abs(d))
  (sum(r[d > 0]) - sum(r[d < 0])) / sum(r)
}
# Exact signed-rank p value: full sign-flip distribution of the midranks of the
# nonzero differences (handles ties; zeros do not contribute).
exact_signed_rank <- function(d) {
  d <- d[d != 0]; r <- as.integer(round(2 * rank(abs(d))))
  f <- c(1, numeric(sum(r)))
  for (ri in r) f <- (f + c(numeric(ri), head(f, -ri))) / 2
  v <- sum(r[d > 0]); s <- seq_along(f) - 1; m <- sum(r) / 2
  sum(f[abs(s - m) >= abs(v - m) - 1e-9])
}
# Pseudomedian: median of the Walsh averages of ALL differences, zeros included
walsh_median <- function(d) {
  w <- outer(d, d, "+") / 2
  median(w[lower.tri(w, diag = TRUE)])
}
paired_summary <- function(d, label) {
  w <- suppressWarnings(wilcox.test(d$NOTAPOST, d$NOTAPRE, paired = TRUE,
                                    exact = FALSE, correct = FALSE,
                                    conf.int = TRUE, conf.level = 0.95))
  ci <- if (getRversion() >= "4.6.0") round(as.numeric(w$conf.int), 2) else c(NA, NA)
  data.frame(sample = label, n = nrow(d), nonzero = sum(d$change != 0),
             mean_change = mean(d$change), V = unname(w$statistic),
             p_asymptotic = w$p.value, p_exact = exact_signed_rank(d$change),
             pseudomedian = walsh_median(d$change), ci_low = ci[1], ci_high = ci[2],
             rank_biserial = rank_biserial(d$change))
}
subsets <- list("All students" = dat,
                "Without 2025-I" = filter(dat, cohort != "2025-I"),
                "Without the six zero totals" = filter(dat, !zero_total))
tab_paired <- bind_rows(Map(paired_summary, subsets, names(subsets)))
print(tab_paired, digits = 3)
write.csv(tab_paired, "output/table_paired_total.csv", row.names = FALSE)

# ------------------------------------------------------------------------------
# 4. Item level: exact McNemar tests with Holm adjustment, and sensitivity
# ------------------------------------------------------------------------------
mcnemar_exact <- function(d, it) {
  pre <- d[[paste0(it, ".PRE")]]; post <- d[[paste0(it, ".POST")]]
  b <- sum(pre == 0 & post == 1)   # incorrect -> correct
  c <- sum(pre == 1 & post == 0)   # correct -> incorrect
  p <- if (b + c == 0) 1 else binom.test(b, b + c, 0.5)$p.value
  data.frame(item = it, pre_correct = sum(pre), post_correct = sum(post),
             pre_pct = 100 * mean(pre), post_pct = 100 * mean(post),
             change_pp = 100 * (mean(post) - mean(pre)),
             improved = b, worsened = c, p_raw = p)
}
item_table <- function(d, label) {
  bind_rows(lapply(paste0("P", 1:5), mcnemar_exact, d = d)) %>%
    mutate(sample = label, n = nrow(d), p_holm = p.adjust(p_raw, method = "holm"))
}
tab_items <- bind_rows(Map(item_table, subsets, names(subsets)))
print(tab_items, digits = 3)
write.csv(tab_items, "output/table_items_mcnemar.csv", row.names = FALSE)

cat("P5 improvements by cohort:\n")
print(table(dat$cohort, dat$P5.PRE == 0 & dat$P5.POST == 1))

# Leave-one-out check of the Holm-adjusted p value of P4
loo <- vapply(seq_len(nrow(dat)), function(k) item_table(dat[-k, ], "loo")$p_holm[4], 0)
cat("P4, leave one student out: Holm p > .05 in", sum(loo > .05), "of", nrow(dat),
    "cases (maximum", round(max(loo), 3), ")\n")

# ------------------------------------------------------------------------------
# 5. Logistic mixed models by numerical integration
#
# Fixed part: item, item-specific change, cohort. Two random parts are compared:
#   M1  student intercept
#   M2  student intercept + student-by-occasion intercept
# M2 allows the five answers that a student gives on the same test to be more
# alike than answers given on different tests. The likelihood is integrated on a
# uniform grid because the Laplace approximation is unreliable with five binary
# responses per occasion and large random-effect variances.
# ------------------------------------------------------------------------------
Ypre  <- as.matrix(dat[paste0("P", 1:5, ".PRE")])
Ypost <- as.matrix(dat[paste0("P", 1:5, ".POST")])
coh   <- as.integer(dat$cohort)

make_nll <- function(two, h = 0.25, lim = 40) {
  w <- seq(-lim, lim, by = h)
  # P(response pattern | w): students in rows, grid in columns
  pattern <- function(Y, b) {
    ll <- matrix(0, nrow(Y), length(w))
    for (j in 1:5) {
      eta <- outer(b$g[coh] + b$a[j], w, "+")
      s <- 2 * Y[, j] - 1
      ll <- ll + plogis(s * eta, log.p = TRUE)
    }
    exp(ll)
  }
  function(p) {
    a0 <- p[1] + c(0, p[2:5]); g <- c(0, p[6:8]); d <- p[9:13]; s1 <- exp(p[14])
    f0 <- pattern(Ypre,  list(a = a0, g = g))
    f1 <- pattern(Ypost, list(a = a0 + d, g = g))
    if (two) {
      K <- dnorm(outer(w, w, "-"), sd = exp(p[15]))
      K <- sweep(K, 2, colSums(K), "/")
      f0 <- f0 %*% K; f1 <- f1 %*% K
    }
    q <- dnorm(w, sd = s1); q <- q / sum(q)
    -sum(log((f0 * f1) %*% q))
  }
}
fit_ml <- function(nll, start) {
  o <- optim(start, nll, method = "BFGS", control = list(maxit = 500, reltol = 1e-11))
  optim(o$par, nll, method = "BFGS", control = list(maxit = 500, reltol = 1e-12))
}
# Likelihood-ratio test of delta_k = 0 (no pretest-posttest change in item k)
item_lrt <- function(nll, fit) {
  vapply(1:5, function(k) {
    r <- fit_ml(function(q) nll(append(q, 0, after = 7 + k)), fit$par[-(8 + k)])
    pchisq(2 * (r$value - fit$value), df = 1, lower.tail = FALSE)
  }, 0)
}
start1 <- c(0, -2, -2.4, -3, -5.8, 5, 4.5, 7, 1, 2.5, 2.4, 3, 5.8, log(2.8))
nll1 <- make_nll(FALSE); m1 <- fit_ml(nll1, start1)
nll2 <- make_nll(TRUE);  m2 <- fit_ml(nll2, c(1.5 * m1$par[1:13], log(3), log(4)))
stopifnot(m1$convergence == 0, m2$convergence == 0)

fit_stats <- data.frame(
  model = c("M1 student", "M2 student + student-by-occasion"),
  parameters = c(14, 15), logLik = -c(m1$value, m2$value))
fit_stats$AIC <- 2 * fit_stats$parameters - 2 * fit_stats$logLik
fit_stats$SD_student  <- exp(c(m1$par[14], m2$par[14]))
fit_stats$SD_occasion <- c(NA, exp(m2$par[15]))
print(fit_stats, digits = 5)
lr <- 2 * (m1$value - m2$value)
# The null value of the variance is on the boundary: 50:50 mixture of 0 and chi2(1)
cat("LR test of the student-by-occasion variance:", round(lr, 2),
    " p =", format.pval(0.5 * pchisq(lr, 1, lower.tail = FALSE), digits = 2), "\n")

tab_glmm <- data.frame(item = paste0("P", 1:5),
                       M1_delta = m1$par[9:13], M1_p = item_lrt(nll1, m1),
                       M2_delta = m2$par[9:13], M2_p = item_lrt(nll2, m2)) %>%
  mutate(M1_holm = p.adjust(M1_p, "holm"), M2_holm = p.adjust(M2_p, "holm"))
print(tab_glmm, digits = 3)
write.csv(fit_stats, "output/table_glmm_fit.csv", row.names = FALSE)
write.csv(tab_glmm, "output/table_glmm_items.csv", row.names = FALSE)

# Check of M1 against lme4 with adaptive quadrature (same model, same likelihood)
long <- dat %>% select(student, cohort, all_of(item_cols)) %>%
  pivot_longer(all_of(item_cols), names_to = c("item", "time"),
               names_pattern = "(P[1-5])\\.(PRE|POST)", values_to = "correct") %>%
  mutate(item = factor(item), time = factor(time, levels = c("PRE", "POST")))
chk <- glmer(correct ~ item * time + cohort + (1 | student), data = long,
             family = binomial, nAGQ = 25,
             control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5)))
cat("M1, student SD: grid", round(exp(m1$par[14]), 3), "| lme4",
    round(sqrt(unlist(VarCorr(chk))), 3), "\n")
cat("M1, item changes: grid", round(m1$par[9:13], 2), "| lme4",
    round(fixef(chk)["timePOST"] + c(0, fixef(chk)[grep(":", names(fixef(chk)))]), 2), "\n")

# ------------------------------------------------------------------------------
# 6. Figure: individual trajectories (Online Resource 1)
# ------------------------------------------------------------------------------
traj <- dat %>% select(student, cohort, NOTAPRE, NOTAPOST) %>%
  pivot_longer(c(NOTAPRE, NOTAPOST), names_to = "time", values_to = "score") %>%
  mutate(time = factor(recode(time, NOTAPRE = "Pretest", NOTAPOST = "Posttest"),
                       levels = c("Pretest", "Posttest")))
p1 <- ggplot(traj, aes(time, score, group = student)) +
  geom_line(alpha = .35) + geom_point(size = 2, alpha = .75) +
  facet_wrap(~ cohort) + scale_y_continuous(limits = c(0, 10), breaks = seq(0, 10, 2)) +
  labs(x = "Assessment", y = "Score (0-10)") + theme_minimal(base_size = 12)
ggsave("output/individual_trajectories.pdf", p1, width = 7, height = 5)

# ------------------------------------------------------------------------------
# 7. Software versions
# ------------------------------------------------------------------------------
print(sessionInfo())
