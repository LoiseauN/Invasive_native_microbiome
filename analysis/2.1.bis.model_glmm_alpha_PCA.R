##======== PROJECT COM2LIFE ========
## LINEAR GLMM on alpha diversity using the first 2 PCA axes of the
## environmental variables, with a test of the PC1 x species interaction
## Structure:
##   0. Config            4. Residual diagnostics
##   1. Correlation, PCA  5. Term significance (LRT)
##   2. Helpers           6. Main loop (models, comparison, CV, plots)
##   3. Performance/CV    7. Combine & export
library(FactoMineR)
library(dplyr)
library(ggplot2)
library(glmmTMB)
library(FactoMineR)
library(factoextra)
library(factoextra)
# Load metadata object
metadata_alpha <- readRDS(here::here("data",
                                     "metadata_alpha.rds"))



# ---------------------------------------------------------------- LIBRARIES

# Used with `::` : here, corrplot, performance, DHARMa, lme4,
#                  ggeffects, patchwork, sjPlot
# install.packages(c("here","corrplot","performance","DHARMa","lme4",
#                    "ggeffects","patchwork","sjPlot"))

# ---------------------------------------------------------------- 0. CONFIG
set.seed(42)
cfg <- list(
  responses    = c("taxo_q0", "taxo_q1", "phylo_q0", "phylo_q1"),
  predictors   = c("PC1", "PC2"),
  factor_term  = "species",
  random       = "(1|lake)",
  delta_aic    = 2,         # keep the simplest model within 2 AIC of the best
  alpha        = 0.05,
  interact     = "PC1",     # predictor tested in interaction with `factor_term`
  log_vars     = character(0),  # skewed variables to log1p() before the PCA,
  # e.g. c("NH4","PO4","NO3_N02","Chla_median")
  out_dir      = here::here("output", "glmm_PCA_linear")
)
dir.create(cfg$out_dir, recursive = TRUE, showWarnings = FALSE)

metadata_alpha <- readRDS(here::here("data", "metadata_alpha.rds")) |>
  mutate(species = factor(origin), lake = factor(lake))

# ------------------------------------------- 1. CORRELATION, PCA, COLLINEARITY
cand_vars <- c("Temperature_median", "Oxygen_median", "pH_median", "Chla_median",
               "Salinity_median", "TPC", "TPN", "TPC.TPN", "NH4", "PO4", "NO3_N02")

## 1.1 Correlation matrix (descriptive: shows why a PCA is useful)
cor_pmat <- function(mat) {
  mat <- as.matrix(mat); n <- ncol(mat)
  p <- matrix(0, n, n, dimnames = list(colnames(mat), colnames(mat)))
  for (i in 1:(n - 1)) for (j in (i + 1):n)
    p[i, j] <- p[j, i] <- suppressWarnings(
      cor.test(mat[, i], mat[, j], method = "spearman")$p.value)
  p
}
env_raw <- as.data.frame(metadata_alpha[, cand_vars])
cor_mat <- cor(env_raw, method = "spearman", use = "pairwise.complete.obs")
pdf(file.path(cfg$out_dir, "correlation_matrix.pdf"), width = 8, height = 8)
corrplot::corrplot(cor_mat, type = "upper", order = "hclust", method = "number",
                   p.mat = cor_pmat(env_raw), sig.level = cfg$alpha, insig = "blank")
dev.off()

## 1.2 PCA on complete cases only (no silent mean imputation), scaled variables
pca_dat <- env_raw
if (length(cfg$log_vars)) pca_dat[cfg$log_vars] <- lapply(pca_dat[cfg$log_vars], log1p)
keep <- complete.cases(pca_dat)
message(sum(!keep), " sample(s) dropped from the PCA (missing env. data)")

res.pca <- FactoMineR::PCA(pca_dat[keep, ], scale.unit = TRUE, ncp = 5, graph = FALSE)

## 1.3 Add the PC scores back to the metadata (row-aligned, NA where dropped)
for (i in seq_along(cfg$predictors)) {
  metadata_alpha[[cfg$predictors[i]]] <- NA_real_
  metadata_alpha[[cfg$predictors[i]]][keep] <- res.pca$ind$coord[, i]
}

## 1.4 PCA outputs, to interpret the axes
print(round(res.pca$eig[1:5, ], 2))                  # variance explained
loadings <- round(res.pca$var$cor[, 1:2], 3)         # variable-axis correlations
print(loadings)
write.csv(res.pca$eig, file.path(cfg$out_dir, "pca_eigenvalues.csv"))
write.csv(loadings,    file.path(cfg$out_dir, "pca_loadings.csv"))

pdf(file.path(cfg$out_dir, "pca_diagnostics.pdf"), width = 8, height = 7)
print(fviz_eig(res.pca, addlabels = TRUE))
print(fviz_pca_var(res.pca, col.var = "contrib", repel = TRUE,
                   gradient.cols = c("grey60", "orange", "red")))
print(fviz_contrib(res.pca, choice = "var", axes = 1))
print(fviz_contrib(res.pca, choice = "var", axes = 2))
print(fviz_pca_biplot(res.pca, repel = TRUE, label = "var",
                      col.ind = metadata_alpha$species[keep]))
dev.off()

# ---------------------------------------------------------- 2. HELPERS
# All predictors enter linearly. With interaction = TRUE, adds PC1:species.
make_formula <- function(resp, interaction = FALSE) {
  rhs <- c(cfg$predictors, cfg$factor_term)
  if (interaction) rhs <- c(rhs, paste0(cfg$interact, ":", cfg$factor_term))
  reformulate(c(rhs, cfg$random), response = resp)
}
fit_glmm <- function(f, data)
  glmmTMB(f, data = data, family = gaussian,
          control = glmmTMBControl(optCtrl = list(iter.max = 1e4, eval.max = 1e4)))
ok_fit   <- function(m) !is.null(m) && isTRUE(m$sdr$pdHess)

## 2.1 VIF from a GLMM with the same structure as the final models
vif_mod <- fit_glmm(make_formula("taxo_q0"), metadata_alpha)
vif_tab <- performance::check_collinearity(vif_mod, component = "conditional")
print(vif_tab)   # VIF < 5 (conservative) or < 10 is acceptable
write.csv(as.data.frame(vif_tab), file.path(cfg$out_dir, "vif_table.csv"), row.names = FALSE)

# ---------------------------------------------------- 3. PERFORMANCE
safe <- function(expr) tryCatch(suppressWarnings(suppressMessages(expr)), error = function(e) NA_real_)
num1 <- function(x, nm) if (is.list(x) && !is.null(x[[nm]])) as.numeric(x[[nm]][1]) else NA_real_

perf_table <- function(m, label, resp) {
  vc_lake <- if (!is.null(VarCorr(m)$cond$lake)) as.numeric(VarCorr(m)$cond$lake[1, 1]) else NA_real_
  r2  <- safe(performance::r2_nakagawa(m))
  icc <- safe(performance::icc(m))
  data.frame(response = resp, model = label, AIC = AIC(m), BIC = BIC(m),
             logLik = as.numeric(logLik(m)),
             R2_marginal    = num1(r2, "R2_marginal"),
             R2_conditional = num1(r2, "R2_conditional"),
             ICC   = num1(icc, "ICC_adjusted"),
             RMSE  = safe(performance::performance_rmse(m)), sigma = sigma(m),
             var_lake = vc_lake,
             converged = ok_fit(m),                           # positive-definite Hessian
             singular  = !is.na(vc_lake) && vc_lake < 1e-6)   # lake variance ~ 0
}

# Leave-one-lake-out CV: how well does the model predict a NEW lake?
# (Note: PCA scores were computed with all lakes; minor leakage.)
cv_lolo <- function(f, data, label, resp) {
  out <- lapply(levels(data$lake), function(l) {
    tr <- droplevels(data[data$lake != l, ]); te <- data[data$lake == l, ]
    te <- te[te$species %in% levels(tr$species), ]
    if (!nrow(te)) return(NULL)
    m <- tryCatch(suppressWarnings(fit_glmm(f, tr)), error = function(e) NULL)
    if (is.null(m)) return(NULL)
    data.frame(obs = te[[resp]],
               pred = predict(m, newdata = te, re.form = NA, allow.new.levels = TRUE))
  }) |> bind_rows()
  data.frame(response = resp, model = label,
             CV_RMSE = sqrt(mean((out$obs - out$pred)^2, na.rm = TRUE)),
             CV_MAE  = mean(abs(out$obs - out$pred), na.rm = TRUE),
             CV_R2   = 1 - sum((out$obs - out$pred)^2, na.rm = TRUE) /
               sum((out$obs - mean(out$obs))^2, na.rm = TRUE))
}

# ------------------------------------------- 4. RESIDUAL DIAGNOSTICS
run_diagnostics <- function(m, data, resp) {
  res <- DHARMa::simulateResiduals(m, n = 1000, plot = FALSE)
  re  <- ranef(m)$cond$lake[, 1]
  tests <- data.frame(
    response = resp,
    test = c("KS uniformity", "Dispersion", "Outliers", "RE normality (Shapiro)"),
    p_value = c(DHARMa::testUniformity(res, plot = FALSE)$p.value,
                DHARMa::testDispersion(res, plot = FALSE)$p.value,
                DHARMa::testOutliers(res, plot = FALSE)$p.value,
                shapiro.test(re)$p.value))
  tests$pass <- tests$p_value > cfg$alpha
  
  pdf(file.path(cfg$out_dir, paste0("diagnostics_", resp, ".pdf")), width = 10, height = 8)
  plot(res)
  for (p in cfg$predictors) DHARMa::plotResiduals(res, data[[p]], xlab = p)
  DHARMa::plotResiduals(res, data$species, xlab = "species")
  qqnorm(re, main = "Random intercepts (lake)"); qqline(re)
  dev.off()
  tests
}

# ------------------------------------------- 5. SIGNIFICANCE (LRT)
term_tests <- function(m, data, resp) {
  labs <- attr(terms(lme4::nobars(formula(m))), "term.labels")
  # marginality: if an interaction is in the model, test only the interaction
  # (main effects are then tested in the model without it)
  if (any(grepl(":", labs))) labs <- labs[grepl(":", labs)]
  out <- lapply(labs, function(lab) {
    m0 <- tryCatch(update(m, formula = as.formula(paste(". ~ . -", lab)), data = data),
                   error = function(e) NULL)
    if (is.null(m0)) return(NULL)
    a <- anova(m0, m)
    data.frame(response = resp, term = lab,
               df = a[2, "Chi Df"], Chisq = a[2, "Chisq"], p_value = a[2, "Pr(>Chisq)"],
               dAIC_if_dropped = AIC(m0) - AIC(m))
  })
  bind_rows(out) |> mutate(p_BH = p.adjust(p_value, "BH"))
}

# ---------------------------------------------------------- 6. MAIN LOOP
results <- lapply(cfg$responses, function(resp) {
  message("==== ", resp, " ====")
  dat <- droplevels(metadata_alpha[complete.cases(
    metadata_alpha[, c(resp, cfg$predictors, "species", "lake")]), ])
  
  # 6.1 candidate models (all linear), simplest first
  f_list <- list(null        = reformulate(c(cfg$factor_term, cfg$random), response = resp),
                 linear      = make_formula(resp),
                 interaction = make_formula(resp, interaction = TRUE))
  mods   <- lapply(f_list, function(f) tryCatch(fit_glmm(f, dat), error = function(e) NULL))
  mods   <- Filter(Negate(is.null), mods)
  f_list <- f_list[names(mods)]
  
  # best model = simplest converged model within delta_aic of the lowest AIC
  aic_all <- sapply(mods, function(m) if (ok_fit(m)) AIC(m) else NA_real_)
  if (all(is.na(aic_all))) {
    best <- "linear"; warning("No model converged for ", resp, "; using the linear model")
  } else {
    best <- names(mods)[which(aic_all <= min(aic_all, na.rm = TRUE) + cfg$delta_aic)[1]]
  }
  final <- mods[[best]]
  message("Best model for ", resp, ": ", best)
  
  # 6.2 model comparison + performance
  lrt <- tryCatch({
    x <- do.call(anova, unname(mods)); rownames(x) <- names(mods)
    cbind(response = resp, model = rownames(x), as.data.frame(x))
  }, error = function(e) NULL)
  perf <- bind_rows(Map(perf_table, mods, names(mods), resp))
  cv   <- bind_rows(Map(cv_lolo, f_list, names(f_list), MoreArgs = list(data = dat, resp = resp)))
  
  # 6.2b interaction test (LRT): linear model with vs without PC1:species
  int_test <- tryCatch({
    a <- anova(mods$linear, mods$interaction)
    data.frame(response = resp, interaction = paste(cfg$interact, cfg$factor_term, sep = ":"),
               df = a[2, "Chi Df"], Chisq = a[2, "Chisq"],
               p_value = a[2, "Pr(>Chisq)"],
               dAIC = AIC(mods$linear) - AIC(mods$interaction),  # > 0: interaction better
               interaction_converged = ok_fit(mods$interaction))
  }, error = function(e) NULL)
  
  # 6.3 diagnostics, significance
  diag  <- run_diagnostics(final, dat, resp)
  terms <- term_tests(final, dat, resp)
  
  # 6.4 effect plots
  in_model <- intersect(c(cfg$predictors, cfg$factor_term),
                        all.vars(lme4::nobars(formula(final))))
  eff <- lapply(in_model,
                function(t) plot(ggeffects::ggpredict(final, terms = t)) + labs(title = NULL))
  if (best == "interaction")
    eff <- c(eff, list(plot(ggeffects::ggpredict(
      final, terms = c(cfg$interact, cfg$factor_term))) + labs(title = NULL)))
  ggsave(file.path(cfg$out_dir, paste0("effects_", resp, ".png")),
         patchwork::wrap_plots(eff), width = 12, height = 8, dpi = 200)
  
  list(response = resp, model = final, best = best,
       lrt = lrt, int = int_test, perf = perf, cv = cv, diag = diag, terms = terms)
})
names(results) <- cfg$responses

# ------------------------------------------- 7. COMBINE & EXPORT
collect <- function(name) bind_rows(lapply(results, `[[`, name))
tabs <- list(
  model_comparison = collect("lrt"),
  interaction_test = collect("int"),
  performance      = collect("perf"),
  cross_validation = collect("cv"),
  diagnostics      = collect("diag"),
  term_tests       = collect("terms") |>
    mutate(p_BH_all = p.adjust(p_value, "BH"),                      # across all 4 models
           sig_BH   = p_BH_all < cfg$alpha,
           sig_bonf = p_value < cfg$alpha / length(cfg$responses))  # stricter threshold
)
for (n in names(tabs))
  write.csv(tabs[[n]], file.path(cfg$out_dir, paste0(n, ".csv")), row.names = FALSE)
invisible(lapply(tabs, print))

best_models <- lapply(results, `[[`, "model")
best_names  <- sapply(results, `[[`, "best")
write.csv(data.frame(response = names(best_names), best_model = unname(best_names)),
          file.path(cfg$out_dir, "best_model_per_response.csv"), row.names = FALSE)
saveRDS(results, file.path(cfg$out_dir, "results.rds"))

# one table with the best model of each response
sjPlot::tab_model(best_models, show.aic = TRUE,
                  dv.labels = paste0(cfg$responses, " (", best_names, ")"),
                  file = file.path(cfg$out_dir, "glmm_results.html"))