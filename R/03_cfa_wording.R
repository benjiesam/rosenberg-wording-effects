# 03_cfa_wording.R
# Competing factor models for the wording effect, fitted to the ten items
# treated as ordinal (polychoric correlations, WLSMV estimation).

library(lavaan)

m1 <- "G =~ Q1 + Q2 + Q3 + Q4 + Q5 + Q6 + Q7 + Q8 + Q9 + Q10"

m2 <- "Pos =~ Q1 + Q2 + Q4 + Q6 + Q7
       Neg =~ Q3 + Q5 + Q8 + Q9 + Q10"

m3 <- "G    =~ Q1 + Q2 + Q3 + Q4 + Q5 + Q6 + Q7 + Q8 + Q9 + Q10
       NegM =~ Q3 + Q5 + Q8 + Q9 + Q10
       G ~~ 0*NegM"

m4 <- "G    =~ Q1 + Q2 + Q3 + Q4 + Q5 + Q6 + Q7 + Q8 + Q9 + Q10
       PosM =~ Q1 + Q2 + Q4 + Q6 + Q7
       G ~~ 0*PosM"

models <- list(
  "M1 one factor" = m1,
  "M2 two correlated factors (positive, negative)" = m2,
  "M3 general + negative-wording method factor" = m3,
  "M4 general + positive-wording method factor" = m4
)

fit_cfa <- function(model, data) {
  cfa(model, data = data, ordered = items, estimator = "WLSMV", std.lv = TRUE)
}

fit_row <- function(fit) {
  f <- fitMeasures(fit, c("chisq.scaled", "df.scaled", "cfi.scaled",
                          "tli.scaled", "rmsea.scaled", "srmr"))
  heywood <- any(lavInspect(fit, "std")$theta[cbind(1:10, 1:10)] < 0)
  c(f, converged = lavInspect(fit, "converged"), heywood = heywood)
}

fits <- lapply(models, fit_cfa, data = dat)
fit_tab <- data.frame(model = names(models), t(sapply(fits, fit_row)),
                      row.names = NULL)
write.csv(fit_tab, file.path("outputs", "tables", "03_model_fit.csv"), row.names = FALSE)
print(fit_tab, digits = 3)

# Where does the best model still misfit? Largest modification indices
# and residual polychoric correlations for M3.
mi <- modindices(fits[[3]], sort. = TRUE)
mi <- mi[mi$op == "~~", c("lhs", "op", "rhs", "mi")][1:8, ]
write.csv(mi, file.path("outputs", "tables", "03_M3_largest_modindices.csv"), row.names = FALSE)
print(mi, digits = 3)
res_cor <- lavResiduals(fits[[3]], type = "cor")$cov
write.csv(round(res_cor, 3), file.path("outputs", "tables", "03_M3_residual_correlations.csv"))

# Standardised loadings from the one-factor and the method-factor models.
std_load <- function(fit) {
  s <- standardizedSolution(fit)
  s[s$op == "=~", c("lhs", "rhs", "est.std")]
}
l1 <- std_load(fits[[1]])
l3 <- std_load(fits[[3]])
load_tab <- data.frame(
  item = items,
  wording = ifelse(items %in% neg_items, "negative", "positive"),
  M1_G = l1$est.std[match(items, l1$rhs)],
  M3_G = l3$est.std[l3$lhs == "G"][match(items, l3$rhs[l3$lhs == "G"])],
  M3_NegM = l3$est.std[l3$lhs == "NegM"][match(items, l3$rhs[l3$lhs == "NegM"])]
)
load_tab$M3_NegM[is.na(load_tab$M3_NegM)] <- 0
write.csv(load_tab, file.path("outputs", "tables", "03_loadings_M1_M3.csv"),
          row.names = FALSE)
print(load_tab, digits = 3)

# Bifactor indices from M3 on the latent response scale.
lg <- load_tab$M3_G
lm <- load_tab$M3_NegM
uniq <- 1 - lg^2 - lm^2
bif <- data.frame(
  index = c("ECV (share of common variance due to G)",
            "Omega total",
            "Omega hierarchical (G only)",
            "ECV within negative items (G share)",
            "Correlation of Pos and Neg factors in M2"),
  value = c(sum(lg^2) / (sum(lg^2) + sum(lm^2)),
            (sum(lg)^2 + sum(lm)^2) / (sum(lg)^2 + sum(lm)^2 + sum(uniq)),
            sum(lg)^2 / (sum(lg)^2 + sum(lm)^2 + sum(uniq)),
            sum(lg[items %in% neg_items]^2) /
              (sum(lg[items %in% neg_items]^2) + sum(lm^2)),
            lavInspect(fits[[2]], "std")$psi["Pos", "Neg"])
)
write.csv(bif, file.path("outputs", "tables", "03_bifactor_indices.csv"), row.names = FALSE)
print(bif, digits = 3)

# Sensitivity: is the wording factor produced by people who agree with both
# directions? Refit M3 without them and compare the method loadings.
fit3_consistent <- fit_cfa(m3, dat[!dat$agree_both, ])
l3c <- std_load(fit3_consistent)
sens <- data.frame(
  item = neg_items,
  NegM_full_sample = load_tab$M3_NegM[match(neg_items, items)],
  NegM_without_agree_both = l3c$est.std[l3c$lhs == "NegM"][
    match(neg_items, l3c$rhs[l3c$lhs == "NegM"])]
)
sens_fit <- data.frame(
  sample = c("Full sample", "Excluding agree-with-both responders"),
  n = c(nrow(dat), sum(!dat$agree_both)),
  rbind(fitMeasures(fits[[3]], c("cfi.scaled", "rmsea.scaled")),
        fitMeasures(fit3_consistent, c("cfi.scaled", "rmsea.scaled"))),
  M1_cfi = c(fitMeasures(fits[[1]], "cfi.scaled"),
             fitMeasures(fit_cfa(m1, dat[!dat$agree_both, ]), "cfi.scaled"))
)
write.csv(sens, file.path("outputs", "tables", "03_sensitivity_loadings.csv"), row.names = FALSE)
write.csv(sens_fit, file.path("outputs", "tables", "03_sensitivity_fit.csv"), row.names = FALSE)
print(sens, digits = 3)
print(sens_fit, digits = 3)

# Figure: loadings on G (M1 vs M3) and on the method factor.
lp <- rbind(
  data.frame(item = items, panel = "General factor", model = "M1 one factor", value = load_tab$M1_G),
  data.frame(item = items, panel = "General factor", model = "M3 with method factor", value = load_tab$M3_G),
  data.frame(item = neg_items, panel = "Negative-wording method factor",
             model = "M3 with method factor", value = load_tab$M3_NegM[match(neg_items, items)])
)
lp$item <- factor(lp$item, levels = rev(c(pos_items, neg_items)))
p <- ggplot(lp, aes(value, item, colour = model)) +
  geom_point(size = 2.6) +
  facet_wrap(~panel) +
  scale_colour_manual(values = c("M1 one factor" = "#9aa5b1", "M3 with method factor" = "#1f4e8c"),
                      name = NULL) +
  scale_x_continuous(limits = c(0, 1)) +
  labs(x = "Standardised loading", y = NULL,
       title = "Negative items load on self-esteem and on a separate wording factor",
       subtitle = "Ignoring the method factor (M1) changes the loadings of the negatively worded items") +
  theme_minimal(base_size = 11) +
  theme(legend.position = "top", plot.title.position = "plot")
ggsave(file.path("outputs", "figures", "fig2_loadings.png"), p,
       width = 8.5, height = 5, dpi = 150, bg = "white")
