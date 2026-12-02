# 05_invariance.R
# Measurement invariance of the method-factor model (M3) across gender and
# age group, for ordinal indicators (Wu & Estabrook, 2016 identification).
# With n in the tens of thousands every chi-square difference is significant,
# so decisions use change in CFI (<= .010) and RMSEA (<= .015) (Chen, 2007).

library(semTools)

steps <- list(
  configural = "",
  thresholds = "thresholds",
  loadings   = c("thresholds", "loadings"),
  intercepts = c("thresholds", "loadings", "intercepts"),
  residuals  = c("thresholds", "loadings", "intercepts", "residuals")
)

# measEq.syntax() will not free the method factor's mean because every
# NegM indicator also loads on G, and it warns about this. The mean is in
# fact identified here: G has five indicators of its own (the positive items),
# which pin down G's mean, and the negative items' equal intercepts then pin
# down NegM's mean. So once intercepts are constrained we free it by hand
# below, and muffle only that one warning, whose advice we have followed.
free_negm_mean <- function(syn, s) {
  if ("intercepts" %in% steps[[s]])
    syn <- sub("NegM ~ c(0, 0)*1", "NegM ~ c(0, NA)*1", syn, fixed = TRUE)
  syn
}

run_invariance <- function(group_var) {
  d <- dat[!is.na(dat[[group_var]]), c(items, group_var)]
  # lavaan orders groups by first appearance in the data unless told otherwise.
  labs <- levels(d[[group_var]])
  fits_g <- lapply(names(steps), function(s) {
    syn <- withCallingHandlers(
      measEq.syntax(configural.model = m3, data = d, ordered = items,
                    parameterization = "theta", ID.fac = "std.lv",
                    ID.cat = "Wu.Estabrook.2016", group = group_var,
                    group.label = labs, group.equal = steps[[s]],
                    return.fit = FALSE),
      warning = function(w) {
        if (grepl("A factor's mean cannot be freed", conditionMessage(w)))
          invokeRestart("muffleWarning")
      })
    syn <- free_negm_mean(as.character(syn), s)
    stopifnot(!("intercepts" %in% steps[[s]]) || grepl("NegM ~ c(0, NA)*1", syn, fixed = TRUE))
    cfa(syn, data = d, group = group_var, group.label = labs, ordered = items,
        estimator = "WLSMV", parameterization = "theta")
  })
  names(fits_g) <- names(steps)
  tab <- t(sapply(fits_g, fitMeasures,
                  c("chisq.scaled", "df.scaled", "cfi.scaled", "rmsea.scaled", "srmr")))
  tab <- data.frame(grouping = group_var, step = rownames(tab), tab, row.names = NULL)
  tab$delta_cfi   <- c(NA, diff(tab$cfi.scaled))
  tab$delta_rmsea <- c(NA, diff(tab$rmsea.scaled))
  tab$holds <- c(NA, tab$delta_cfi[-1] >= -0.010 & tab$delta_rmsea[-1] <= 0.015)
  # Scaled chi-square difference test (DIFFTEST) of each step against the previous one.
  tab$diff_chisq <- c(NA, sapply(2:length(fits_g), function(i)
    lavTestLRT(fits_g[[i]], fits_g[[i - 1]])[2, "Chisq diff"]))
  tab$diff_df <- c(NA, sapply(2:length(fits_g), function(i)
    lavTestLRT(fits_g[[i]], fits_g[[i - 1]])[2, "Df diff"]))
  list(table = tab, fits = fits_g, groups = levels(d[[group_var]]))
}

inv_gender <- run_invariance("gender_grp")
inv_age    <- run_invariance("age_grp")
inv_tab <- rbind(inv_gender$table, inv_age$table)
write.csv(inv_tab, file.path("outputs", "tables", "05_invariance.csv"), row.names = FALSE)
print(inv_tab, digits = 3)

# Latent mean differences once thresholds, loadings and intercepts are held
# equal: the second group's factor means are then free (first group fixed at 0, SD 1).
latent_means <- function(inv, group_var) {
  f <- inv$fits$intercepts
  pe <- parameterEstimates(f)
  lv_sd <- sqrt(pe$est[pe$op == "~~" & pe$lhs == pe$rhs &
                       pe$lhs %in% c("G", "NegM") & pe$group == 2])
  m <- pe[pe$op == "~1" & pe$lhs %in% c("G", "NegM") & pe$group == 2,
          c("lhs", "est", "se", "pvalue")]
  data.frame(grouping = group_var,
             comparison = paste(inv$groups[2], "minus", inv$groups[1]),
             factor = m$lhs, mean_diff_sd_units = m$est, se = m$se,
             second_group_sd = lv_sd[match(m$lhs, c("G", "NegM"))])
}
lm_tab <- rbind(latent_means(inv_gender, "gender_grp"), latent_means(inv_age, "age_grp"))
write.csv(lm_tab, file.path("outputs", "tables", "05_latent_means.csv"), row.names = FALSE)
print(lm_tab, digits = 3)
