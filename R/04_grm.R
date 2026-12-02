# 04_grm.R
# Graded response model (normal-ogive) from the one-factor ordinal CFA.
# With std.lv = TRUE and the delta parameterisation, the IRT parameters are
#   a   = lambda / sqrt(1 - lambda^2)
#   b_k = tau_k / lambda
# (theta on the standard normal scale; multiply a by 1.702 for the logistic metric).

fit1 <- fits[[1]]
lam <- lavInspect(fit1, "std")$lambda[items, "G"]
th  <- lavInspect(fit1, "est")$tau
tau <- matrix(th[, 1], nrow = 10, byrow = TRUE,
              dimnames = list(items, paste0("t", 1:3)))

a <- lam / sqrt(1 - lam^2)
b <- sweep(tau, 1, lam, "/")
grm <- data.frame(item = items,
                  wording = ifelse(items %in% neg_items, "negative", "positive"),
                  a_normal = a, a_logistic = a * 1.702,
                  b1 = b[, 1], b2 = b[, 2], b3 = b[, 3])
write.csv(grm, file.path("outputs", "tables", "04_grm_parameters.csv"), row.names = FALSE)
print(grm, digits = 3)

# Item and test information for the normal-ogive GRM.
theta <- seq(-4, 4, by = 0.01)
item_info <- function(a, b, theta) {
  # cumulative probabilities P*(X >= k), k = 1..4, with P*_1 = 1 and P*_5 = 0
  Pstar  <- cbind(1, sapply(b, function(bk) pnorm(a * (theta - bk))), 0)
  dPstar <- cbind(0, sapply(b, function(bk) a * dnorm(a * (theta - bk))), 0)
  P  <- Pstar[, 1:4] - Pstar[, 2:5]
  dP <- dPstar[, 1:4] - dPstar[, 2:5]
  rowSums(dP^2 / pmax(P, 1e-12))
}
info <- sapply(items, function(i) item_info(a[i], b[i, ], theta))
test_info <- rowSums(info)
sem <- 1 / sqrt(test_info)

# Where is the scale precise? Report the theta range where the
# conditional reliability 1 - 1/I(theta) is at least .80.
cond_rel <- 1 - 1 / test_info
good <- theta[cond_rel >= 0.80]

# Distribution of estimated factor scores to place the information curve
# against where respondents actually are.
fscore <- as.numeric(lavPredict(fit1, method = "EBM"))
info_summary <- data.frame(
  quantity = c("Peak test information", "Theta at peak",
               "Lowest theta with conditional reliability >= .80",
               "Highest theta with conditional reliability >= .80",
               "Share of respondents (EBM scores) inside that range",
               "Share of respondents above that range",
               "Share at the ceiling (most positive answer on all ten items)",
               "Share at the floor (most negative answer on all ten items)"),
  value = c(max(test_info), theta[which.max(test_info)], min(good), max(good),
            mean(fscore >= min(good) & fscore <= max(good)),
            mean(fscore > max(good)),
            mean(rowSums(dat[, items] == 4) == 10),
            mean(rowSums(dat[, items] == 1) == 10))
)
write.csv(info_summary, file.path("outputs", "tables", "04_information_summary.csv"),
          row.names = FALSE)
print(info_summary, digits = 3)

ti <- data.frame(theta = theta, info = test_info, sem = sem)
p <- ggplot(ti, aes(theta, info)) +
  geom_histogram(data = data.frame(theta = fscore),
                 aes(x = theta, y = after_stat(density) * max(test_info) / 0.55),
                 inherit.aes = FALSE, binwidth = 0.1, fill = "#d9e2ef", colour = NA) +
  geom_line(colour = "#1f4e8c", linewidth = 1) +
  geom_hline(yintercept = 5, linetype = "dashed", colour = "grey40") +
  annotate("text", x = -3.9, y = 5.4, label = "Information 5 (reliability .80)",
           hjust = 0, size = 3.2, colour = "grey30") +
  labs(x = expression("Self-esteem ("*theta*")"), y = "Test information",
       title = sprintf("Precise across most of the range, but %.1f%% of respondents sit at the ceiling",
                       100 * info_summary$value[7]),
       subtitle = "Line: test information (graded response model). Shaded: respondents' scores.\nThe spike at the right is people who gave the top answer to every item.") +
  theme_minimal(base_size = 11) +
  theme(plot.title.position = "plot")
ggsave(file.path("outputs", "figures", "fig3_test_information.png"), p,
       width = 8, height = 4.8, dpi = 150, bg = "white")
