# 02_descriptives.R
# Item distributions, polychoric correlations and classical reliability.

library(psych)

item_text <- c(
  Q1 = "I feel that I am a person of worth",
  Q2 = "I have a number of good qualities",
  Q3 = "I am inclined to feel that I am a failure (R)",
  Q4 = "I am able to do things as well as most people",
  Q5 = "I do not have much to be proud of (R)",
  Q6 = "I take a positive attitude toward myself",
  Q7 = "On the whole, I am satisfied with myself",
  Q8 = "I wish I could have more respect for myself (R)",
  Q9 = "I certainly feel useless at times (R)",
  Q10 = "At times I think I am no good at all (R)"
)

desc <- data.frame(
  item = items,
  wording = ifelse(items %in% neg_items, "negative", "positive"),
  text = item_text[items],
  mean = sapply(dat[, items], mean),
  sd = sapply(dat[, items], sd),
  pct_cat1 = sapply(dat[, items], function(x) mean(x == 1) * 100),
  pct_cat4 = sapply(dat[, items], function(x) mean(x == 4) * 100),
  item_rest_r = psych::alpha(dat[, items], warnings = FALSE)$item.stats$r.drop
)
write.csv(desc, file.path("outputs", "tables", "02_item_descriptives.csv"),
          row.names = FALSE)

pc <- psych::polychoric(dat[, items])$rho
write.csv(round(pc, 3), file.path("outputs", "tables", "02_polychoric.csv"))

# Average polychoric correlation within and between wording blocks.
within_pos <- mean(pc[pos_items, pos_items][upper.tri(diag(5))])
within_neg <- mean(pc[neg_items, neg_items][upper.tri(diag(5))])
between    <- mean(pc[pos_items, neg_items])

alpha_all <- psych::alpha(dat[, items], warnings = FALSE)$total$raw_alpha
alpha_pos <- psych::alpha(dat[, pos_items], warnings = FALSE)$total$raw_alpha
alpha_neg <- psych::alpha(dat[, neg_items], warnings = FALSE)$total$raw_alpha

rel <- data.frame(
  quantity = c("Mean polychoric r, positive items", "Mean polychoric r, negative items",
               "Mean polychoric r, positive with negative",
               "Cronbach alpha, all 10 items", "Cronbach alpha, positive items",
               "Cronbach alpha, negative items"),
  value = c(within_pos, within_neg, between, alpha_all, alpha_pos, alpha_neg)
)
write.csv(rel, file.path("outputs", "tables", "02_reliability.csv"), row.names = FALSE)
print(rel)

# Heatmap of the polychoric matrix, ordered by wording block.
ord <- c(pos_items, neg_items)
pc_long <- expand.grid(row = ord, col = ord, stringsAsFactors = FALSE)
pc_long$r <- mapply(function(a, b) pc[a, b], pc_long$row, pc_long$col)
pc_long$row <- factor(pc_long$row, levels = rev(ord))
pc_long$col <- factor(pc_long$col, levels = ord)

p <- ggplot(pc_long, aes(col, row, fill = r)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = sprintf("%.2f", r)), size = 3,
            colour = ifelse(pc_long$r > 0.62, "white", "grey15")) +
  scale_fill_gradient(low = "#eef3fb", high = "#1f4e8c", limits = c(0.2, 1),
                      name = "Polychoric r") +
  geom_vline(xintercept = 5.5, colour = "grey30") +
  geom_hline(yintercept = 5.5, colour = "grey30") +
  labs(x = NULL, y = NULL,
       title = "Items correlate more strongly within their wording block",
       subtitle = "Positive items Q1, Q2, Q4, Q6, Q7 | negative items (reverse-keyed) Q3, Q5, Q8, Q9, Q10") +
  coord_equal() +
  theme_minimal(base_size = 11) +
  theme(panel.grid = element_blank(), plot.title.position = "plot")
ggsave(file.path("outputs", "figures", "fig1_polychoric_heatmap.png"), p,
       width = 7.5, height = 6.5, dpi = 150, bg = "white")
