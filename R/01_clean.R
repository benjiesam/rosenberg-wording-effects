# 01_clean.R
# Read the raw Open Psychometrics export, keep complete item responses,
# reverse-key the five negatively worded items, and build grouping variables.

raw <- read.delim(file.path("data", "raw", "data.csv"), stringsAsFactors = FALSE)

items     <- paste0("Q", 1:10)
pos_items <- c("Q1", "Q2", "Q4", "Q6", "Q7")
neg_items <- c("Q3", "Q5", "Q8", "Q9", "Q10")

# 0 = no answer. Keep only respondents who answered all ten items.
complete <- rowSums(raw[, items] == 0) == 0
dat <- raw[complete, ]

# Reverse-key negative items so that 4 always means higher self-esteem.
# Raw negative responses are kept as N3, N5, ... for the inconsistency check.
for (v in neg_items) {
  dat[[sub("Q", "N", v)]] <- dat[[v]]
  dat[[v]] <- 5L - dat[[v]]
}

# Grouping variables for invariance testing.
# The codebook lists "1=male, 3=female, 3=other", a typo; the data contain
# 1, 2 and 3, and 2 is the largest group, so 2 is read as female.
dat$gender_grp <- factor(ifelse(dat$gender == 1, "male",
                         ifelse(dat$gender == 2, "female", NA)),
                         levels = c("male", "female"))

# Age is free text in the source; values outside 13-90 are treated as missing.
dat$age_clean <- ifelse(dat$age >= 13 & dat$age <= 90, dat$age, NA)
dat$age_grp <- factor(ifelse(is.na(dat$age_clean), NA,
                      ifelse(dat$age_clean < 25, "under 25", "25 and over")),
                      levels = c("under 25", "25 and over"))

# Agreeing with both directions: mean raw agreement of 3 or more on the
# positive items AND on the (unreversed) negative items. Logically these
# cannot both describe the same person, so this flags acquiescent or
# careless response patterns.
raw_neg_mean <- rowMeans(dat[, sub("Q", "N", neg_items)])
pos_mean     <- rowMeans(dat[, pos_items])
dat$agree_both <- pos_mean >= 3 & raw_neg_mean >= 3

sample_flow <- data.frame(
  step = c("Rows in raw file",
           "Answered all ten items",
           "  with gender recorded as male or female",
           "  with a plausible age (13 to 90)",
           "  agreeing with both positive and negative items"),
  n = c(nrow(raw), nrow(dat), sum(!is.na(dat$gender_grp)),
        sum(!is.na(dat$age_clean)), sum(dat$agree_both))
)
write.csv(sample_flow, file.path("outputs", "tables", "01_sample_flow.csv"),
          row.names = FALSE)
print(sample_flow)
