# ==============================================================================
# Analysis Launch or Pass Experiment
# ==============================================================================

rm(list = ls(all = TRUE))

# ------------------------------------------------------------------------------
# Packages
# ------------------------------------------------------------------------------
library(ez)
library(schoRsch)
library(Rmisc)
library(ggplot2)
library(dplyr)

# ------------------------------------------------------------------------------
# Helper formatting functions
# ------------------------------------------------------------------------------
format_p <- function(p) {
  ifelse(p < .001, "< .001", sprintf("%.3f", p))
}

make_clean_anova_table <- function(anova_df, effect_size = c("ges", "ges")) {
  effect_size <- match.arg(effect_size)
  
  out <- anova_df %>%
    select(Effect, F, p, all_of(effect_size)) %>%
    filter(Effect != "(Intercept)") %>%
    mutate(
      F = round(F, 3),
      p = format_p(p),
      across(all_of(effect_size), ~ round(.x, 3))
    )
  
  if (effect_size == "ges") {
    out <- out %>% rename(`Partial eta^2` = ges)
  } else {
    out <- out %>% rename(`Generalized eta^2` = ges)
  }
  
  out
}

# ------------------------------------------------------------------------------
# Settings
# ------------------------------------------------------------------------------
data_dir <- "data"

team_pass_equals_1 <- c(4, 16, 17, 18, 19, 20, 21)
team_pass_equals_2 <- c(1, 2, 3, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15)

# ------------------------------------------------------------------------------
# Load and combine participant csv files
# ------------------------------------------------------------------------------
file_paths <- list.files(path = data_dir, pattern = "\\.csv$", full.names = TRUE)

if (length(file_paths) == 0) {
  stop("No CSV files found in 'data' directory.")
}

datAll <- do.call(rbind, lapply(file_paths, read.csv, strip.white = TRUE))

# ------------------------------------------------------------------------------
# Preprocess
# ------------------------------------------------------------------------------
dat <- datAll

# 1) remove practice trials
dat <- subset(dat, practice == 0)

# 2) keep only valid responses 1/2
n_before_response_filter <- nrow(dat)
dat <- subset(dat, response %in% c(1, 2))
n_after_response_filter <- nrow(dat)
percent_invalid_removed <- (n_before_response_filter - n_after_response_filter) / n_before_response_filter * 100

# 3) fix response coding
swap_mask <- dat$vp %in% team_pass_equals_2 & dat$response %in% c(1, 2)
dat$response[swap_mask] <- ifelse(dat$response[swap_mask] == 1, 2, 1)

# 4) remove participant 15
dat <- subset(dat, vp != 15)

# 5) remove slow RTs
n_before_rt_filter <- nrow(dat)
dat <- subset(dat, RT <= 5000)
n_after_rt_filter <- nrow(dat)
percent_rt_removed <- (n_before_rt_filter - n_after_rt_filter) / n_before_rt_filter * 100

# ------------------------------------------------------------------------------
# Print cleaning summary
# ------------------------------------------------------------------------------
cat("Percent invalid/no-response trials removed:", percent_invalid_removed, "\n")
cat("Percent slow RT trials removed:", percent_rt_removed, "\n")
cat("Remaining participants:\n")
print(sort(unique(dat$vp)))
cat("Trials per participant after cleaning:\n")
print(table(dat$vp))

# ------------------------------------------------------------------------------
# Define factors
# ------------------------------------------------------------------------------
dat$vp <- factor(dat$vp)

dat$featureBias <- factor(
  dat$featureBias,
  levels = c(1, 2, 3),
  labels = c("Launch Consistent", "Neutral", "Pass Consistent")
)

dat$soundBias <- factor(
  dat$soundBias,
  levels = c(1, 2, 3),
  labels = c("Launch Consistent", "No Sound", "Pass Consistent")
)

dat$direction <- factor(
  dat$direction,
  levels = c(1, 2),
  labels = c("left_to_right", "right_to_left")
)

dat$startFeature <- factor(
  dat$startFeature,
  levels = c(1, 2),
  labels = c("outer_turquoise", "outer_orange")
)

dat$overlap <- factor(
  dat$overlap,
  levels = c(1, 2),
  labels = c("behind_middle", "in_front_of_middle")
)

# ------------------------------------------------------------------------------
# Recode corrected response to launch proportion
# response == 2 means Launch
# ------------------------------------------------------------------------------
dat$launch <- ifelse(dat$response == 2, 1, 0)

# Optional percentage version for easier interpretation
dat$launch_percent <- dat$launch * 100

# ------------------------------------------------------------------------------
# Descriptive summaries
# ------------------------------------------------------------------------------
overall_launch_by_vp <- aggregate(launch_percent ~ vp, data = dat, FUN = mean)
overall_launch_mean <- mean(overall_launch_by_vp$launch_percent)
overall_launch_sd <- sd(overall_launch_by_vp$launch_percent)

cat("Overall launch percentage mean:", overall_launch_mean, "\n")
cat("Overall launch percentage SD:", overall_launch_sd, "\n")

reaction_mean_by_vp <- aggregate(RT ~ vp, data = dat, FUN = mean)
reaction_mean_mean <- mean(reaction_mean_by_vp$RT)
reaction_mean_sd <- sd(reaction_mean_by_vp$RT)

cat("Mean RT across participants:", reaction_mean_mean, "\n")
cat("SD of participant mean RT:", reaction_mean_sd, "\n")

# ------------------------------------------------------------------------------
# Cell means per participant: featureBias x soundBias
# This matches your Python logic, but now in R
# ------------------------------------------------------------------------------
datMean <- aggregate(launch ~ featureBias * soundBias * vp, data = dat, FUN = mean)
datMean$launch_percent <- datMean$launch * 100
datMean$datN <- aggregate(launch ~ featureBias * soundBias * vp, data = dat, FUN = length)[, 4]

head(datMean)

# ------------------------------------------------------------------------------
# Main 3 x 3 repeated-measures ANOVA
# DV = launch_percent
# ------------------------------------------------------------------------------
a1 <- ezANOVA(
  data = datMean,
  dv = .(launch_percent),
  wid = .(vp),
  within = .(soundBias, featureBias),
  detailed = TRUE
)

anova_table_main <- make_clean_anova_table(a1$ANOVA, effect_size = "ges")
print(anova_table_main)

# ------------------------------------------------------------------------------
# Helper for paired post-hoc tests
# ------------------------------------------------------------------------------
run_paired_posthoc <- function(data, factor_name, level_order, dv_name = "launch_percent") {
  pairs <- combn(level_order, 2, simplify = FALSE)
  
  results <- lapply(pairs, function(pair) {
    level1 <- pair[1]
    level2 <- pair[2]
    
    x <- data[[dv_name]][data[[factor_name]] == level1]
    y <- data[[dv_name]][data[[factor_name]] == level2]
    
    test <- t.test(x, y, paired = TRUE)
    
    list(
      comparison = paste(level1, "vs", level2),
      test = test,
      p_value = test$p.value
    )
  })
  
  p_corrected <- p.adjust(sapply(results, function(x) x$p_value), method = "bonferroni")
  
  for (i in seq_along(results)) {
    cat("\n", results[[i]]$comparison, "\n")
    t_out(toutput = results[[i]]$test)
    cat("Bonferroni-corrected p =", format(p_corrected[i], scientific = FALSE), "\n")
  }
  
  data.frame(
    comparison = sapply(results, function(x) x$comparison),
    p_uncorrected = sapply(results, function(x) x$p_value),
    p_bonferroni = p_corrected
  )
}

# ------------------------------------------------------------------------------
# Post-hoc tests for soundBias
# ------------------------------------------------------------------------------
datMeanSound <- aggregate(launch_percent ~ soundBias * vp, data = datMean, FUN = mean)

sound_posthoc <- run_paired_posthoc(
  data = datMeanSound,
  factor_name = "soundBias",
  level_order = c("Launch Consistent", "No Sound", "Pass Consistent")
)

aggregate(launch_percent ~ soundBias, data = datMeanSound, FUN = mean)

# ------------------------------------------------------------------------------
# Post-hoc tests for featureBias
# ------------------------------------------------------------------------------
datMeanFeature <- aggregate(launch_percent ~ featureBias * vp, data = datMean, FUN = mean)

feature_posthoc <- run_paired_posthoc(
  data = datMeanFeature,
  factor_name = "featureBias",
  level_order = c("Launch Consistent", "Neutral", "Pass Consistent")
)

aggregate(launch_percent ~ featureBias, data = datMeanFeature, FUN = mean)

# ------------------------------------------------------------------------------
# Simple-effects: soundBias separately within each featureBias level
# ------------------------------------------------------------------------------
run_simple_sound_effect <- function(feature_level) {
  subset_data <- subset(datMean, featureBias == feature_level)
  
  cat("\n====================================================\n")
  cat("Feature bias:", feature_level, "\n")
  cat("====================================================\n")
  
  anova_result <- ezANOVA(
    data = subset_data,
    dv = .(launch_percent),
    wid = .(vp),
    within = .(soundBias),
    detailed = TRUE
  )
  
  anova_table_simple <- make_clean_anova_table(anova_result$ANOVA, effect_size = "ges")
  print(anova_table_simple)
  
  posthoc_result <- run_paired_posthoc(
    data = subset_data,
    factor_name = "soundBias",
    level_order = c("Launch Consistent", "No Sound", "Pass Consistent"),
    dv_name = "launch_percent"
  )
  
  invisible(list(anova = anova_result, posthoc = posthoc_result))
}

simple_launch  <- run_simple_sound_effect("Launch Consistent")
simple_Neutral <- run_simple_sound_effect("Neutral")
simple_pass    <- run_simple_sound_effect("Pass Consistent")

# ------------------------------------------------------------------------------
# Additional descriptive summaries
# ------------------------------------------------------------------------------
direction_table <- aggregate(launch_percent ~ direction * vp, data = dat, FUN = mean) %>%
  group_by(direction) %>%
  summarise(
    Launch_mean = mean(launch_percent),
    Launch_sd = sd(launch_percent),
    .groups = "drop"
  )

print(direction_table)

start_feature_table <- aggregate(launch_percent ~ startFeature * vp, data = dat, FUN = mean) %>%
  group_by(startFeature) %>%
  summarise(
    Launch_mean = mean(launch_percent),
    Launch_sd = sd(launch_percent),
    .groups = "drop"
  )

print(start_feature_table)

overlap_table <- aggregate(launch_percent ~ overlap * vp, data = dat, FUN = mean) %>%
  group_by(overlap) %>%
  summarise(
    Launch_mean = mean(launch_percent),
    Launch_sd = sd(launch_percent),
    .groups = "drop"
  )

print(overlap_table)

anova_controls_extended <- ezANOVA(
  data = dat,
  dv = launch_percent,
  wid = vp,
  within = .(direction, startFeature, overlap),
  detailed = TRUE
)

anova_table_controls_extended <- make_clean_anova_table(
  anova_controls_extended$ANOVA,
  effect_size = "ges"
)
print(anova_table_controls_extended)


# ------------------------------------------------------------------------------
# Within-subject error bars (Cousineau-Morey)
# ------------------------------------------------------------------------------
seMorey <- summarySEwithin(
  data = datMean,
  measurevar = "launch_percent",
  betweenvars = NULL,
  withinvars = c("featureBias", "soundBias"),
  idvar = "vp"
)

print(seMorey)

# ------------------------------------------------------------------------------
# Final group-level plot
# ------------------------------------------------------------------------------
ggplot(seMorey, aes(x = featureBias, y = launch_percent, fill = soundBias)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.9)) +
  geom_errorbar(
    aes(ymin = launch_percent - se, ymax = launch_percent + se),
    width = 0.2,
    position = position_dodge(width = 0.9)
  ) +
  scale_fill_manual(values = c("orange", "turquoise3", "mediumpurple3")) +
  labs(
    x = "Feature Bias",
    y = "Launch response rate (%)",
    fill = "Sound Bias"
  ) +
  theme_minimal()

# ------------------------------------------------------------------------------
# Save outputs (same directory as data)
# ------------------------------------------------------------------------------

out_dir <- "out"

if (!dir.exists(out_dir)) {
  dir.create(out_dir)
}

write.csv(dat, file.path(out_dir, "cleaned_trial_data.csv"), row.names = FALSE)
write.csv(datMean, file.path(out_dir, "condition_means_by_participant.csv"), row.names = FALSE)
write.csv(datMeanSound, file.path(out_dir, "sound_means_by_participant.csv"), row.names = FALSE)
write.csv(datMeanFeature, file.path(out_dir, "feature_means_by_participant.csv"), row.names = FALSE)
write.csv(seMorey, file.path(out_dir, "within_subject_summary.csv"), row.names = FALSE)
write.csv(sound_posthoc, file.path(out_dir, "posthoc_soundBias.csv"), row.names = FALSE)
write.csv(feature_posthoc, file.path(out_dir, "posthoc_featureBias.csv"), row.names = FALSE)
write.csv(direction_table, file.path(out_dir, "response_by_direction.csv"), row.names = FALSE)
write.csv(start_feature_table, file.path(out_dir, "response_by_startFeature.csv"), row.names = FALSE)
write.csv(anova_table_main, file.path(out_dir, "anova_main_clean.csv"), row.names = FALSE)
write.csv(anova_table_control, file.path(out_dir, "anova_direction_startFeature_clean.csv"), row.names = FALSE)
write.csv(make_clean_anova_table(simple_launch$anova$ANOVA, effect_size = "ges"),
      file.path(out_dir, "anova_simple_sound_within_launch_consistent.csv"), row.names = FALSE)
write.csv(make_clean_anova_table(simple_Neutral$anova$ANOVA, effect_size = "ges"),
      file.path(out_dir, "anova_simple_sound_within_neutral.csv"), row.names = FALSE)
write.csv(make_clean_anova_table(simple_pass$anova$ANOVA, effect_size = "ges"), 
      file.path(out_dir, "anova_simple_sound_within_pass_consistent.csv"), row.names = FALSE)