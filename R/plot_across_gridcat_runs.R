# ============================================================================
#  plot_across_gridcat_runs.R — the contrast under SEVERAL GridCAT runs
# ----------------------------------------------------------------------------
#  Like plot_gridcat_run.R, but the x axis is the GridCAT run, so you see how
#  each subject's contrast moves when the analysis settings change. One
#  session only. Needs grid_runs from import_gridcat.R, with every run listed
#  below imported. Plots are wrapped in print() because source() drops bare
#  ggplots.
# ============================================================================

library(dplyr)
library(ggplot2)

# The GridCAT runs to compare, in their order on the x axis. List one study
# at a time: SIRIUS and SOLIS share no subjects. NULL = every imported run, in
# import order.
GRIDCAT_RUNS <- c(
  "GLM_output_5f_pmod_avg0_ev23_smooth0_thr00_oap_microtime",
  "GLM_output_6f_pmod_avg0_ev23_smooth0_thr00_oap_microtime",
  "GLM_output_7f_pmod_avg0_ev23_smooth0_thr00_oap_microtime"
)
HEMI     <- "right"  # spaghetti only; the test below shows every hemisphere
SESSION  <- 1
SUBJCODE <- "c"      # SIRIUS: "s" crew, "c" control, c("s", "c") both
EXCLUDE  <- c("sub-06c06", "sub-01c06")   # stalled subjects; character(0) keeps everyone

stopifnot(exists("grid_runs"))
if (is.null(GRIDCAT_RUNS)) GRIDCAT_RUNS <- run_info$gridcat_run
stopifnot(GRIDCAT_RUNS %in% grid_runs$gridcat_run)

# Each GridCAT run is labelled by the parts of its name the other runs do not
# share; the shared parts go in the x-axis title.
name_parts <- strsplit(sub("^GLM_output_", "", GRIDCAT_RUNS), "_")
shared     <- Reduce(intersect, name_parts)
run_labels <- sapply(name_parts, function(p) paste(setdiff(p, shared), collapse = "_"))
x_title    <- paste0("GridCAT run (all are ", paste(shared, collapse = "_"), ")")

kept <- grid_runs %>%
  filter(gridcat_run %in% GRIDCAT_RUNS, !is_average, session == SESSION,
         subject_code %in% SUBJCODE, !subject_id %in% EXCLUDE) %>%
  mutate(gridcat_run = factor(gridcat_run, levels = GRIDCAT_RUNS, labels = run_labels))
if (length(EXCLUDE)) cat("excluded:", paste(EXCLUDE, collapse = ", "), "\n")

d <- filter(kept, hemisphere == HEMI)
stopifnot(nrow(d) > 0)


# ---- contrast under each GridCAT run, one panel per task run --------------------

p_spaghetti <- ggplot(d, aes(x = gridcat_run, y = contrast,
                             colour = subject_id, group = subject_id)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey60") +
  geom_line(alpha = 0.6) +
  geom_point(size = 2) +
  facet_wrap(~ run, ncol = 1, labeller = label_both) +
  labs(title = paste0("Grid contrast under each GridCAT run — ", HEMI,
                      ", session ", SESSION),
       x = x_title, y = "contrast", colour = "subject") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))
print(p_spaghetti)


# ---- is the contrast different from zero? ---------------------------------------
#  As in plot_gridcat_run.R: one value per subject (the mean of its runs — the
#  "avg" row is a sum), t-tested against 0 for every hemisphere and GridCAT
#  run, and per group once subject_info.csv has groups. Hemispheres are rows
#  here so the GridCAT run names get the full width.

subject_contrast <- kept %>%
  group_by(subject_id, group, hemisphere, gridcat_run) %>%
  summarise(contrast = mean(contrast, na.rm = TRUE), .groups = "drop")
by_group <- any(!is.na(subject_contrast$group))

contrast_vs_zero <- subject_contrast %>%
  group_by(across(all_of(c("hemisphere", "gridcat_run", if (by_group) "group")))) %>%
  summarise(n = n(), mean = mean(contrast), sd = sd(contrast), .groups = "drop") %>%
  mutate(t    = mean / (sd / sqrt(n)),
         p    = 2 * pt(-abs(t), n - 1),
         ci95 = qt(0.975, n - 1) * sd / sqrt(n))

cat("\n== contrast against 0, session ", SESSION,
    " (two-sided one-sample t-test) ==========\n", sep = "")
contrast_vs_zero %>%
  mutate(across(c(mean, sd, t, ci95), ~ round(.x, 3)), p = signif(p, 2)) %>%
  as.data.frame() %>% print(row.names = FALSE)

last_run <- subject_contrast %>%
  group_by(subject_id, hemisphere) %>%
  filter(as.integer(gridcat_run) == max(as.integer(gridcat_run)))

p_zero <- ggplot(subject_contrast, aes(x = gridcat_run, y = contrast)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey60") +
  geom_line(aes(group = subject_id), colour = "grey70") +
  geom_point(colour = "grey70", size = 1.8) +
  geom_text(data = last_run, aes(label = sub("^sub-", "", subject_id)),
            hjust = -0.3, size = 2.6, colour = "#52514e", check_overlap = TRUE) +
  geom_pointrange(data = contrast_vs_zero,
                  aes(y = mean, ymin = mean - ci95, ymax = mean + ci95),
                  colour = "#0b0b0b", size = 0.5) +
  geom_text(data = contrast_vs_zero, aes(y = Inf, label = sprintf("p = %.2g", p)),
            vjust = 1.5, size = 3) +
  facet_grid(rows = vars(hemisphere), cols = if (by_group) vars(group)) +
  labs(title = paste0("Is the contrast different from 0? (session ", SESSION, ")"),
       subtitle = paste0("grey: one line per subject (mean of its runs); ",
                         "black: mean ± 95% CI; p uncorrected over ",
                         nrow(contrast_vs_zero), " tests"),
       x = x_title, y = "contrast") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))
print(p_zero)


# ---- mean contrast across the GridCAT runs, one plot per hemisphere -------------
#  One bar per GridCAT run: its height is the mean over subjects, the box on it
#  spans the quartiles with the median as its middle line, and the grey dots
#  behind are the subjects (each the mean of its runs).

for (h in c("left", "right")) {
  subj_h <- filter(subject_contrast, hemisphere == h)
  summ_h <- subj_h %>%
    group_by(across(all_of(c("gridcat_run", if (by_group) "group")))) %>%
    summarise(mean   = mean(contrast, na.rm = TRUE),
              q1     = quantile(contrast, 0.25, na.rm = TRUE),
              median = median(contrast, na.rm = TRUE),
              q3     = quantile(contrast, 0.75, na.rm = TRUE), .groups = "drop")
  p_mean <- ggplot(summ_h, aes(x = gridcat_run)) +
    geom_col(aes(y = mean), fill = "grey85", width = 0.6) +
    geom_hline(yintercept = 0, colour = "grey50") +
    geom_point(data = subj_h, aes(y = contrast), colour = "grey60", size = 1.5,
               position = position_jitter(width = 0.15, height = 0, seed = 1)) +
    geom_crossbar(aes(y = median, ymin = q1, ymax = q3), width = 0.25,
                  colour = "#0b0b0b", fill = NA) +
    (if (by_group) facet_wrap(~ group)) +
    labs(title = paste0("Mean contrast across GridCAT runs — ", h, ", session ", SESSION),
         subtitle = paste0("bar: mean over subjects; box: quartiles, line = median; ",
                           "grey dots: one per subject (mean of its runs)"),
         x = x_title, y = "contrast") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 30, hjust = 1))
  print(p_mean)
}
