# Survival curves: daisy-chain drive (AHD) vs w1118 control
# Input : SURVIVAL-CURVE-FINE.xlsx (rows = tubes, columns = census dates as Excel serials)
# Output: survival_curve.pdf / survival_curve.png
# Run   : Rscript survival_curve.R

args <- commandArgs(trailingOnly = FALSE)
this_file <- sub("^--file=", "", grep("^--file=", args, value = TRUE)[1])
if (!is.na(this_file)) setwd(dirname(normalizePath(this_file)))

library(readxl)
library(dplyr)
library(ggplot2)






START_PER_TUBE <- 20
COLOR_W1118 <- "#008A5B" # wild-type control, dark green
COLOR_DRIVE <- "#A64B24" # daisy drive, dark brown

raw <- read_excel("/Users/alexgjl/Desktop/gene_drive/daisy_chain_script/revise_advanced_science/SURVIVAL-CURVE-FINE.xlsx")

serial <- suppressWarnings(as.integer(names(raw)[-1]))
dates <- if (any(is.na(serial))) as.Date(names(raw)[-1]) else as.Date(serial, origin = "1899-12-30")

mat <- as.matrix(raw[, -1])
lines <- as.character(raw[[1]])

surv <- data.frame(
  line = factor(rep(lines, times = ncol(mat))),
  date = rep(dates, each = nrow(mat)),
  alive = as.vector(mat),
  stringsAsFactors = FALSE
)
surv$group <- ifelse(grepl("^AHD", as.character(surv$line)), "drive", "control")
surv$group <- factor(surv$group, levels = c("control", "drive"))
surv$prop <- surv$alive / START_PER_TUBE

mean_surv <- surv %>%
  group_by(group, date) %>%
  summarise(prop = mean(prop), .groups = "drop")

# X axis runs on the real date scale (so uneven census intervals stay visible) but
# is labelled in days since the first census (Day 0 = 19 Sep).
# Census dates can sit only 1-2 days apart; those rotated labels would collide, so
# they are pushed further from the axis in alternating steps.
date_labels <- as.character(as.integer(dates - min(dates)))
crowded <- c(FALSE, diff(dates) < 4)
step <- 0L
for (i in which(crowded)) {
  step <- if (crowded[i - 1]) 1L - step else 1L
  date_labels[i] <- paste0(date_labels[i], strrep(" ", 6 * step))
}

p <- ggplot() +
  geom_line(
    data = surv,
    mapping = aes(date, prop, colour = group, group = line, linewidth = "replicate"),
    alpha = 0.4
  ) +
  geom_line(
    data = mean_surv,
    mapping = aes(date, prop, colour = group, linewidth = "mean"),
    inherit.aes = FALSE
  ) +
  geom_point(
    data = mean_surv,
    mapping = aes(date, prop, colour = group),
    inherit.aes = FALSE, size = 2.3
  ) +
  scale_colour_manual(
    name = NULL,
    values = c("control" = COLOR_W1118, "drive" = COLOR_DRIVE),
    labels = c("control" = expression(lic(w^"1118")), 
               "drive" = "Daisy modification drive"),
    guide = guide_legend(
      title = "Group",
      order = 1,
      keywidth = unit(1.5, "cm"),
      keyheight = unit(0.55, "cm")
    )
  ) +
  scale_linewidth_manual(
    name = NULL,
    values = c("replicate" = 0.65, "mean" = 1.5),
    breaks = c("replicate", "mean"),
    labels = c("replicate" = "Individual vial", "mean" = "Group mean"),
    guide = guide_legend(
      title = NULL,
      order = 2,
      keywidth = unit(1.5, "cm"),
      keyheight = unit(0.55, "cm"),
      override.aes = list(colour = "grey35")
    )
  ) +
  scale_x_date(
    name = "Day",
    breaks = dates,
    labels = date_labels,
    limits = c(min(dates), max(dates))
  ) +
  scale_y_continuous(
    name = "Surviving fraction",
    breaks = seq(0, 1, by = 0.1),
    limits = c(0, 1),
    expand = expansion(mult = c(0, 0.01), add = 0)
  ) +
  theme_classic(base_size = 16) +
  theme(
    panel.border = element_rect(
      colour = "black", fill = NA, linewidth = 0.8
    ),
    axis.title = element_text(size = 17),
    axis.text = element_text(size = 14),
    axis.text.x = element_text(
      angle = 90, vjust = 0.5, size = 12
    ),
    axis.ticks.length = unit(0.18, "cm"),
    legend.title = element_text(size = 15),
    legend.text = element_text(size = 14),
    legend.key = element_blank(),
    legend.spacing = unit(0, "cm"),
    legend.box.spacing = unit(0, "cm"),
    plot.margin = unit(c(0.3, 0.3, 0.3, 0.3), "cm")
  )
p
ggsave("survival_curve.pdf", p, width = 7.2, height = 5.0, device = cairo_pdf)
ggsave("survival_curve.png", p, width = 7.2, height = 5.0, dpi = 400)

cat("Census dates:", paste(format(dates, "%b %d"), collapse = ", "), "\n")
cat("Tubes:", paste(sprintf("%s = %d", levels(surv$group),
                          surv %>% distinct(group, line) %>% count(group) %>% pull(n)),
              collapse = "; "), "\n")
print(mean_surv %>% filter(date == max(date)))





# ============================================================
# Statistical comparison: RMST + permutation test
# Experimental unit: individual vial
# ============================================================

# Calculate RMST (area under the survival curve) for each vial
rmst_data <- surv %>%
  group_by(group, line) %>%
  arrange(date, .by_group = TRUE) %>%
  summarise(
    RMST = sum(
      diff(as.numeric(date)) *
        (head(prop, -1) + tail(prop, -1)) / 2
    ),
    .groups = "drop"
  )

# Summary statistics
rmst_summary <- rmst_data %>%
  group_by(group) %>%
  summarise(
    n = n(),
    mean_RMST = mean(RMST),
    sd_RMST = sd(RMST),
    .groups = "drop"
  )

print(rmst_summary)

# Difference in mean RMST (drive - control)
observed_diff <- with(
  rmst_data,
  mean(RMST[group == "drive"]) -
    mean(RMST[group == "control"])
)

# Exact permutation test
x <- rmst_data$RMST
n_drive <- sum(rmst_data$group == "drive")
n_total <- length(x)

all_combinations <- combn(seq_len(n_total), n_drive)

permuted_diffs <- apply(all_combinations, 2, function(idx) {
  mean(x[idx]) - mean(x[-idx])
})

p_permutation <- (
  sum(abs(permuted_diffs) >= abs(observed_diff)) + 1
) / (length(permuted_diffs) + 1)

# Welch's two-sample t-test (supplementary)
welch_result <- t.test(RMST ~ group, data = rmst_data)

cat("\nMean RMST difference (drive - control):",
    round(observed_diff, 3), "days\n")

cat("Permutation test P-value:",
    p_permutation, "\n")

cat("Welch t-test P-value:",
    welch_result$p.value, "\n")

cat("95% CI (Welch):",
    round(welch_result$conf.int[1], 3), "to",
    round(welch_result$conf.int[2], 3), "days\n")
