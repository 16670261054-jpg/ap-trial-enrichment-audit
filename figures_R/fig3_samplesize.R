source("00_config.R")
cv <- rd("fig_samplesize_curve.csv")
m <- rd("fig_rule_main.csv")
m[!is.na(PPV_noOF0_rule), `:=`(PPV_noOF0 = PPV_noOF0_rule, N_per_arm_RRR25_noOF0 = N_per_arm_RRR25_noOF0_rule,
                                n_flag_noOF0 = n_flag_noOF0_rule)]
m <- m[crp_sparse == FALSE & rule_s %in% RULE_ORDER & !is.na(PPV_noOF0) & n_flag_noOF0 > 0 & cohort %in% COH3]
m[, cohort := factor(cohort, COH3)]
cvx <- rbindlist(lapply(COH3, \(k) cbind(cv, cohort = k)))[, cohort := factor(cohort, COH3)]
pts <- rbind(m[, .(cohort, rule_s, x = PPV, y = N_per_arm_RRR25, set = "All flagged")],
             m[, .(cohort, rule_s, x = PPV_noOF0, y = N_per_arm_RRR25_noOF0, set = "Flagged, no organ failure at entry")])
fwrite(m[, .(cohort, rule_s, PPV, PPV_noOF0, N_per_arm_RRR25, N_per_arm_RRR25_noOF0,
             infl = N_per_arm_RRR25_noOF0 / N_per_arm_RRR25)], file.path(RES, "figS1_points.csv"))

pa <- ggplot() +
  geom_line(data = cvx, aes(p0, n, linetype = rrr_lab), colour = "grey60", linewidth = 0.35) +
  geom_segment(data = m, aes(x = PPV, xend = PPV_noOF0, y = N_per_arm_RRR25, yend = N_per_arm_RRR25_noOF0,
                            colour = cohort), linewidth = 0.45, alpha = 0.55, lineend = "round") +
  geom_point(data = pts[set == "All flagged"], aes(x, y, fill = cohort, shape = set), size = 1.9, stroke = 0.25) +
  geom_point(data = pts[set != "All flagged"], aes(x, y, colour = cohort, shape = set), fill = "white",
             size = 1.8, stroke = 0.5) +
  geom_text_repel(data = m[rule_s %in% c("All-comers", "BISAP \u22653", "SIRS \u22652")],
                  aes(PPV, N_per_arm_RRR25, label = rule_s), size = 1.8, colour = "grey20",
                  bg.colour = "white", bg.r = 0.15, nudge_x = 0.1, nudge_y = 0.3,
                  segment.size = 0.15, segment.colour = "grey45", min.segment.length = 0,
                  family = FONT, seed = SEED) +
  facet_wrap2(~cohort, nrow = 1, strip = strip_coh(COH3)) +
  scale_y_log10(breaks = c(100, 200, 500, 1000, 2000, 5000, 10000), labels = comma, limits = c(80, 12000)) +
  scale_x_continuous(labels = \(x) paste0(100 * x, "%"), limits = c(0, 0.75), expand = expansion(c(0, 0.01))) +
  scale_fill_manual(values = COL_COHORT, guide = "none") +
  scale_colour_manual(values = COL_COHORT, guide = "none") +
  scale_shape_manual(values = c(`All flagged` = 21, `Flagged, no organ failure at entry` = 21), name = NULL,
                     guide = guide_legend(override.aes = list(fill = c("grey30", "white"), colour = "grey30"))) +
  scale_linetype_manual(values = c(`RRR 25%` = "solid", `RRR 33%` = "22"), name = NULL) +
  annotation_logticks(sides = "l", linewidth = 0.2, short = unit(0.5, "mm"), mid = unit(0.8, "mm"),
                      long = unit(1.1, "mm")) +
  labs(x = "Event rate among flagged patients", y = "Patients per arm (log scale)") +
  theme(legend.position = "top", legend.justification = "left",
        panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.25),
        panel.spacing = unit(3, "mm"))

m[, infl := N_per_arm_RRR25_noOF0 / N_per_arm_RRR25]
m[, rule_s := factor(rule_s, rev(RULE_ORDER))]
rg <- m[, .(lo = min(infl), hi = max(infl)), by = rule_s]
nr <- nlevels(droplevels(m$rule_s))
pb <- ggplot(m, aes(infl, rule_s)) +
  annotate("rect", xmin = 0.9, xmax = 9, ymin = seq(0.5, nr - 0.5, 2), ymax = seq(1.5, nr + 0.5, 2)[seq_along(seq(0.5, nr - 0.5, 2))],
           fill = "grey96") +
  geom_linerange(data = rg, aes(xmin = lo, xmax = hi, y = rule_s), inherit.aes = FALSE,
                 colour = "grey75", linewidth = 1.4, lineend = "round") +
  geom_vline(xintercept = 1, linewidth = 0.3, linetype = "22", colour = "grey40") +
  geom_point(aes(fill = cohort), shape = 21, size = 2.2, stroke = 0.25) +
  geom_text(aes(label = sprintf("%.1f", infl), colour = cohort), size = 1.7, vjust = -1.1,
            family = FONT, show.legend = FALSE) +
  scale_x_log10(breaks = c(1, 1.5, 2, 3, 5, 8), labels = \(x) paste0(x, "\u00d7"), expand = expansion(0)) +
  scale_fill_manual(values = COL_COHORT, name = NULL) +
  scale_colour_manual(values = COL_COHORT, guide = "none") +
  labs(x = "Increase in patients per arm when organ failure at entry is excluded (log scale)", y = NULL) +
  theme(legend.position = "top", legend.justification = "left", axis.line.y = element_blank(),
        axis.ticks.y = element_blank())

p <- (pa / pb) + plot_layout(heights = c(1.1, 1)) + plot_annotation(tag_levels = "a")
save_pub(p, "FigureS1_samplesize", 183, 150)
