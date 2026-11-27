source("00_config.R")
fs <- c(`Local ward` = "f10_local_score_freq.csv", `MIMIC-IV ICU` = "f30_mimic_icu_score_freq.csv",
        eICU = "f20_eicu_score_freq.csv")
F <- rbindlist(lapply(names(fs), \(k) rd(fs[[k]])[, cohort := k]), fill = TRUE)
F[, OFe := if ("OF0_rule" %in% names(F)) fifelse(is.na(OF0_rule), OF0, OF0_rule) else OF0]
GRP <- c("No OF at entry, no event", "No OF at entry, event", "OF at entry, no event", "OF at entry, event")
F[, grp := factor(GRP[1 + y + 2 * OFe], rev(GRP))]
F[, cohort := factor(cohort, COH3)]
X <- F[score == "APACHE II"][rep(seq_len(.N), n)]
fwrite(X[, .N, by = .(cohort, grp)][order(cohort, grp)], file.path(RES, "fig4a_group_n.csv"), bom = TRUE)

pa <- ggplot(X, aes(value, grp, fill = grp, colour = grp)) +
  stat_slab(side = "top", scale = 0.62, density = "bounded", normalize = "panels", alpha = 0.75, colour = NA,
            adjust = 1.2, position = position_nudge(y = 0.08)) +
  stat_dots(side = "bottom", scale = 0.55, quantiles = 60, binwidth = NA, overflow = "compress",
            dotsize = 1, stackratio = 1, position = position_nudge(y = -0.02), linewidth = 0) +
  stat_pointinterval(point_interval = "median_qi", .width = 0.5, colour = "grey10", point_size = 1.1,
                     interval_size_range = c(0.6, 1.2), position = position_nudge(y = 0.08)) +
  facet_wrap2(~cohort, nrow = 1, strip = strip_coh(COH3)) +
  scale_fill_manual(values = COL_COMP, guide = "none") + scale_colour_manual(values = COL_COMP, guide = "none") +
  scale_x_continuous(limits = c(0, 45), breaks = seq(0, 40, 10), expand = expansion(c(0.01, 0))) +
  scale_y_discrete(expand = expansion(add = c(0.35, 0.75))) +
  labs(x = "APACHE II score", y = NULL) +
  theme(panel.grid.major.x = element_line(colour = "grey92", linewidth = 0.25), axis.ticks.y = element_blank(),
        axis.text.y = element_text(size = 6.5, colour = "grey10"), panel.spacing = unit(3, "mm"))

A <- rd("fig_roc_auc.csv")
A <- A[outcome == "Primary" | (cohort == "Local ward" & outcome == "Primary, no OF at entry") |
       (cohort != "Local ward" & outcome == "New-onset OF")]
A[outcome != "Primary", outcome := "noOF"]
OUT <- c(Primary = "All patients", noOF = "No organ failure at enrollment")
A[, `:=`(outcome = factor(OUT[outcome], OUT), cohort = factor(cohort, COH3),
         score = factor(score, rev(c("APACHE II", "BISAP", "Glasgow", "SIRS"))))]
COL_OUT <- setNames(c("grey15", "#D6604D"), OUT)
pd <- position_dodge(width = 0.62, reverse = TRUE)
pb <- ggplot(A, aes(AUC, score, colour = outcome)) +
  geom_vline(xintercept = 0.5, linetype = "22", linewidth = 0.3, colour = "grey55") +
  geom_linerange(aes(xmin = AUC_lo, xmax = AUC_hi), linewidth = 0.4, position = pd) +
  geom_point(aes(shape = outcome), size = 1.6, fill = "white", stroke = 0.5, position = pd) +
  facet_wrap2(~cohort, nrow = 1, strip = strip_coh(COH3)) +
  scale_colour_manual(values = COL_OUT, name = NULL) +
  scale_shape_manual(values = c(16, 21), name = NULL) +
  scale_x_continuous(limits = c(0.42, 0.9), breaks = seq(0.5, 0.9, 0.1)) +
  labs(x = "AUC (95% CI)", y = NULL) +
  theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0), axis.ticks.y = element_blank(),
        axis.text.y = element_text(size = 6.5, colour = "grey10"), panel.spacing = unit(3, "mm"),
        panel.grid.major.x = element_line(colour = "grey92", linewidth = 0.25))

p <- (pa / pb) + plot_layout(heights = c(1.25, 1)) + plot_annotation(tag_levels = "a")
save_pub(p, "Figure4_score_distribution_auc", 183, 150)
