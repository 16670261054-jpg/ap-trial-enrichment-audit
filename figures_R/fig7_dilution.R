source("00_config.R")
PHI_LAB <- c(`0` = "φ = 0 (not preventable)", `0.25` = "φ = 0.25", `0.5` = "φ = 0.5", `0.75` = "φ = 0.75")
COL_PHI <- setNames(c("#67001F", "#D6604D", "#F4A582", "#BDBDBD"), PHI_LAB)
G <- rd("fig_dilution_grid.csv")[RRR == 0.25 & abs(p0 - 0.30) < 1e-9]
G[, phi := factor(PHI_LAB[as.character(phi)], PHI_LAB)]
R6 <- c("SIRS ≥2", "APACHE II ≥8", "Glasgow ≥3", "BISAP ≥3", "PYTHON/APEC rule",
        "COX-2 trial rule", "All-comers")
d <- rd("fig_dilution.csv")[cohort %in% COH3 & rule_s %in% R6]
d[, `:=`(cohort = factor(cohort, COH3), rule_s = factor(rule_s, rev(R6)))]

pa <- ggplot(G, aes(s, power_true)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 0, ymax = 0.05, fill = "grey93") +
  geom_hline(yintercept = 0.8, linetype = "22", linewidth = 0.3, colour = "grey45") +
  geom_line(aes(colour = phi), linewidth = 0.6) +
  geom_point(data = d[phi == 0], aes(s, power_true, fill = cohort), shape = 21, size = 1.8, stroke = 0.3,
             alpha = 0.9, inherit.aes = FALSE) +
  annotate("text", x = 0.005, y = 0.82, label = "Designed power 80%", hjust = 0, vjust = 0, size = 1.9, colour = "grey30") +
  annotate("text", x = 0.005, y = 0.025, label = "No effect (α = 5%)", hjust = 0, size = 1.9, colour = "grey30") +
  scale_colour_manual(values = COL_PHI, name = NULL) +
  scale_fill_manual(values = COL_COHORT[COH3], name = NULL) +
  scale_x_continuous(labels = \(x) paste0(100 * x, "%"), limits = c(0, 0.9), expand = expansion(0.01)) +
  scale_y_continuous(limits = c(0, 0.9), breaks = seq(0, 0.8, 0.2), labels = \(x) paste0(100 * x, "%")) +
  labs(x = "Captured events with organ failure at time zero", y = "Actual power") +
  guides(colour = guide_legend(order = 2, ncol = 2), fill = guide_legend(order = 1, override.aes = list(size = 2.2))) +
  theme(legend.position = "bottom", legend.box = "vertical", legend.spacing.y = unit(0, "mm"),
        legend.margin = margin(0, 0, 0, 0), panel.grid.major.y = element_line(colour = "grey93", linewidth = 0.25))

h <- d[phi %in% c(0, 0.5)]
h[, col := factor(ifelse(phi == 0, "φ = 0", "φ = 0.5"))]
h[, lab := sprintf("%.0f%%", 100 * power_true)]
h[, lab2 := sprintf("n ×%.1f", N_ratio)]
pb <- ggplot(h, aes(col, rule_s, fill = power_true)) +
  geom_tile(colour = "white", linewidth = 0.8) +
  geom_text(aes(label = lab), fontface = "bold", size = 2.2, nudge_y = 0.14,
            colour = ifelse(h$power_true < 0.3, "white", "grey10")) +
  geom_text(aes(label = lab2), size = 1.6, nudge_y = -0.2,
            colour = ifelse(h$power_true < 0.3, "grey90", "grey25")) +
  facet_wrap2(~cohort, nrow = 1, strip = strip_coh(COH3)) +
  scale_fill_gradientn(colours = c("#67001F", "#B2182B", "#F4A582", "#FDDBC7", "#F7F7F7"),
                       values = c(0, 0.2, 0.55, 0.8, 1), limits = c(0.05, 0.8), name = "Actual power",
                       labels = \(x) paste0(100 * x, "%")) +
  scale_x_discrete(position = "top", expand = expansion(0)) +
  scale_y_discrete(expand = expansion(0)) +
  labs(x = NULL, y = NULL) +
  theme(axis.line = element_blank(), axis.ticks = element_blank(), legend.position = "bottom",
        axis.text.x.top = element_text(size = 6, colour = "grey15"), panel.spacing = unit(1.2, "mm"),
        strip.text = element_text(size = 6, face = "bold"),
        legend.key.width = unit(8, "mm"), legend.key.height = unit(2, "mm"))

T <- rd("fig_dilution_trials.csv")[effect_reading == "as designed" & phi %in% c(0, 0.5)]
T <- dcast(T, trial + cohort + phi ~ s_bound, value.var = "power_true")
setnames(T, c("t0", "rule window"), c("p_t0", "p_24h"), skip_absent = TRUE)
T[, cohort := factor(cohort, COHORT_ORDER)]
T[, phi := factor(ifelse(phi == 0, "φ = 0", "φ = 0.5"))]
T[, trial := factor(trial, c("COX-2 inhibitors (AJG 2020)", "GOULASH (Gut 2026)"),
                    c("COX-2 inhibitors\n(AJG 2020; p0 40%, RRR 50%)", "GOULASH\n(Gut 2026; p0 10%, RRR 50%)"))]
fwrite(T, file.path(RES, "fig6c_points.csv"), bom = TRUE)
pdg <- position_dodge(width = 0.6)
T <- T[!is.na(p_t0)]
pc <- ggplot(T, aes(y = cohort, colour = phi)) +
  geom_vline(xintercept = 0.8, linetype = "22", linewidth = 0.3, colour = "grey45") +
  geom_linerange(aes(xmin = p_24h, xmax = p_t0), linewidth = 1.1, alpha = 0.45, position = pdg, na.rm = TRUE) +
  geom_point(aes(x = p_t0), shape = 21, fill = "white", size = 1.7, stroke = 0.5, position = pdg) +
  geom_point(aes(x = p_24h), shape = 23, size = 1.5, fill = "white", stroke = 0.5, position = pdg, na.rm = TRUE) +
  facet_wrap2(~trial, ncol = 1, scales = "free_y") +
  scale_colour_manual(values = c("φ = 0" = "#67001F", "φ = 0.5" = "#D6604D"), name = NULL) +
  scale_y_discrete(limits = \(x) rev(x)) +
  scale_x_continuous(limits = c(0, 0.85), breaks = seq(0, 0.8, 0.2), labels = \(x) paste0(100 * x, "%")) +
  labs(x = "Power at the trial's own design", y = NULL) +
  theme(legend.position = "bottom", strip.text = element_text(size = 6, face = "bold", hjust = 0, lineheight = 0.9),
        panel.grid.major.x = element_line(colour = "grey92", linewidth = 0.25), axis.ticks.y = element_blank())

p <- (pa | pb | pc) + plot_layout(widths = c(1.05, 1.25, 0.85)) + plot_annotation(tag_levels = "a")
save_pub(p, "Figure6_dilution_power", 183, 105)
