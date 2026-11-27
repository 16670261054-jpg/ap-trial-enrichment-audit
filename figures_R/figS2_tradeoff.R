source("00_config.R")
m <- rd("fig_rule_main.csv")
m <- m[crp_sparse == FALSE & rule_s %in% RULE_ORDER & rule_s != "All-comers" & cohort %in% COH3]
m[, cohort := factor(cohort, COH3)]
SHORT <- c(`SIRS ≥2` = "SIRS", `APACHE II ≥8` = "APACHE II", `Glasgow ≥3` = "Glasgow",
           `BISAP ≥3` = "BISAP", `CRP >150 mg/L` = "CRP", `APACHE ≥8 and CRP >150` = "APACHE+CRP",
           `PYTHON/APEC rule` = "PYTHON/APEC", `COX-2 trial rule` = "COX-2")
m[, lab := SHORT[rule_s]]
base <- rd("fig_rule_main.csv")[rule_s == "All-comers" & cohort %in% COH3, .(cohort = factor(cohort, COH3), base = PPV)]

pa <- ggplot(m, aes(pct_flag, PPV)) +
  geom_hline(data = base, aes(yintercept = base), linetype = "22", linewidth = 0.3, colour = "grey45") +
  geom_errorbar(aes(ymin = PPV_lo, ymax = PPV_hi), width = 0, linewidth = 0.25, colour = "grey60") +
  geom_point(aes(size = sensitivity, fill = pct_flag_with_OF0), shape = 21, stroke = 0.3) +
  geom_text_repel(aes(label = lab), size = 1.8, family = FONT, colour = "grey15", seed = SEED,
                  bg.colour = "white", bg.r = 0.15, segment.size = 0.15, segment.colour = "grey45",
                  min.segment.length = 0, box.padding = 0.35, point.padding = 0.2, force = 6,
                  force_pull = 0.5, max.overlaps = Inf, xlim = c(0.02, 0.98), ylim = c(0.02, 0.78)) +
  facet_wrap2(~cohort, nrow = 1, strip = strip_coh(COH3)) +
  scale_x_continuous(labels = \(x) paste0(100 * x, "%"), limits = c(0, 1), breaks = c(0, 0.25, 0.5, 0.75, 1)) +
  scale_y_continuous(labels = \(x) paste0(100 * x, "%"), limits = c(0, 0.8)) +
  scale_size_continuous(range = c(0.8, 3.6), limits = c(0, 1), breaks = c(0.25, 0.5, 0.75, 1),
                        labels = \(x) paste0(100 * x, "%"), name = "Sensitivity") +
  scale_fill_gradientn(colours = c("#FFF5EB", "#FDAE6B", "#E6550D", "#7F2704"), limits = c(0, 1),
                       labels = \(x) paste0(100 * x, "%"), name = "Flagged with\nOF at entry") +
  labs(x = "Share of cohort flagged", y = "Event rate among flagged (95% CI)") +
  theme(legend.position = "right", legend.key.height = unit(4, "mm"), panel.spacing = unit(3, "mm"))

s <- rd("fig_sensitivity.csv")[cohort == "Local ward" & rule_s %in% c(RULE_ORDER, "All-comers, no OF at entry")]
AN <- c("Primary", "CRP measured", "PaO2 measured")
s <- s[analysis %in% AN]
s[, analysis := factor(analysis, AN, c("All patients (n = 1,343)", "CRP measured (n = 517)", "PaO2 measured (n = 731)"))]
s[, rule_s := factor(rule_s, rev(c(RULE_ORDER, "All-comers, no OF at entry")))]
pd <- position_dodge(width = 0.65, reverse = TRUE)
COL_AN <- c("grey25", "#4393C3", "#D6604D")
pb1 <- ggplot(s, aes(PPV, rule_s, colour = analysis)) +
  geom_linerange(aes(xmin = PPV_lo, xmax = PPV_hi), linewidth = 0.35, position = pd) +
  geom_point(size = 1.2, position = pd) +
  scale_colour_manual(values = COL_AN, name = NULL) +
  scale_x_continuous(labels = \(x) paste0(100 * x, "%"), limits = c(0, 0.85)) +
  labs(x = "Event rate among flagged (95% CI)", y = NULL) +
  theme(panel.grid.major.y = element_line(colour = "grey95", linewidth = 0.25))
pb2 <- ggplot(s[rule_s != "All-comers, no OF at entry"], aes(pct_flag_with_OF0, rule_s, colour = analysis)) +
  geom_linerange(aes(xmin = pct_flag_with_OF0, xmax = pct_flag_with_OF0), linewidth = 0.35, position = pd) +
  geom_point(size = 1.2, position = pd) +
  scale_colour_manual(values = COL_AN, name = NULL) +
  scale_x_continuous(labels = \(x) paste0(100 * x, "%"), limits = c(0, 1)) +
  scale_y_discrete(drop = FALSE, limits = levels(s$rule_s)) +
  labs(x = "Flagged with OF at entry", y = NULL) +
  theme(axis.text.y = element_blank(), panel.grid.major.y = element_line(colour = "grey95", linewidth = 0.25))
pb <- (pb1 | pb2) + plot_layout(widths = c(1.6, 1), guides = "collect") & theme(legend.position = "bottom")

p <- wrap_elements(full = pa) / wrap_elements(full = pb) + plot_layout(heights = c(1, 1.05)) +
  plot_annotation(tag_levels = list(c("a", "b")))
save_pub(p, "FigureS4_tradeoff_local_subsets", 183, 160)
