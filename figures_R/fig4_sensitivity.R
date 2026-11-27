source("00_config.R")
s <- rd("fig_sensitivity.csv")
AN <- c("Primary", "CKD excluded", "Organ-support end point", "New-onset OF")
AN_LAB <- c("Persistent OF (Marshall)", "Persistent OF, CKD excluded", "Organ-support end point",
            "New-onset OF after 24 h")
COL_AN <- setNames(c("grey25", "#92C5DE", "#D6604D", "#67001F"), AN_LAB)
ICU2 <- c("MIMIC-IV ICU", "eICU")
s <- s[analysis %in% AN & cohort %in% ICU2 & rule_s %in% c(RULE_ORDER, "All-comers, no OF at entry")]
s <- s[!(rule_s %in% c("CRP >150 mg/L", "APACHE \u22658 and CRP >150"))]
lv <- rev(c(RULE_ORDER, "All-comers, no OF at entry"))
s[, rule_s := factor(rule_s, lv[lv %in% unique(rule_s)])]
s[, analysis := factor(AN_LAB[match(analysis, AN)], AN_LAB)]
s[, cohort := factor(cohort, ICU2)]
fwrite(s[, .(cohort, rule_s, analysis, n_flag, PPV, PPV_lo, PPV_hi, N_per_arm_RRR25)],
       file.path(RES, "figS2_points.csv"))
nr <- nlevels(s$rule_s)
band <- data.table(ymin = seq(0.5, nr - 0.5, 2))[, ymax := ymin + 1]
pd <- position_dodge(width = 0.72, reverse = TRUE)
strip2 <- strip_coh(ICU2)

base_layers <- function(x0 = -Inf, x1 = Inf) list(
  geom_rect(data = band, aes(xmin = x0, xmax = x1, ymin = ymin, ymax = ymax), inherit.aes = FALSE,
            fill = "grey96"),
  facet_wrap2(~cohort, nrow = 1, strip = strip2),
  scale_colour_manual(values = COL_AN, name = NULL),
  scale_fill_manual(values = COL_AN, name = NULL),
  scale_shape_manual(values = c(21, 21, 24, 24), name = NULL),
  theme(legend.position = "top", legend.justification = "left", axis.line.y = element_blank(),
        axis.ticks.y = element_blank(), panel.spacing = unit(4, "mm")),
  guides(colour = guide_legend(nrow = 2), fill = guide_legend(nrow = 2), shape = guide_legend(nrow = 2)))

pa <- ggplot(s, aes(PPV, rule_s, colour = analysis, fill = analysis)) +
  base_layers() +
  geom_linerange(aes(xmin = PPV_lo, xmax = PPV_hi), linewidth = 0.45, alpha = 0.7, position = pd, show.legend = FALSE,
                 lineend = "round") +
  geom_point(aes(shape = analysis), size = 1.5, colour = "white", stroke = 0.25, position = pd) +
  scale_x_continuous(labels = \(x) paste0(100 * x, "%"), limits = c(0, NA), expand = expansion(c(0, 0.04))) +
  labs(x = "Event rate among flagged patients (95% CI)", y = NULL)

pb <- ggplot(s, aes(N_per_arm_RRR25, rule_s, colour = analysis, fill = analysis)) +
  base_layers(150, 8000) +
  geom_line(aes(group = rule_s), colour = "grey70", linewidth = 0.3, orientation = "y") +
  geom_point(aes(shape = analysis), size = 1.5, colour = "white", stroke = 0.25) +
  scale_x_log10(breaks = c(200, 500, 1000, 2000, 5000), labels = comma, expand = expansion(0)) +
  annotation_logticks(sides = "b", linewidth = 0.2, short = unit(0.4, "mm"), mid = unit(0.7, "mm"),
                      long = unit(1, "mm"), outside = TRUE) +
  coord_cartesian(clip = "off") +
  labs(x = "Patients per arm for a 25% relative risk reduction (log scale)", y = NULL)

p <- (pa / pb) + plot_layout(guides = "collect") + plot_annotation(tag_levels = "a") &
  theme(legend.position = "top", legend.justification = "left")
save_pub(p, "FigureS2_sensitivity", 183, 165)
