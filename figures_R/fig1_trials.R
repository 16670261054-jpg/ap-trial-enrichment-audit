source("00_config.R")
T <- rd("fig_trial_anchor.csv")
B <- rd("fig_trial_baselineOF.csv")

T[, gap := observed - assumed]
T[, lab := sprintf("%s
%s", trial, journal)]
T <- T[order(gap)]
T[, lab := factor(lab, levels = rev(lab))]
T[, res := factor(result, c("Negative", "Positive"), c("Neutral trial", "Positive trial"))]
COL_RES <- c("Neutral trial" = "#B2182B", "Positive trial" = "#2166AC")

pa <- ggplot(T, aes(y = lab)) +
  geom_rect(aes(xmin = -Inf, xmax = Inf, ymin = as.numeric(lab) - 0.45, ymax = as.numeric(lab) + 0.45),
            data = T[seq(1, .N, 2)], fill = "grey96", inherit.aes = FALSE) +
  geom_segment(aes(x = assumed, xend = observed, yend = lab, colour = res), linewidth = 1.1, lineend = "round", show.legend = FALSE) +
  geom_point(aes(x = assumed), shape = 21, fill = "white", colour = "grey20", size = 2.4, stroke = 0.45) +
  geom_point(aes(x = observed, fill = res), shape = 21, colour = "grey15", size = 2.6, stroke = 0.3) +
  geom_text(aes(x = 0.8, y = as.numeric(lab) + 0.32, label = endpoint), hjust = 0, size = 1.8,
            fontface = "italic", colour = "grey40") +
  geom_text(aes(x = 64, label = sprintf("%+.1f", gap), colour = res), hjust = 1, size = 2.2, fontface = "bold",
            show.legend = FALSE) +
  annotate("text", x = 64, y = nrow(T) + 0.75, label = "Δ, pts", hjust = 1, size = 2, colour = "grey30") +
  scale_colour_manual(values = COL_RES) +
  scale_fill_manual(values = COL_RES, name = NULL) +
  scale_x_continuous(limits = c(0, 64), breaks = seq(0, 60, 10), labels = \(x) paste0(x, "%"),
                     expand = expansion(c(0.01, 0))) +
  scale_y_discrete(expand = expansion(add = c(0.6, 1))) +
  labs(x = "Control-arm primary end-point rate (○ assumed → ● observed)", y = NULL) +
  theme(legend.position = "bottom", axis.text.y = element_text(lineheight = 0.95, size = 6),
        axis.ticks.y = element_blank(), axis.line.y = element_blank())

Bl <- melt(B, id.vars = c("trial", "measure"), measure.vars = c("control", "intervention"),
           variable.name = "arm", value.name = "v")[!is.na(v)]
ordB <- B[order(control)]$trial
B[, trial := factor(trial, levels = ordB)]
Bl[, trial := factor(trial, levels = ordB)]
Bl[, arm := factor(arm, c("control", "intervention"), c("Control arm", "Intervention arm"))]
labB <- setNames(sprintf("%s
%s", B$trial, B$measure), as.character(B$trial))
B[, hi := pmax(control, intervention, na.rm = TRUE)]
pb <- ggplot(Bl, aes(v, trial)) +
  geom_segment(data = B, aes(x = 0, xend = hi, y = trial, yend = trial), colour = "#F4A582", linewidth = 2.6,
               alpha = 0.55, lineend = "butt", inherit.aes = FALSE) +
  geom_point(aes(shape = arm, fill = arm), size = 2.4, stroke = 0.4, colour = "grey15",
             position = position_nudge(y = ifelse(Bl$arm == "Control arm", 0.12, -0.12))) +
  geom_text(data = B, aes(x = 100, y = trial,
                          label = ifelse(is.na(intervention), sprintf("%g", control), sprintf("%g / %g", control, intervention))),
            hjust = 1, size = 2.1, colour = "grey20", inherit.aes = FALSE) +
  annotate("text", x = 100, y = nrow(B) + 0.75, label = "C / I, %", hjust = 1, size = 2, colour = "grey30") +
  scale_y_discrete(labels = labB, expand = expansion(add = c(0.6, 1))) +
  scale_shape_manual(values = c(21, 21), name = NULL) +
  scale_fill_manual(values = c("#B2182B", "white"), name = NULL) +
  scale_x_continuous(limits = c(0, 100), breaks = seq(0, 75, 25), labels = \(x) paste0(x, "%"),
                     expand = expansion(c(0, 0.01))) +
  labs(x = "Participants with organ dysfunction at randomization", y = NULL) +
  theme(legend.position = "bottom", axis.text.y = element_text(lineheight = 0.95, size = 6),
        axis.ticks.y = element_blank(), axis.line.y = element_blank())

p <- (pa | pb) + plot_layout(widths = c(1.2, 1)) + plot_annotation(tag_levels = "a")
save_pub(p, "Figure2_trial_anchor", 183, 90)
