source("00_config.R")
m <- rd("fig_rule_main.csv")
RO <- RULE_ORDER[RULE_ORDER != "ICU admission"]
m <- m[crp_sparse == FALSE & rule_s %in% RO & cohort %in% COH3]
m[, cohort := factor(cohort, COH3)]
m[, rule_s := factor(rule_s, rev(RO))]
wil <- \(x, n) { z <- 1.96; p <- x / n; c0 <- (p + z^2 / (2 * n)) / (1 + z^2 / n)
                 h <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / (1 + z^2 / n); cbind(c0 - h, c0 + h) }
m[, n_ev_of0 := round(pct_events_already_OF0 * n_flag_event)]
m[, c("lo_t0", "hi_t0") := as.data.table(wil(n_ev_of0, n_flag_event))]
fwrite(m[, .(cohort, rule_s, n_flag_event, share_t0 = pct_events_already_OF0, lo_t0, hi_t0,
             share_24h = pct_events_already_OF0_rule)], file.path(RES, "fig3a_points.csv"), bom = TRUE)

band <- data.table(y = seq(1, length(RO), 2))
pa <- ggplot(m, aes(y = rule_s)) +
  geom_rect(data = band, aes(xmin = -Inf, xmax = Inf, ymin = y - 0.5, ymax = y + 0.5), inherit.aes = FALSE,
            fill = "grey97") +
  annotate("rect", xmin = 0.5, xmax = 1, ymin = -Inf, ymax = Inf, fill = "#FBEFEF") +
  geom_vline(xintercept = 0.5, linewidth = 0.3, linetype = "22", colour = "grey45") +
  geom_segment(aes(x = pct_events_already_OF0, xend = pct_events_already_OF0_rule, yend = rule_s),
               colour = "grey55", linewidth = 0.9, alpha = 0.55, lineend = "round", na.rm = TRUE) +
  geom_linerange(aes(xmin = lo_t0, xmax = hi_t0), colour = "grey20", linewidth = 0.3) +
  geom_point(aes(x = pct_events_already_OF0_rule), shape = 23, size = 1.9, fill = "white", colour = "#67001F",
             stroke = 0.55, na.rm = TRUE) +
  geom_point(aes(x = pct_events_already_OF0, fill = cohort), shape = 21, size = 2.1, stroke = 0.3) +
  geom_text(aes(x = pct_events_already_OF0, label = pct(pct_events_already_OF0)), size = 1.75, vjust = -1.05,
            colour = "grey15", family = FONT) +
  geom_text(aes(x = pct_events_already_OF0_rule, label = pct(pct_events_already_OF0_rule)), size = 1.75,
            vjust = -1.05, colour = "#67001F", fontface = "bold", family = FONT, na.rm = TRUE) +
  annotate("text", x = 0.51, y = length(RO) + 0.62, label = "Majority of events", hjust = 0, size = 1.8,
           colour = "#B2182B", family = FONT) +
  facet_wrap2(~cohort, nrow = 1, strip = strip_coh(COH3)) +
  scale_fill_manual(values = COL_COHORT[COH3], guide = "none") +
  scale_x_continuous(limits = c(0.2, 1.04), breaks = c(0.25, 0.5, 0.75, 1), labels = \(x) paste0(100 * x, "%"),
                     expand = expansion(0)) +
  scale_y_discrete(expand = expansion(add = c(0.6, 1))) +
  labs(x = "Captured end-point events with organ failure at enrollment", y = NULL) +
  theme(axis.ticks.y = element_blank(), axis.line.y = element_blank(), panel.spacing = unit(3.5, "mm"),
        axis.text.y = element_text(size = 6.5, colour = "grey10"))
key <- data.table(x = c(0.05, 0.42), lab = c("Time zero (lower bound, 95% CI)", "End of 24-h scoring window (upper bound)"))
pk <- ggplot(key) +
  geom_point(aes(x, 0), shape = c(21, 23), size = 2, fill = c("grey40", "white"), colour = c("grey20", "#67001F"),
             stroke = 0.5) +
  geom_text(aes(x + 0.02, 0, label = lab), hjust = 0, size = 2, family = FONT) +
  coord_cartesian(xlim = c(0, 1), ylim = c(-0.5, 0.5)) + theme_void()

cl <- melt(m, id.vars = c("cohort", "rule_s", "n_flag"),
           measure.vars = c("n_OF0_event", "n_OF0_noevent", "n_new_event", "n_new_noevent"),
           variable.name = "grp", value.name = "n")
cl[, grp := factor(grp, c("n_OF0_noevent", "n_OF0_event", "n_new_event", "n_new_noevent"),
                   c("OF at entry, no event", "OF at entry, event", "No OF at entry, event", "No OF at entry, no event"))]
cl[, frac := n / n_flag]
cl[, side := ifelse(grepl("^OF at entry", grp), -1, 1)]
setorder(cl, cohort, rule_s, grp)
cl[, x := side * frac]
lab <- m[, .(cohort, rule_s, pct_flag, pct_flag_with_OF0)]
pb <- ggplot(cl, aes(x, rule_s, fill = grp)) +
  annotate("rect", xmin = -Inf, xmax = 0, ymin = -Inf, ymax = Inf, fill = "#FBEFEF") +
  geom_col(width = 0.7, colour = "white", linewidth = 0.2) +
  geom_vline(xintercept = 0, linewidth = 0.45) +
  geom_text(data = lab, aes(x = -pct_flag_with_OF0 - 0.03, y = rule_s, label = pct(pct_flag_with_OF0)),
            inherit.aes = FALSE, hjust = 1, size = 1.9, fontface = "bold", colour = "#B2182B", family = FONT) +
  geom_label(data = lab, aes(x = 1.1, y = rule_s, label = pct(pct_flag)), inherit.aes = FALSE, hjust = 0.5,
             size = 1.7, colour = "grey20", fill = "grey94", linewidth = 0, label.padding = unit(0.5, "mm"),
             family = FONT) +
  annotate("text", x = 1.1, y = length(RO) + 0.85, label = "% of\ncohort", size = 1.6,
           lineheight = 0.85, colour = "grey30", family = FONT) +
  scale_y_discrete(expand = expansion(add = c(0.6, 1.2))) +
  facet_wrap2(~cohort, nrow = 1, strip = strip_coh(COH3)) +
  scale_fill_manual(values = COL_COMP, breaks = names(COL_COMP), name = NULL) +
  scale_x_continuous(limits = c(-1, 1.22), breaks = c(-0.5, 0, 0.5, 1),
                     labels = c("50%", "0", "50%", "100%"), expand = expansion(0)) +
  labs(x = "Share of flagged patients (left: organ failure at time zero; right: none)", y = NULL) +
  theme(legend.position = "bottom", axis.ticks.y = element_blank(), panel.spacing = unit(3.5, "mm"),
        axis.text.y = element_text(size = 6.5, colour = "grey10")) +
  guides(fill = guide_legend(nrow = 1))

p <- (pa / pk / pb) + plot_layout(heights = c(1, 0.07, 1)) +
  plot_annotation(tag_levels = list(c("a", "", "b")))
save_pub(p, "Figure3_flagged_composition", 183, 160)
