source("00_config.R")
J <- rd("fig_jaccard_long.csv")
U <- rd("fig_upset_long.csv")
COHS <- c("Local ward", "MIMIC-IV ICU", "eICU")
RS <- c("SIRS \u22652", "APACHE II \u22658", "Glasgow \u22653", "BISAP \u22653", "CRP >150 mg/L")

J <- J[r1 %in% RS & r2 %in% RS]
J[, `:=`(i = match(r1, RS), j = match(r2, RS))]
J <- J[i > j]
J[, `:=`(r1 = factor(r1, RS), r2 = factor(r2, RS), cohort = factor(cohort, COHS))]
pa <- ggplot(J, aes(r2, r1, fill = jaccard)) +
  geom_tile(colour = "white", linewidth = 0.6) +
  geom_text(aes(label = sprintf("%.2f", jaccard), colour = jaccard > 0.45), size = 1.9, family = FONT) +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "grey15"), guide = "none") +
  scale_fill_gradientn(colours = c("#F7FBFF", "#9ECAE1", "#2171B5", "#08306B"), limits = c(0, 1),
                       name = "Jaccard index") +
  scale_y_discrete(limits = rev) +
  facet_wrap2(~cohort, nrow = 1, strip = strip_coh(COHS)) +
  coord_equal() +
  labs(x = NULL, y = NULL) +
  theme(axis.text.x = element_text(angle = 40, hjust = 1), axis.line = element_blank(), axis.ticks = element_blank(),
        panel.grid.major.x = element_blank(), legend.position = "right",
        legend.key.height = unit(6, "mm"), legend.key.width = unit(2, "mm"))

up_one <- function(coh, top = 10) {
  u <- U[cohort == coh][order(-n)][seq_len(min(.N, top))]
  rr <- strsplit(u$rules[1], "|", fixed = TRUE)[[1]]
  u[, id := factor(seq_len(.N))]
  u[, rate := events / n]
  mat <- u[, .(rule = rr, on = sapply(rr, \(r) r %in% strsplit(combo, "&", fixed = TRUE)[[1]])), by = id]
  mat[, rule := factor(rule, rev(rr))]
  seg <- mat[on == TRUE, .(lo = min(as.integer(rule)), hi = max(as.integer(rule))), by = id]
  bars <- melt(u[, .(id, `Event` = events, `No event` = n - events)], id.vars = "id",
               variable.name = "o", value.name = "k")
  bars[, o := factor(o, c("No event", "Event"))]
  u[, cohort := coh]; bars[, cohort := coh]
  fill_o <- c(`No event` = "grey85", Event = unname(COL_COHORT[coh]))
  pt <- ggplot(bars, aes(id, k, fill = o)) +
    geom_col(width = 0.7) +
    geom_text(data = u, aes(id, n, label = pct(rate)), inherit.aes = FALSE, vjust = -0.4, size = 1.6,
              colour = COL_COHORT[coh], fontface = "bold", family = FONT) +
    facet_wrap2(~cohort, strip = strip_coh(coh)) +
    scale_fill_manual(values = fill_o, name = NULL, guide = "none") +
    scale_y_continuous(expand = expansion(c(0, 0.15)), labels = comma) +
    labs(x = NULL, y = if (coh == COHS[1]) "Patients" else NULL) +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.line.x = element_blank(),
          panel.grid.major.x = element_blank(), panel.grid.major.y = element_line(colour = "grey93", linewidth = 0.25))
  pm <- ggplot(mat, aes(id, rule)) +
    geom_point(aes(colour = on), size = 1.6) +
    geom_segment(data = seg, aes(x = id, xend = id, y = lo, yend = hi), inherit.aes = FALSE,
                 linewidth = 0.45, colour = "grey15") +
    scale_colour_manual(values = c(`TRUE` = "grey15", `FALSE` = "grey88"), guide = "none") +
    labs(x = NULL, y = NULL) +
    theme(axis.text.x = element_blank(), axis.ticks = element_blank(), axis.line = element_blank(),
          panel.grid.major.x = element_blank(),
          panel.grid.major.y = element_line(colour = "grey95", linewidth = 2.2))
  pt / pm + plot_layout(heights = c(1.6, 1))
}
pb <- wrap_plots(lapply(COHS, up_one), nrow = 1)

p <- wrap_elements(full = pa) / wrap_elements(full = pb) + plot_layout(heights = c(1, 1.25)) +
  plot_annotation(tag_levels = list(c("a", "b")))
save_pub(p, "FigureS3_rule_overlap", 183, 165)
