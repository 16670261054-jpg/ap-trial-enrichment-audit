source("00_config.R")
POP <- c(Primary = "All patients", noOF = "No organ failure at enrollment")
COL_POP <- setNames(c("grey15", "#D6604D"), POP)
MET <- c(N_per_arm = "Patients per arm", N_screen = "Patients screened")
E0 <- rd("fig_enrich.csv")
E0 <- E0[outcome == "Primary" | (cohort == "Local ward" & outcome == "Primary, no OF at entry") |
         (cohort != "Local ward" & outcome == "New-onset OF")]
E0[outcome != "Primary", outcome := "noOF"]
E0 <- E0[outcome %in% names(POP) & n_enrol >= 30 & is.finite(N_per_arm) & is.finite(N_screen)]
E0[, `:=`(cohort = factor(cohort, COH3), pop = factor(POP[outcome], POP))]
L <- melt(E0, id.vars = c("cohort", "score", "pop", "cut", "pct_enrol"), measure.vars = names(MET),
          variable.name = "met", value.name = "n")
L[, met := factor(MET[as.character(met)], MET)]
setorder(L, cohort, score, pop, met, -pct_enrol)
TC <- data.table(score = c("APACHE II", "BISAP", "Glasgow", "SIRS"), cut = c(8, 3, 3, 2))
M <- L[TC, on = .(score, cut), nomatch = 0]
fwrite(M[, .(cohort, score, cut, pop, met, pct_enrol, n)], file.path(BASE, "results/fig5_trial_threshold_points.csv"))

draw <- function(sc, lab_pts = TRUE) {
  d <- L[score == sc]; m <- M[score == sc]
  ggplot(d, aes(pct_enrol, n, colour = pop)) +
    geom_step(linewidth = 0.6, direction = "vh") +
    geom_point(data = m, size = 1.9, shape = 21, fill = "white", stroke = 0.6) +
    { if (lab_pts) geom_label(data = m, aes(label = comma(n)), size = 1.9, fontface = "bold", linewidth = 0, fill = alpha("white", 0.85),
                              label.padding = unit(0.4, "mm"),
                             vjust = ifelse(m$pop == POP[2], -0.9, 1.9), show.legend = FALSE) } +
    facet_grid2(met ~ cohort, scales = "free_y", independent = "none", switch = "y",
                strip = strip_themed(
                  background_x = elem_list_rect(fill = COL_COHORT[COH3], colour = NA),
                  text_x = elem_list_text(colour = "white", face = "bold"))) +
    scale_colour_manual(values = COL_POP, name = NULL) +
    scale_x_reverse(labels = \(x) paste0(100 * x, "%"), breaks = c(1, 0.75, 0.5, 0.25)) +
    scale_y_log10(labels = label_comma(), breaks = c(30, 100, 300, 1000, 3000, 10000, 30000),
                  expand = expansion(mult = 0.12)) +
    annotation_logticks(sides = "l", linewidth = 0.2, short = unit(0.5, "mm"), mid = unit(0.8, "mm"),
                        long = unit(1.1, "mm")) +
    labs(x = "Share of patients enrolled (stricter threshold →)", y = NULL) +
    theme(legend.position = "bottom", strip.placement = "outside", strip.text.y = element_text(size = 7), strip.background.y = element_blank(),
          panel.grid.major.y = element_line(colour = "grey93", linewidth = 0.25), panel.spacing = unit(3, "mm"))
}
save_pub(draw("APACHE II"), "Figure5_enrichment_curves", 183, 110)

ps <- lapply(c("APACHE II", "BISAP", "Glasgow", "SIRS"), \(s) draw(s, FALSE) +
               labs(tag = NULL, subtitle = NULL) + theme(legend.position = "none"))
ps[[4]] <- ps[[4]] + theme(legend.position = "bottom")
p <- wrap_plots(ps, ncol = 2) + plot_annotation(tag_levels = "a")
save_pub(p, "FigureS5_enrichment_all_scores", 183, 200)
