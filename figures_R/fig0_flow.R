source("00_config.R")
f <- rd("fig_flow.csv")
f[, cohort := factor(cohort, COHORT_ORDER)]
t1 <- rd("table1a_cohorts.csv")
evOF <- unlist(t1[characteristic == "End-point events with organ failure at time zero, n (% of events)", -1])
f[, ev_of0 := as.integer(sub(" .*", "", evOF[as.character(cohort)]))]
stopifnot(!anyNA(f$ev_of0))
fmt <- \(x) formatC(x, big.mark = ",", format = "d")
f[, txt := sprintf("n = %s%s\nEnd-point events %s\nOF at t0 %s (%s)%s%s", fmt(N),
                   ifelse(hospitals > 1, sprintf(" \u00b7 %d hospitals", hospitals), ""), fmt(events), fmt(OF0),
                   pct(OF0 / N),
                   ifelse(is.na(OF0_rule), "", sprintf("\nOF by 24 h %s (%s)", fmt(as.integer(OF0_rule)), pct(OF0_rule / N))),
                   ifelse(is.na(new_onset_noOF0), "\nAdmission values only",
                          sprintf("\nNew-onset after 24 h %s", fmt(as.integer(new_onset_noOF0)))))]
f[, x := c(1, 2.6, 4.2, 5.8)[as.integer(cohort)]]
f[, sh := ev_of0 / events]
ev24 <- unlist(t1[characteristic == "End-point events with organ failure by 24 h, n (% of events)", -1])
f[, sh24 := suppressWarnings(as.integer(sub(" .*", "", ev24[as.character(cohort)]))) / events]

box <- \(x, y, w, h, lab, fill, col = "grey45", sz = 2, face = "plain")
  list(annotate("rect", xmin = x - w / 2, xmax = x + w / 2, ymin = y - h / 2, ymax = y + h / 2,
                fill = fill, colour = col, linewidth = 0.3),
       annotate("text", x = x, y = y, label = lab, size = sz, lineheight = 0.95, fontface = face, family = FONT))
hdr <- \(x, y, w, lab, fill, tcol = "white") list(
  annotate("rect", xmin = x - w / 2, xmax = x + w / 2, ymin = y - 0.19, ymax = y + 0.19, fill = fill, colour = NA),
  annotate("text", x = x, y = y, label = lab, size = 2.2, fontface = "bold", colour = tcol, family = FONT))
arr <- \(x, y, xe, ye) annotate("segment", x = x, y = y, xend = xe, yend = ye, linewidth = 0.35, colour = "grey40",
                               arrow = arrow(length = unit(1.2, "mm"), type = "closed"))

L <- list(
  hdr(3.4, 9.55, 6.4, "Published acute pancreatitis RCTs (15 trials)", "grey25"),
  box(3.4, 9.05, 6.4, 0.62, "Enrollment rules \u00b7 assumed vs observed control-arm event rates \u00b7 organ dysfunction at randomization   [Fig. 2]",
      "#F7F7F7", sz = 2),
  arr(3.4, 8.72, 3.4, 8.28))
bw <- 1.44
for (i in seq_len(nrow(f))) {
  cc <- COL_COHORT[as.character(f$cohort[i])]
  xl <- f$x[i] - bw / 2 + 0.1; xr <- f$x[i] + bw / 2 - 0.1; xm <- xl + (xr - xl) * f$sh[i]; x24 <- xl + (xr - xl) * f$sh24[i]
  L <- c(L, list(
    annotate("rect", xmin = f$x[i] - bw / 2, xmax = f$x[i] + bw / 2, ymin = 5.7, ymax = 8.2,
             fill = alpha(cc, 0.10), colour = cc, linewidth = 0.4)),
    hdr(f$x[i], 8.01, bw, as.character(f$cohort[i]), cc, ifelse(f$cohort[i] == "MIMIC-IV hospital", "grey10", "white")),
    list(annotate("text", x = f$x[i], y = 7.15, label = f$txt[i], size = 1.85, lineheight = 1, family = FONT),
         annotate("text", x = xl, y = 6.36, label = ifelse(is.na(f$sh24[i]), "Events with OF at admission", "Events with OF: at t0 | by 24 h"), hjust = 0, size = 1.6,
                  colour = "grey30", family = FONT),
         annotate("rect", xmin = xl, xmax = xr, ymin = 5.9, ymax = 6.2, fill = "white", colour = "grey60", linewidth = 0.2),
         if (!is.na(x24)) annotate("rect", xmin = xm, xmax = x24, ymin = 5.9, ymax = 6.2, fill = "#F4A582", colour = NA),
         if (!is.na(x24)) annotate("text", x = x24 - 0.03, y = 6.05, label = pct(f$sh24[i]), hjust = 1, size = 1.75,
                                   colour = "#67001F", fontface = "bold", family = FONT),
         annotate("rect", xmin = xl, xmax = xm, ymin = 5.9, ymax = 6.2, fill = "#B2182B", colour = NA),
         annotate("text", x = xm - 0.03, y = 6.05, label = pct(f$sh[i]), hjust = 1, size = 1.75, colour = "white",
                  fontface = "bold", family = FONT),
         arr(f$x[i], 5.7, f$x[i], 5.3)))
}
L <- c(L, list(
  hdr(3.4, 5.02, 6.4, "Apply trial enrollment rules (first 24 h); OF at enrollment from t0 to end of scoring window", "grey25"),
  box(3.4, 4.55, 6.4, 0.56, "SIRS \u22652 \u00b7 APACHE II \u22658 \u00b7 Glasgow \u22653 \u00b7 BISAP \u22653 \u00b7 CRP >150 mg/L \u00b7 PYTHON/APEC \u00b7 COX-2 \u00b7 ICU admission \u00b7 all-comers",
      "#FFFFFF", sz = 2),
  arr(1.6, 4.27, 1.2, 3.72), arr(3.4, 4.27, 3.4, 3.72), arr(5.2, 4.27, 5.6, 3.72),
  hdr(1.2, 3.5, 1.9, "Who is enrolled?", "#D6604D"),
  box(1.2, 2.95, 1.9, 0.72, "% flagged \u00b7 % with OF at entry\nRule overlap\n[Fig. 3; Fig. S3]", "#FDDBC7", sz = 1.85),
  hdr(3.4, 3.5, 2.2, "What do scores detect?", "#4393C3"),
  box(3.4, 2.95, 2.2, 0.72, "Score distributions · AUC: all patients
vs no OF at enrollment (new-onset OF)
[Fig. 4]", "
  hdr(5.6, 3.5, 1.9, "What does it cost?", "#5AAE61"),
  box(5.6, 2.95, 1.9, 0.72, "Event rate \u00b7 n per arm \u00b7 screening\nEnrichment curves \u00b7 power\n[Fig. 5; Figs S1, S5]", "#E5F5E0", sz = 1.85),
  annotate("text", x = 3.4, y = 2.3, size = 1.8, colour = "grey35", family = FONT,
           label = "Primary end point: persistent OF (modified Marshall in ICU cohorts) · Sensitivity: organ-support end point \u00b7 CKD excluded \u00b7 local complete-laboratory subsets [Figs S2, S4]")))

p <- ggplot() + L + coord_cartesian(xlim = c(0.2, 6.6), ylim = c(2.1, 9.8), expand = FALSE) + theme_void()
save_pub(p, "Figure1_study_flow", 183, 105)
