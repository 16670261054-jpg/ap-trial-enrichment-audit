source("00_config.R")
s2 <- fread(file.path(RES, "r1_tables2_trials.csv"), encoding = "UTF-8")
nm <- sub(" \\[\\d+\\]$", "", s2[[1]])
sim <- s2[["Simulated in this study"]]
n_all <- nrow(s2); n_sim <- sum(grepl("^Yes", sim)); n_not <- n_all - n_sim
stopifnot(n_all == 15, n_sim == 8, n_not == 7)
sx <- paste(readLines(file.path(BASE, "literature/t01.xml"), warn = FALSE), collapse = ""); stopifnot(grepl("<Count>135</Count>", sx, fixed = TRUE))
why <- s2[["Reconstruction in this study (direction of bias)"]]
NOT <- c("TRACE: needs CT severity score", "TIMING: late phase", "APCAP: organ failure required",
         "Albumin infusion: ICU setting, no score", "Pentoxifylline pilot: rule not reported",
         "Ketorolac: rule wording ambiguous", "COX-2 inhibitors (2020): same criterion
   as APACHE II ≥8")
stopifnot(length(NOT) == n_not)
ok <- c("TRACE", "TIMING", "APCAP", "Albumin infusion", "Pentoxifylline pilot", "Ketorolac", "COX-2 inhibitors")
stopifnot(setequal(ok, nm[!grepl("^Yes", sim)]))

box <- \(x, y, w, h, lab, fill, col = "grey45", sz = 2.1, face = "plain", hj = 0.5)
  list(annotate("rect", xmin = x - w / 2, xmax = x + w / 2, ymin = y - h / 2, ymax = y + h / 2,
                fill = fill, colour = col, linewidth = 0.3),
       annotate("text", x = if (hj == 0) x - w / 2 + 0.08 else x, y = y, label = lab, size = sz, hjust = hj,
                lineheight = 1, fontface = face, family = FONT))
arr <- \(x, y, xe, ye) annotate("segment", x = x, y = y, xend = xe, yend = ye, linewidth = 0.35, colour = "grey40",
                               arrow = arrow(length = unit(1.2, "mm"), type = "closed"))

hd <- \(s) paste0("**", s, "**")
p <- ggplot() +
  box(3.35, 5.4, 6.1, 0.9, sprintf("PubMed search (29 September 2026): 135 records, including 13 of the trials;
2 further trials (CARPO, TIMING) from other sources
%d randomized acute pancreatitis trials and their enrollment rules", n_all),
      "#F0F0F0", sz = 2.5, face = "bold") +
  arr(3.35, 5.07, 3.35, 3.85) + arr(3.35, 4.45, 6.55, 4.45) +
  box(8.25, 4.4, 3.3, 1.9, paste0(sprintf("Rules not simulated (%d trials)
", n_not), paste(NOT, collapse = "
")),
      "#FBEAEA", col = "#B2182B", sz = 2.5, hj = 0) +
  box(3.35, 3.45, 6.1, 0.75, sprintf("Severity criteria reconstructed from %d trials:
10 rules simulated (9 trial rules and BISAP ≥3 as reference)", n_sim),
      "#EAF1F8", col = "#2166AC", sz = 2.5) +
  arr(1.85, 3.07, 1.85, 2.55) + arr(4.95, 3.07, 4.95, 2.55) +
  box(1.85, 1.65, 3.0, 1.75, paste("Main analysis (6 rules)", "SIRS ≥2 (simplified from CARPO)", "APACHE II ≥8", "Glasgow (Imrie) ≥3",
                                    "PYTHON/APEC rule", "COX-2 trial rule (2025)", "BISAP ≥3 (reference)", sep = "
"),
      "#FFFFFF", col = "#2166AC", sz = 2.5) +
  box(4.95, 1.65, 3.0, 1.75, paste("Further rules (4)", "SIRS ≥2 with hypoxemia (Auxora)", "APACHE II ≥8 and CRP >150 mg/L",
                                    "(local ward only)", "All-comers (GOULASH)", "All-comers without OF", "at entry (WATERFALL)", sep = "
"),
      "#FFFFFF", col = "grey45", sz = 2.5) +
  coord_cartesian(xlim = c(0.25, 10), ylim = c(0.65, 5.9), expand = FALSE) + theme_void()
save_pub(p, "FigureS6_rule_flow", 174, 95)
