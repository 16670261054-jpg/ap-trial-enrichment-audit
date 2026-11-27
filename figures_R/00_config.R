suppressPackageStartupMessages({
  library(ggplot2); library(data.table); library(patchwork)
  library(scales); library(stringr); library(ggrepel)
  library(ggdist); library(ggh4x)
})

BASE <- dirname(getwd())
RES  <- file.path(BASE, "results")
PUBDIR <- file.path(BASE, "figures")
dir.create(PUBDIR, recursive = TRUE, showWarnings = FALSE)
if (.Platform$OS.type == "windows") windowsFonts(Arial = windowsFont("Arial"))
FONT <- "Arial"
SEED <- 123

theme_pub <- function(base_size = 7) {
  theme_classic(base_size = base_size, base_family = FONT) +
    theme(axis.line = element_line(linewidth = 0.35),
          axis.ticks = element_line(linewidth = 0.35),
          axis.text = element_text(colour = "grey15"),
          legend.key.size = unit(3, "mm"),
          legend.background = element_blank(),
          strip.background = element_blank(),
          strip.text = element_text(size = base_size, face = "bold"),
          panel.grid.major.x = element_line(colour = "grey92", linewidth = 0.25),
          plot.tag = element_text(size = base_size + 3, face = "bold"),
          plot.title = element_blank(), plot.subtitle = element_blank())
}
theme_set(theme_pub())

COL_COHORT <- c(`Local ward` = "#B2182B", `MIMIC-IV hospital` = "#92C5DE",
                `MIMIC-IV ICU` = "#2166AC", eICU = "#E08214")
COHORT_ORDER <- names(COL_COHORT)
COL_COMP <- c(`OF at entry, event` = "#B2182B", `OF at entry, no event` = "#F4A582",
              `No OF at entry, event` = "#2166AC", `No OF at entry, no event` = "#D1E5F0")
RULE_ORDER <- c("SIRS \u22652", "APACHE II \u22658", "Glasgow \u22653", "BISAP \u22653", "CRP >150 mg/L",
                "APACHE \u22658 and CRP >150", "PYTHON/APEC rule", "COX-2 trial rule", "ICU admission",
                "All-comers")

us_spell <- function(x) gsub("randomis", "randomiz", gsub("Enrolment", "Enrollment", gsub("enrolment", "enrollment", x)))
rd <- function(f) {
  d <- fread(file.path(RES, f), encoding = "UTF-8")
  for (j in names(d)[vapply(d, is.character, logical(1))]) set(d, j = j, value = us_spell(d[[j]]))
  d
}
pct <- function(x, d = 0) sprintf(paste0("%.", d, "f%%"), 100 * x)

save_pub <- function(p, name, w, h) {
  f <- function(ext) file.path(PUBDIR, paste0(name, ".", ext))
  ggsave(f("pdf"), p, width = w / 25.4, height = h / 25.4, device = cairo_pdf, bg = "white")
  ggsave(f("svg"), p, width = w / 25.4, height = h / 25.4, bg = "white")
  grDevices::png(f("png"), width = w, height = h, units = "mm", res = 300, type = "cairo", bg = "white")
  print(p); dev.off()
  grDevices::tiff(f("tiff"), width = w, height = h, units = "mm", res = 600, type = "cairo",
                  compression = "lzw", bg = "white")
  print(p); dev.off()
  cat("saved:", name, "\n")
}

COH3 <- c("Local ward", "MIMIC-IV ICU", "eICU")
strip_coh <- function(levs) strip_themed(
  background_x = elem_list_rect(fill = COL_COHORT[levs], colour = NA),
  text_x = elem_list_text(colour = ifelse(levs == "MIMIC-IV hospital", "grey10", "white"), face = "bold"))
