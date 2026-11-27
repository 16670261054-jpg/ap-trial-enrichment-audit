for (f in c("fig0_flow.R", "fig1_trials.R", "fig2_composition.R", "fig3_samplesize.R", "fig4_sensitivity.R",
            "fig5_roc.R", "fig6_enrichment.R", "fig7_dilution.R", "figS1_overlap.R", "figS2_tradeoff.R")) {
  cat("==>", f, "\n")
  sys.source(f, envir = new.env())
}
cat("ALL_DONE\n")
