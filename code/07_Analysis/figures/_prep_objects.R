# ============================================================================
# _prep_objects.R — source core_setup once, cache the phyloseq objects the
# manuscript-figure scripts need so they don't each pay the setup cost.
# Run once:  Rscript code/07_Analysis/figures/_prep_objects.R
# ============================================================================

source("code/07_Analysis/figures/_figure_theme.R")
root <- FIG_ROOT

message("Sourcing core_setup.R (builds ps1/ps2, ~1-2 min)...")
source(file.path(root, "code/07_Analysis/core_setup.R"))

# Inspect available sample metadata columns (guides figure construction).
cat("\n=== sample_data(ps1) columns ===\n")
print(colnames(as(phyloseq::sample_data(ps1), "data.frame")))
cat("\n=== Species x Locality (ps1) ===\n")
sd1 <- as(phyloseq::sample_data(ps1), "data.frame")
if ("Species" %in% names(sd1) && "Locality_Name" %in% names(sd1))
  print(table(sd1$Species, sd1$Locality_Name))

# Cache the flat rarefied objects + palette for downstream figure scripts.
saveRDS(ps1, file.path(FIG_CACHE, "ps1.rds"))
saveRDS(ps2, file.path(FIG_CACHE, "ps2.rds"))
saveRDS(GLOBAL_FAMILY_COLORS, file.path(FIG_CACHE, "family_palette.rds"))
cat("\nCached ps1/ps2/palette to", FIG_CACHE, "\n")
