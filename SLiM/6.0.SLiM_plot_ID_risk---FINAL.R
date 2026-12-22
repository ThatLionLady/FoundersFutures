# Supplemental Figure 5: SLiM IDrisk
#
# FROH (ROH > 2 Mb) vs heterozygosity in non-ROH regions for each simulated individual,
# with kernel density contours and theoretical risk thresholds.
# Rows = simulation scenario, columns = cycle.
#
# Input:  FROH_Summary.txt, ZERO/FROH_Summary.txt
#         heterozygosity_per_kb_all_samples.csv, ZERO/heterozygosity_per_kb_all_samples.csv
#         (ZERO/ holds the cycle 0 results)
# Output: Plots/GRID_Mean_IDrisk_S5.pdf

library(data.table)
library(MASS)
library(dplyr)

setwd("/home/ubuntu/USS/caitlin/ZDC/FF-Century-SLiM/")
dir.create("Plots", showWarnings = FALSE)

SIM_ORDER   <- c("R", "N", "W", "D")    # Reintro, noSupp, w1Supp, duoSupp
CYCLE_ORDER <- c(0, 5, 25, 50, 100)

######################################################
# STEP 1: Load and Merge FROH and Heterozygosity
######################################################

# Load FROH summary data
froh_all <- fread("FROH_Summary.txt")
froh_zero <- fread("ZERO/FROH_Summary.txt")
final_results <- bind_rows(froh_all, froh_zero)

# Load HET summary data
het_all <- read.csv("heterozygosity_per_kb_all_samples.csv")
het_zero <- read.csv("ZERO/heterozygosity_per_kb_all_samples.csv")
het_summary <- bind_rows(het_all, het_zero)

# Merge FROH and heterozygosity results
merged_results <- merge(final_results[, c("Sample", "FROH_2Mb", "Chromosome", "Simulation", "Cycle", "Run")],
  het_summary[, c("Sample", "Chromosome", "Simulation", "Cycle", "Run", "HET_PER_KB")],
  by = c("Sample", "Chromosome", "Simulation", "Cycle", "Run")
)

# Calculate ID risk
merged_results <- merged_results %>%
  mutate(ID_risk_2mb = HET_PER_KB * FROH_2Mb)

######################################################
# STEP 2: Calculate Mean Across Chromosomes
######################################################

# One value per individual (Sample) for each Simulation, Cycle, and Run
mean_across_chromosomes <- merged_results %>%
  group_by(Sample, Simulation, Cycle, Run) %>%
  summarise(
    Mean_ID_risk_2mb = mean(ID_risk_2mb, na.rm = TRUE),
    chrMean_FROH_2Mb = mean(FROH_2Mb, na.rm = TRUE),
    Mean_HET = mean(HET_PER_KB, na.rm = TRUE),
    .groups = "drop"
  )

# Assign point colors based on the risk thresholds
ryPal <- colorRampPalette(c('gold1', 'darkred'))
breaks <- c(0, 0.05, 0.25, 0.5, Inf)

mean_across_chromosomes$Col <- ryPal(length(breaks) - 1)[
  as.numeric(cut(mean_across_chromosomes$Mean_ID_risk_2mb,
                 breaks = breaks,
                 include.lowest = TRUE))
]

# Define focus (run 0) vs background runs
focus_runs <- mean_across_chromosomes %>% filter(Run == 0)
other_runs <- mean_across_chromosomes %>% filter(Run != 0)

######################################################
# STEP 3: Density Plot
######################################################

# turns the FROH x heterozygosity point cloud into a continuous surface of point density,
# contour lines represent elevation lines where mountains = high density of points and valleys = low density

make_plot <- function(bg_run, focus_run, subset_run, sim, cycle) {

  # Base scatter
  plot(bg_run$chrMean_FROH_2Mb,
       bg_run$Mean_HET,
       pch = 21,
       bg  = adjustcolor(bg_run$Col, alpha.f = 0.15),
       col = NA,
       cex = 1,
       xlim = c(0, 0.6),
       ylim = c(0, 1.0),
       xlab = expression(F[ROH]),
       ylab = "Het/kb in non-ROH regions",
       main = paste("Simulation:", sim, "Cycle:", cycle))

  # Focus overlay
  if (nrow(focus_run) > 0) {
    points(focus_run$chrMean_FROH_2Mb,
           focus_run$Mean_HET,
           pch = 21,
           bg  = focus_run$Col,
           col = "black",
           lwd = 1.2,
           cex = 1.4)
  }

  # Density across all runs
  # skipped if too few points or no spread in either axis (kde2d needs both)
  if (nrow(subset_run) >= 5 &&
      sd(subset_run$chrMean_FROH_2Mb) > 0 &&
      sd(subset_run$Mean_HET) > 0) {

    dens <- MASS::kde2d(subset_run$chrMean_FROH_2Mb,
                        subset_run$Mean_HET,
                        n = 150)

    contour(dens,
            add = TRUE,
            drawlabels = FALSE,
            col = "blue",
            lwd = 0.8)
  }

  # Risk lines
  x <- seq(0.001, 0.6, length.out = 200)

  lines(x, 0.5  / x, col = "darkred", lty = 2, lwd = 2)
  lines(x, 0.25 / x, col = "red",     lty = 2, lwd = 2)
  lines(x, 0.05 / x, col = "orange",  lty = 2, lwd = 2)

  # Legend
  legend("topright",
         legend = c("Very High Risk", "High Risk", "Moderate Risk"),
         col = c("darkred", "red", "orange"),
         lty = 2, lwd = 2,
         bty = "n")
}

keep_finite <- function(d) {
  d[is.finite(d$chrMean_FROH_2Mb) & is.finite(d$Mean_HET), ]
}

######################################################
# STEP 4: Plot Grid (rows = scenario, columns = cycle)
######################################################

pdf("Plots/GRID_Mean_IDrisk_S5.pdf",
    width  = 50,
    height = 20)

par(
  mfrow = c(length(SIM_ORDER), length(CYCLE_ORDER)),   # 4 x 5, filled row by row
  mar = c(5, 4, 4, 1),
  cex = 1,
  cex.axis = 1.1,
  cex.lab  = 1.3,
  cex.main = 1.3,
  lwd = 1
)

for (sim in SIM_ORDER) {
  for (cycle in CYCLE_ORDER) {

    focus_run  <- keep_finite(subset(focus_runs,              Simulation == sim & Cycle == cycle))
    bg_run     <- keep_finite(subset(other_runs,              Simulation == sim & Cycle == cycle))
    subset_run <- keep_finite(subset(mean_across_chromosomes, Simulation == sim & Cycle == cycle))

    cat(sim, cycle, "bg n =", nrow(bg_run), " all n =", nrow(subset_run), "\n")

    if (nrow(subset_run) == 0) {
      plot.new()                                   # keeps the grid aligned
      title(main = paste("Simulation:", sim, "Cycle:", cycle, "(no data)"))
      next
    }

    make_plot(bg_run, focus_run, subset_run, sim, cycle)
  }
}

dev.off()