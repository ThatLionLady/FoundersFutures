library(data.table)
library(dplyr)
library(ggplot2)

############################### Fast Run

# Produces two things:
#   1. FROH_Summary.txt  -- Sample, Chromosome, Simulation, Cycle, Run,
#                           FROH_2Mb, FROH_1Mb, FROH_50Kb, FROH_all
#   2. <BED_DIR>/roh_<chr>_<sim><run>_<cycle>_<SAMPLE>.bed -- one per individual per
#      cycle per run per model, for --exclude-bed in the non-ROH heterozygosity step.
#      Header-only when the individual has no ROH over 2 Mb, which is what
#      --exclude-bed needs (exclude nothing, measure the whole chromosome).
#
# COVERAGE: a PLINK .hom contains only individuals with at least one ROH, so the
# original script silently produced no row and no BED for zero-ROH animals. The roster
# is therefore taken from the .hom.indiv that PLINK writes alongside it, which has one
# row per individual. FROH is zero-filled for animals absent from the .hom. If
# .hom.indiv is missing the script warns and falls back to the .hom's IDs, which will
# under-count. Expected totals: 5 models x 10 runs x 20 cycles x N individuals.

setDTthreads(0)

setwd("ZDC/FF-Century-SLiM/")
chromosomes <- c("A1")
sims        <- c("N", "W", "R", "D")
runs        <- 0:9
CYCLES      <- seq(5, 100, 5)
WRITE_BED   <- TRUE
BED_DIR     <- "BED"   # own directory: these must not mix with other .bed files
NCORES      <- 12

if (WRITE_BED) dir.create(BED_DIR, showWarnings = FALSE, recursive = TRUE)

fai <- fread("References/LionRefs/LionRef.fasta.fai", header = FALSE)
setnames(fai, c("Chr", "Chrlgth", "Offset", "Base", "Width"))

HOM_COLS <- c("FID","ID","PHE","Chr","SNP1","SNP2","Start","End",
              "KB","NSNP","DENSITY","PHOM","PHET")
FROH_COLS <- c("FROH_2Mb","FROH_1Mb","FROH_50Kb","FROH_all")

process_file <- function(sim_name, run, cycle, chr, chr_length) {
  # File names
  stem <- sprintf("ROH/ROH_%s_%s%d_%d", chr, sim_name, run, cycle)
  hom  <- paste0(stem, ".hom")
  ind  <- paste0(stem, ".hom.indiv")
  if (!file.exists(hom)) return(NULL)
  
  # Read in ROH
  roh <- fread(hom, header = TRUE)
  if (ncol(roh) < length(HOM_COLS)) return(NULL)
  # Set column names 
  setnames(roh, seq_along(HOM_COLS), HOM_COLS)
  # Convert Kb to bases
  roh[, Length := KB * 1000]
  
  # Sample IDs: prefer the full sample file (includes zero-ROH individuals);
  # otherwise fall back to IDs in the ROH table and warn that some are missing.
    if (file.exists(ind)) {
    samples <- as.character(fread(ind, header = TRUE)[[2]])   # IID column
  } else {
    samples <- unique(as.character(roh$ID))
    warning(sprintf("%s missing: zero-ROH individuals will be absent", basename(ind)))
  }
  
  # Calculate FROH > 2Mb, 1Mb, 50Kb, ALL for each ID
  agg <- roh[, .(FROH_2Mb  = sum(Length[Length > 2e6]) / chr_length,
                 FROH_1Mb  = sum(Length[Length > 1e6]) / chr_length,
                 FROH_50Kb = sum(Length[Length > 5e4]) / chr_length,
                 FROH_all  = sum(Length)               / chr_length),
             by = .(Sample = ID)]
  froh <- merge(data.table(Sample = samples), agg, by = "Sample", all.x = TRUE)

  # Individuals with no ROH get NA after the merge; set their F_ROH values to 0.
  for (j in FROH_COLS) set(froh, which(is.na(froh[[j]])), j, 0)
  
  # Tag each row with its chromosome, simulation, cycle and run.
  froh[, `:=`(Chromosome = chr, Simulation = sim_name, Cycle = cycle, Run = run)]
  
  # Write one BED file per sample with its ROH segments longer than 2 Mb.
  # Samples with no such segments get a file with header only.
  if (WRITE_BED) {
    dir.create(BED_DIR, showWarnings = FALSE, recursive = TRUE)
    big <- roh[Length > 2e6]
    sp  <- split(big[, .(Chr, Start, End)], big$ID)
    for (s in samples) {
      d <- sp[[s]]
      writeLines(c("#CHR\tSTART\tEND",
                   if (!is.null(d) && nrow(d)) paste(d$Chr, d$Start, d$End, sep = "\t")),
                 sprintf("%s/roh_%s_%s%d_%d_%s.bed", BED_DIR, chr, sim_name, run, cycle, s))
    }
  }
  froh[] # return the F_ROH table (visible)
}

# Create empty list
res <- list()

# Process samples per chromosome (chromosomes list can be one chr long)
# Process every simulation × run × cycle file for each chromosome in parallel,
# report errors and missing files, and collect the results per chromosome.
for (chr in chromosomes) {
  # Look up the chromosome length from the FASTA index; it must match exactly once.
  chr_length <- fai$Chrlgth[fai$Chr == chr]
  if (length(chr_length) != 1L) stop("no unique FAI entry for ", chr)
  
  # All combinations of simulation, run and cycle (one job per ROH file).
  grid <- CJ(sim = sims, run = runs, cycle = CYCLES, sorted = FALSE)
  cat(sprintf("%s: %d files, chr length %d, started %s\n",
              chr, nrow(grid), chr_length, format(Sys.time())))
  out <- parallel::mclapply(seq_len(nrow(grid)), function(i)
    process_file(grid$sim[i], grid$run[i], grid$cycle[i], chr, chr_length),
    mc.cores = NCORES)
  
  # Flag failed jobs (try-error) and missing input files (NULL).
  err <- vapply(out, function(x) inherits(x, "try-error"), logical(1))
  mis <- vapply(out, is.null, logical(1))
  
  # Report how many jobs failed and show the first error.
  if (any(err)) {
    cat(sprintf("  %d of %d files raised an ERROR. First failing job:\n", sum(err), nrow(grid)))
    print(grid[err][1])
    cat("  ", as.character(out[[which(err)[1]]]), "\n", sep = "")
  }
  
  # Report how many input files were missing, with an example path.
  if (any(mis)) {
    cat(sprintf("  %d of %d ROH files NOT FOUND (e.g. %s):\n", sum(mis), nrow(grid),
                sprintf("ROH/ROH_%s_%s%d_%d.hom", chr, grid$sim[which(mis)[1]],
                        grid$run[which(mis)[1]], grid$cycle[which(mis)[1]])))
    print(head(grid[mis], 10))
  }
  
  # Stop if nothing worked; otherwise combine the successful results.
  bad <- err | mis
  if (all(bad)) stop("no ROH file was processed successfully -- see the message above")
  res[[chr]] <- rbindlist(out[!bad], use.names = TRUE)
}

# > A1: 1000 files, chr length 237612120, started 2026-11-11 16:35:13

# Write final_results to list
final_results <- rbindlist(res, use.names = TRUE)

# Set column order and write output file
setcolorder(final_results, c("Sample","Chromosome","Simulation","Cycle","Run", FROH_COLS))
final_results[, Simulation := factor(Simulation, levels = c("R","N","W","D","O"))]
fwrite(final_results, "FROH_Summary.txt", sep = "\t", quote = FALSE)

# Get FRoH calculation details
cat(sprintf("done %s\n  FROH_Summary.txt : %d rows, %d distinct samples, cycles %d-%d\n",
            format(Sys.time()), nrow(final_results), uniqueN(final_results$Sample),
            min(final_results$Cycle), max(final_results$Cycle)))

# > done 2026-11-12 10:35:15
# >   FROH_Summary.txt : 407795 rows, 498 distinct samples, cycles 5-100

# Write BED files
if (WRITE_BED)
  cat(sprintf("  BED files        : %d in %s/\n",
             length(list.files(BED_DIR, pattern = "\\.bed$")), BED_DIR))
# > BED files        : 407795 in BED/

############################### PLOT

# Reshape data (wide → long)
library(dplyr)
library(tidyr)
library(ggplot2)

froh_long <- final_results %>%
  pivot_longer(
    cols = starts_with("FROH_"),
    names_to = "Scale",
    values_to = "FROH"
  )

# Compute per-run means
# collapses individuals → gives each run a single value per cycle.

run_means <- froh_long %>%
  group_by(Simulation, Cycle, Scale, Run) %>%
  summarise(
    Run_Mean = mean(FROH, na.rm = TRUE),
    .groups = "drop"
  )

#Compute between-run variance
between_run <- run_means %>%
  group_by(Simulation, Cycle, Scale) %>%
  summarise(
    Mean_FROH = mean(Run_Mean, na.rm = TRUE),
    SD_between = sd(Run_Mean, na.rm = TRUE),
    n_runs = n(),
    SE_between = SD_between / sqrt(n_runs),
    CI_Lower = Mean_FROH - qt(0.975, df = n_runs - 1) * SE_between,
    CI_Upper = Mean_FROH + qt(0.975, df = n_runs - 1) * SE_between,
    .groups = "drop"
  )

# Plot
ggplot() +
  
  # Each run = one line (NO cross-scale connections!)
  geom_line(
    data = run_means,
    aes(
      x = Cycle,
      y = Run_Mean,
      group = interaction(Run, Scale, Simulation),
      color = Scale
    ),
    alpha = 0.25
  ) +
  
  # Mean across runs
  geom_line(
    data = between_run,
    aes(
      x = Cycle,
      y = Mean_FROH,
      group = interaction(Scale, Simulation),
      color = Scale
    ),
    linewidth = 1.2
  ) +
  
  # Between-run CI
  geom_ribbon(
    data = between_run,
    aes(
      x = Cycle,
      ymin = CI_Lower,
      ymax = CI_Upper,
      group = interaction(Scale, Simulation),
      fill = Scale
    ),
    alpha = 0.2
  ) +
  
  facet_wrap(~ Simulation) +
  theme_minimal() +
  labs(
    title = "Between-Run Variation in FROH Over Time",
    x = "Cycle",
    y = "Mean FROH"
  )

ggsave("Plots/FROH_scale_Run_variation.pdf", width = 8, height = 6)
ggsave("Plots/FROH_scale_Run_variation.png", width = 8, height = 6)
