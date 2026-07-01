###############################################################################
# HEK293 Multiomics Pipeline
# Integrating UTRdb + TTDB + PaxDB
#
# Author: Maria Vict
# Pipeline developed with OpenAI ChatGPT
#
# Version: 1.0
###############################################################################

cat("\n")
cat("========================================================\n")
cat(" HEK293 Multiomics Pipeline\n")
cat("========================================================\n\n")

start_time <- Sys.time()

###############################################################################
# Run pipeline
###############################################################################

source("scripts/01_packages.R")

source("scripts/02_read_UTRdb.R")

source("scripts/03_read_TTDB.R")

source("scripts/04_read_PaxDB.R")

source("scripts/05_merge_data.R")

source("scripts/06_GO_annotation.R")

source("scripts/07_statistics.R")

###############################################################################
# Figure generation
###############################################################################

source("scripts/08_plot_functions.R")

source("scripts/09_make_figures.R")

###############################################################################
# Export
###############################################################################

source("scripts/10_export_results.R")

source("scripts/11_export_data.R")

###############################################################################
# Finish
###############################################################################

runtime <- round(
  
  as.numeric(
    difftime(
      Sys.time(),
      start_time,
      units = "mins"
    )
  ),
  
  2
  
)

cat("\n")
cat("========================================================\n")
cat(" Pipeline completed successfully!\n")
cat("========================================================\n")
cat(" Total runtime:", runtime, "minutes\n")
cat("========================================================\n")