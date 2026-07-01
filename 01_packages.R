###############################################################################
# 01_packages.R
#
# HEK293 Multiomics Pipeline
#
# Installs and loads all required packages
# Creates project folders
# Sets reproducibility options
###############################################################################

message("--------------------------------------------------------")
message("Step 1: Checking packages")
message("--------------------------------------------------------")

###############################################################################
# Check R version
###############################################################################

message("R version: ", R.version.string)

###############################################################################
# CRAN packages
###############################################################################

cran_packages <- c(
  
  "data.table",
  "dplyr",
  "stringr",
  "readr",
  "ggplot2",
  "plotly",
  "htmlwidgets",
  "viridis",
  "uwot",
  "openxlsx"
  
)

###############################################################################
# Install missing CRAN packages
###############################################################################

missing_cran <- cran_packages[
  !(cran_packages %in% installed.packages()[, "Package"])
]

if(length(missing_cran) > 0){
  
  message("Installing missing CRAN packages...")
  
  install.packages(
    missing_cran,
    dependencies = TRUE
  )
  
}

###############################################################################
# Bioconductor
###############################################################################

if(!requireNamespace("BiocManager", quietly = TRUE)){
  
  install.packages("BiocManager")
  
}

###############################################################################
# Bioconductor packages
###############################################################################

bioc_packages <- c(
  
  "Biostrings",
  "AnnotationDbi",
  "org.Hs.eg.db",
  "GO.db"
  
)

missing_bioc <- bioc_packages[
  !(bioc_packages %in% installed.packages()[, "Package"])
]

if(length(missing_bioc) > 0){
  
  message("Installing missing Bioconductor packages...")
  
  BiocManager::install(
    missing_bioc,
    ask = FALSE,
    update = FALSE
  )
  
}

###############################################################################
# Load packages
###############################################################################

all_packages <- c(
  cran_packages,
  bioc_packages
)

invisible(
  lapply(
    all_packages,
    library,
    character.only = TRUE
  )
)

message("Packages loaded successfully.")

###############################################################################
# Create project folders
###############################################################################

folders <- c(
  
  "results",
  "results/tables",
  "results/statistics",
  "figures",
  "figures/png",
  "figures/pdf",
  "figures/html"
  
)

for(folder in folders){
  
  if(!dir.exists(folder)){
    
    dir.create(
      folder,
      recursive = TRUE
    )
    
  }
  
}

message("Output folders checked.")

###############################################################################
# Reproducibility
###############################################################################

set.seed(12345)

options(stringsAsFactors = FALSE)

###############################################################################
# Session information
###############################################################################

writeLines(
  
  capture.output(sessionInfo()),
  
  "results/sessionInfo.txt"
  
)

message("Session information saved.")

message("✓ Package setup completed.\n")