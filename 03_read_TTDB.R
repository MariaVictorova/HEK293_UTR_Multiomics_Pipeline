###############################################################################
# 03_read_TTDB.R
#
# Reads all TTDB HEK293 replicate files
# Creates one representative mRNA half-life per gene
###############################################################################

message("--------------------------------------------------------")
message("Step 3: Reading TTDB")
message("--------------------------------------------------------")

###############################################################################
# Locate TTDB files
###############################################################################

ttdb_files <- list.files(
  "data",
  pattern = "^species_stability_study_.*HEK293.*\\.csv$",
  full.names = TRUE
)

if(length(ttdb_files) == 0){
  
  stop("No HEK293 TTDB files found in data/")
  
}

message(length(ttdb_files), " HEK293 replicate files detected.")

###############################################################################
# Read every file
###############################################################################

ttdb_list <- lapply(ttdb_files, data.table::fread)

###############################################################################
# Combine
###############################################################################

ttdb <- data.table::rbindlist(
  ttdb_list,
  fill = TRUE
)

message(nrow(ttdb), " measurements loaded.")

###############################################################################
# Check required columns
###############################################################################

required_columns <- c(
  "Gene Name",
  "Half Life",
  "Cell Type"
)

missing_columns <- setdiff(
  required_columns,
  colnames(ttdb)
)

if(length(missing_columns) > 0){
  
  stop(
    paste(
      "Missing columns:",
      paste(missing_columns, collapse=", ")
    )
  )
  
}

###############################################################################
# Keep HEK293 only
###############################################################################

ttdb <- ttdb %>%
  
  dplyr::filter(
    `Cell Type` == "HEK293"
  )

###############################################################################
# Representative half-life
###############################################################################

ttdb_clean <- ttdb %>%
  
  dplyr::rename(
    
    gene = `Gene Name`,
    
    half_life = `Half Life`
    
  ) %>%
  
  dplyr::filter(
    
    !is.na(gene),
    
    !is.na(half_life)
    
  ) %>%
  
  dplyr::group_by(gene) %>%
  
  dplyr::summarise(
    
    half_life = mean(half_life),
    
    measurements = dplyr::n(),
    
    .groups = "drop"
    
  )

###############################################################################
# QC
###############################################################################

message("Representative genes: ", nrow(ttdb_clean))

print(summary(ttdb_clean$half_life))

###############################################################################
# Export
###############################################################################

write.csv(
  
  ttdb_clean,
  
  "results/tables/ttdb_clean.csv",
  
  row.names = FALSE
  
)

###############################################################################
# Histogram
###############################################################################

p <- ggplot2::ggplot(
  
  ttdb_clean,
  
  ggplot2::aes(half_life)
  
)+
  
  ggplot2::geom_histogram(
    
    bins = 60,
    
    fill = "darkorange",
    
    colour = "black"
    
  )+
  
  ggplot2::theme_minimal(base_size = 14)+
  
  ggplot2::labs(
    
    title = "Distribution of mRNA half-lives",
    
    x = "Half-life (hours)",
    
    y = "Genes"
    
  )

ggplot2::ggsave(
  
  "figures/png/Half_life_distribution.png",
  
  p,
  
  width = 8,
  
  height = 6,
  
  dpi = 600
  
)

message("✓ TTDB processing completed.")