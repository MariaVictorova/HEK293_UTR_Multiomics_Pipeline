###############################################################################
# 04_read_PaxDB.R
#
# Reads PaxDB protein abundance data
###############################################################################

message("--------------------------------------------------------")
message("Step 4: Reading PaxDB")
message("--------------------------------------------------------")

###############################################################################
# Locate PaxDB
###############################################################################

pax_file <- list.files(
  "data",
  pattern = "iBAQ.*HEK293.*txt$",
  full.names = TRUE
)

if(length(pax_file) == 0){
  
  stop("No PaxDB file found.")
  
}

pax_file <- pax_file[1]

message("PaxDB file detected:")
message(basename(pax_file))

###############################################################################
# Read file
###############################################################################

pax <- data.table::fread(
  pax_file
)

message(nrow(pax), " protein measurements loaded.")

###############################################################################
# Check columns
###############################################################################

required_columns <- c(
  "#gene_name",
  "abundance"
)

missing_columns <- setdiff(
  required_columns,
  colnames(pax)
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
# Representative abundance
###############################################################################

pax_clean <- pax %>%
  
  dplyr::rename(
    gene = `#gene_name`
  ) %>%
  
  dplyr::filter(
    
    !is.na(gene),
    
    !is.na(abundance)
    
  ) %>%
  
  dplyr::group_by(gene) %>%
  
  dplyr::summarise(
    
    abundance = mean(abundance),
    
    measurements = dplyr::n(),
    
    .groups = "drop"
    
  )

###############################################################################
# QC
###############################################################################

message("Representative proteins: ", nrow(pax_clean))

print(summary(pax_clean$abundance))

###############################################################################
# Export
###############################################################################

write.csv(
  pax_clean,
  "results/tables/pax_clean.csv",
  row.names = FALSE
)

###############################################################################
# Histogram
###############################################################################

p <- ggplot2::ggplot(
  pax_clean,
  ggplot2::aes(abundance)
) +
  ggplot2::geom_histogram(
    bins = 60,
    fill = "forestgreen",
    colour = "black"
  ) +
  ggplot2::theme_minimal(base_size = 14) +
  ggplot2::labs(
    title = "Distribution of protein abundance",
    x = "Protein abundance (ppm)",
    y = "Genes"
  )

ggplot2::ggsave(
  "figures/png/Protein_abundance_distribution.png",
  p,
  width = 8,
  height = 6,
  dpi = 600
)

message("✓ PaxDB processing completed.")