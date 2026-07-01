###############################################################################
# 05_merge_data.R
#
# Merge UTRdb, TTDB and PaxDB
# Create the master analysis dataset
###############################################################################

message("--------------------------------------------------------")
message("Step 5: Merging datasets")
message("--------------------------------------------------------")

###############################################################################
# Read processed tables
###############################################################################

utr_gene <- read.csv(
  "results/tables/utr_gene.csv",
  stringsAsFactors = FALSE
)

ttdb_clean <- read.csv(
  "results/tables/ttdb_clean.csv",
  stringsAsFactors = FALSE
)

pax_clean <- read.csv(
  "results/tables/pax_clean.csv",
  stringsAsFactors = FALSE
)

###############################################################################
# QC before merging
###############################################################################

message("Genes in UTRdb : ", nrow(utr_gene))
message("Genes in TTDB  : ", nrow(ttdb_clean))
message("Genes in PaxDB : ", nrow(pax_clean))

###############################################################################
# Merge
###############################################################################

df_full <- utr_gene %>%
  
  dplyr::inner_join(
    ttdb_clean,
    by = "gene"
  ) %>%
  
  dplyr::inner_join(
    pax_clean,
    by = "gene"
  )

###############################################################################
# Derived variables
###############################################################################

df_full <- df_full %>%
  
  dplyr::mutate(
    
    log_utr = log10(utr_length),
    
    log_half_life = log10(half_life),
    
    log_abundance = log10(abundance),
    
    translation_metric = abundance / half_life,
    
    log_translation_metric = log10(translation_metric),
    
    translation_index = log_abundance - log_half_life,
    
    short_utr_64 = utr_length <= 64,
    
    short_utr_100 = utr_length <= 100,
    
    short_utr_250 = utr_length <= 250
    
  )

###############################################################################
# QC
###############################################################################

message("------------------------------------------")

message("Merged genes : ", nrow(df_full))

message("------------------------------------------")

print(summary(df_full))

###############################################################################
# Save CSV
###############################################################################

write.csv(
  
  df_full,
  
  "results/tables/df_full.csv",
  
  row.names = FALSE
  
)

###############################################################################
# Save Excel
###############################################################################

openxlsx::write.xlsx(
  
  df_full,
  
  "results/tables/df_full.xlsx",
  
  overwrite = TRUE
  
)

###############################################################################
# Save R object
###############################################################################

saveRDS(
  
  df_full,
  
  "results/tables/df_full.rds"
  
)

message("Master dataset exported.")

message("✓ Merge completed.")