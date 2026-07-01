###############################################################################
# 11_export_data.R
#
# Export publication-ready datasets
###############################################################################

message("--------------------------------------------------------")
message("Step 11: Exporting data")
message("--------------------------------------------------------")

library(dplyr)
library(openxlsx)
library(readr)

###############################################################################
# Create output folder
###############################################################################

dir.create(
  "results/exported_data",
  recursive = TRUE,
  showWarnings = FALSE
)

###############################################################################
# Load data
###############################################################################

df_full <- readRDS(
  "results/tables/df_full_annotated.rds"
)

###############################################################################
# 1. Main Gene Multiomics Table
###############################################################################

gene_table <- df_full %>%
  
  dplyr::select(
    
    gene,
    
    mean_utr,
    
    min_utr,
    
    max_utr,
    
    transcript_count,
    
    half_life,
    
    abundance,
    
    translation_metric,
    
    protein_class
    
  ) %>%
  
  dplyr::rename(
    
    Gene = gene,
    
    `Mean 3'UTR length (nt)` = mean_utr,
    
    `Shortest 3'UTR (nt)` = min_utr,
    
    `Longest 3'UTR (nt)` = max_utr,
    
    `Transcript count` = transcript_count,
    
    `mRNA half-life (hours)` = half_life,
    
    `Protein abundance (ppm)` = abundance,
    
    `Translation metric` = translation_metric,
    
    `Protein class` = protein_class
    
  ) %>%
  
  dplyr::arrange(Gene)

openxlsx::write.xlsx(
  
  gene_table,
  
  "results/exported_data/Gene_Multiomics_Table.xlsx",
  
  overwrite = TRUE
  
)

write.csv(
  
  gene_table,
  
  "results/exported_data/Gene_Multiomics_Table.csv",
  
  row.names = FALSE
  
)

###############################################################################
# 2. Short UTR genes (≤64 nt)
###############################################################################

short64 <- df_full %>%
  
  dplyr::filter(
    
    mean_utr <= 64
    
  ) %>%
  
  dplyr::arrange(
    
    desc(abundance)
    
  )

openxlsx::write.xlsx(
  
  short64,
  
  "results/exported_data/Short_UTR_Genes_64nt.xlsx",
  
  overwrite = TRUE
  
)

###############################################################################
# 3. Top 100 shortest UTRs
###############################################################################

top100_short <- df_full %>%
  
  dplyr::arrange(
    
    mean_utr,
    
    desc(abundance)
    
  ) %>%
  
  dplyr::slice(
    
    1:100
    
  )

openxlsx::write.xlsx(
  
  top100_short,
  
  "results/exported_data/Top_100_Shortest_UTRs.xlsx",
  
  overwrite = TRUE
  
)

###############################################################################
# 4. Top 100 longest-lived mRNAs
###############################################################################

top100_half <- df_full %>%
  
  dplyr::arrange(
    
    desc(half_life)
    
  ) %>%
  
  dplyr::slice(
    
    1:100
    
  )

openxlsx::write.xlsx(
  
  top100_half,
  
  "results/exported_data/Top_100_Longest_Half_Lives.xlsx",
  
  overwrite = TRUE
  
)

###############################################################################
# 5. Export representative UTR table
###############################################################################

if(file.exists("results/tables/utr_gene.csv")){
  
  utr_gene <- readr::read_csv(
    
    "results/tables/utr_gene.csv",
    
    show_col_types = FALSE
    
  )
  
  openxlsx::write.xlsx(
    
    utr_gene,
    
    "results/exported_data/Representative_UTRs.xlsx",
    
    overwrite = TRUE
    
  )
  
}

###############################################################################
# Console summary
###############################################################################

message("")
message("--------------------------------------------")
message("Export completed successfully")
message("--------------------------------------------")

message("Genes exported: ", nrow(gene_table))

message("Genes with UTR ≤64 nt: ", nrow(short64))

message("Top shortest UTRs: ", nrow(top100_short))

message("Top longest half-lives: ", nrow(top100_half))

message("")
message("✓ Step 11 completed.")