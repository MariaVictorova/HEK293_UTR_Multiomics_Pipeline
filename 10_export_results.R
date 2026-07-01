###############################################################################
# Gene multiomics table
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
    
    `Gene` = gene,
    
    `Mean 3'UTR length (nt)` = mean_utr,
    
    `Shortest 3'UTR (nt)` = min_utr,
    
    `Longest 3'UTR (nt)` = max_utr,
    
    `Number of transcripts` = transcript_count,
    
    `mRNA half-life (hours)` = half_life,
    
    `Protein abundance` = abundance,
    
    `Translation index` = translation_metric,
    
    `Protein class` = protein_class
    
  ) %>%
  
  dplyr::arrange(
    
    `Gene`
    
  )

openxlsx::write.xlsx(
  
  gene_table,
  
  "results/tables/Gene_Multiomics_Table.xlsx",
  
  overwrite = TRUE
  
)

write.csv(
  
  gene_table,
  
  "results/tables/Gene_Multiomics_Table.csv",
  
  row.names = FALSE
  
)

message("Gene multiomics table exported.")