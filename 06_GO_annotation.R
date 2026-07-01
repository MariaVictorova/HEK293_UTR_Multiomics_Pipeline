###############################################################################
# 06_GO_annotation.R
#
# Gene Ontology annotation
# Assign one primary protein class to each gene
###############################################################################

message("--------------------------------------------------------")
message("Step 6: GO annotation")
message("--------------------------------------------------------")

###############################################################################
# Load master dataset
###############################################################################

df_full <- readRDS(
  "results/tables/df_full.rds"
)

###############################################################################
# Retrieve GO annotations
###############################################################################

go_map <- AnnotationDbi::select(
  
  org.Hs.eg.db,
  
  keys = unique(df_full$gene),
  
  keytype = "SYMBOL",
  
  columns = c(
    "SYMBOL",
    "GO",
    "ONTOLOGY",
    "EVIDENCE"
  )
  
)

message(nrow(go_map), " GO annotations retrieved.")

###############################################################################
# Retrieve GO term names
###############################################################################

go_map$TERM <- AnnotationDbi::mapIds(
  
  GO.db,
  
  keys = go_map$GO,
  
  keytype = "GOID",
  
  column = "TERM",
  
  multiVals = "first"
  
)

###############################################################################
# Clean GO terms
###############################################################################

go_map$TERM <- tolower(go_map$TERM)

go_map$protein_class <- "Other"

###############################################################################
# Assign biological classes
###############################################################################

go_map$protein_class[
  grepl("ribosome|structural constituent of ribosome",
        go_map$TERM)
] <- "Ribosomal"

go_map$protein_class[
  grepl("translation|translation initiation|translation elongation|trna",
        go_map$TERM)
] <- "Translation"

go_map$protein_class[
  grepl("rna splicing|rna binding|mrna|rrna|spliceosome",
        go_map$TERM)
] <- "RNA processing"

go_map$protein_class[
  grepl("transcription|rna polymerase|transcription factor",
        go_map$TERM)
] <- "Transcription"

go_map$protein_class[
  grepl("kinase|phosphatase|gtpase|signal transduction",
        go_map$TERM)
] <- "Signaling"

go_map$protein_class[
  grepl("protein folding|heat shock|chaperone",
        go_map$TERM)
] <- "Chaperone"

go_map$protein_class[
  grepl("cytoskeleton|actin|microtubule|tubulin|myosin",
        go_map$TERM)
] <- "Cytoskeleton"

go_map$protein_class[
  grepl("nuclear pore|import|export",
        go_map$TERM)
] <- "Nuclear transport"

go_map$protein_class[
  grepl("membrane|transporter|receptor|channel",
        go_map$TERM)
] <- "Membrane"

go_map$protein_class[
  grepl("metabolic process|metabolism",
        go_map$TERM)
] <- "Metabolic"

go_map$protein_class[
  grepl("immune|interferon|complement|antigen",
        go_map$TERM)
] <- "Immune"

###############################################################################
# Priority ranking
###############################################################################

priority <- c(
  
  "Ribosomal",
  
  "Translation",
  
  "RNA processing",
  
  "Transcription",
  
  "Signaling",
  
  "Chaperone",
  
  "Cytoskeleton",
  
  "Nuclear transport",
  
  "Membrane",
  
  "Metabolic",
  
  "Immune",
  
  "Other"
  
)

go_map$protein_class <- factor(
  go_map$protein_class,
  levels = priority
)

###############################################################################
# Sort by priority
###############################################################################

go_map <- go_map %>%
  dplyr::arrange(
    SYMBOL,
    protein_class
  )

###############################################################################
# One protein class per gene
###############################################################################

protein_class <- go_map %>%
  
  dplyr::group_by(SYMBOL) %>%
  
  dplyr::summarise(
    
    protein_class = as.character(protein_class[1]),
    
    n_GO_terms = dplyr::n(),
    
    .groups = "drop"
    
  ) %>%
  
  dplyr::rename(
    gene = SYMBOL
  )

###############################################################################
# Merge with master dataset
###############################################################################

df_full <- df_full %>%
  
  dplyr::left_join(
    protein_class,
    by = "gene"
  )

df_full$protein_class[
  is.na(df_full$protein_class)
] <- "Other"

###############################################################################
# Export annotated dataset
###############################################################################

write.csv(
  
  df_full,
  
  "results/tables/df_full_annotated.csv",
  
  row.names = FALSE
  
)

saveRDS(
  
  df_full,
  
  "results/tables/df_full_annotated.rds"
  
)

openxlsx::write.xlsx(
  
  df_full,
  
  "results/tables/df_full_annotated.xlsx",
  
  overwrite = TRUE
  
)

###############################################################################
# Export complete GO annotation
###############################################################################

write.csv(
  
  go_map,
  
  "results/tables/full_GO_annotation.csv",
  
  row.names = FALSE
  
)

###############################################################################
# Export protein class counts
###############################################################################

class_summary <- as.data.frame(
  table(df_full$protein_class)
)

colnames(class_summary) <- c(
  "Protein_class",
  "Genes"
)

write.csv(
  
  class_summary,
  
  "results/tables/protein_class_summary.csv",
  
  row.names = FALSE
  
)

###############################################################################
# Console summary
###############################################################################

message("")

message("Protein class summary")

print(class_summary)

message("")

message("Genes successfully annotated: ",
        sum(!is.na(df_full$protein_class)),
        " / ",
        nrow(df_full))

message("")

message("✓ GO annotation completed.")