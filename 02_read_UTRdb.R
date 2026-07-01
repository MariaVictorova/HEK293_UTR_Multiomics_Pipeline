###############################################################################
# 02_read_UTRdb.R
#
# Reads official UTRdb download
# Automatically removes metadata
# Creates representative 3'UTR length per gene
###############################################################################

message("--------------------------------------------------------")
message("Step 2: Reading UTRdb")
message("--------------------------------------------------------")

###############################################################################
# Locate UTRdb file
###############################################################################

utr_file <- list.files(
  "data",
  pattern = "utrs\\.gz$|utrs\\.fa$|\\.fa$",
  full.names = TRUE
)

if(length(utr_file) == 0){
  
  stop("No UTRdb file found in data folder.")
  
}

utr_file <- utr_file[1]

message("UTRdb file detected:")
message(basename(utr_file))

###############################################################################
# Read file
###############################################################################

if(grepl("\\.gz$", utr_file)){
  
  con <- gzfile(utr_file, "rt")
  
}else{
  
  con <- file(utr_file, "rt")
  
}

lines <- readLines(con)

close(con)

###############################################################################
# Remove metadata
###############################################################################

lines <- lines[
  !startsWith(lines, "#")
]

###############################################################################
# Fix headers
###############################################################################

lines <- sub("^>\\|", ">", lines)

###############################################################################
# Temporary FASTA
###############################################################################

temp_fasta <- tempfile(fileext = ".fa")

writeLines(
  lines,
  temp_fasta
)

###############################################################################
# Read FASTA
###############################################################################

utr <- Biostrings::readDNAStringSet(
  temp_fasta
)

unlink(temp_fasta)

message(length(utr), " UTR records loaded.")

###############################################################################
# Extract information
###############################################################################

headers <- names(utr)

parts <- stringr::str_split_fixed(
  headers,
  "\\|",
  5
)

utr_df <- data.frame(
  
  utr_type = parts[,1],
  
  transcript = parts[,2],
  
  gene = parts[,3],
  
  coordinates = parts[,4],
  
  utr_length = Biostrings::width(utr),
  
  stringsAsFactors = FALSE
  
)

###############################################################################
# Keep only 3'UTRs
###############################################################################

utr_df <- dplyr::filter(
  
  utr_df,
  
  utr_type == "three_prime_utr"
  
)

message(nrow(utr_df), " three-prime UTRs retained.")

###############################################################################
# Representative UTR per gene
###############################################################################

utr_gene <- utr_df %>%
  
  dplyr::group_by(gene) %>%
  
  dplyr::summarise(
    
    utr_length = median(utr_length),
    
    mean_utr = mean(utr_length),
    
    min_utr = min(utr_length),
    
    max_utr = max(utr_length),
    
    transcript_count = dplyr::n(),
    
    .groups = "drop"
    
  )

###############################################################################
# QC
###############################################################################

message("Representative genes: ", nrow(utr_gene))

print(summary(utr_gene$utr_length))

###############################################################################
# Save
###############################################################################

write.csv(
  
  utr_gene,
  
  "results/tables/utr_gene.csv",
  
  row.names = FALSE
  
)

###############################################################################
# Histogram
###############################################################################

p <- ggplot2::ggplot(
  
  utr_gene,
  
  ggplot2::aes(utr_length)
  
)+
  
  ggplot2::geom_histogram(
    
    bins = 60,
    
    fill = "steelblue",
    
    colour = "black"
    
  )+
  
  ggplot2::theme_minimal(base_size = 14)+
  
  ggplot2::labs(
    
    title = "Distribution of representative 3'UTR lengths",
    
    x = "Median 3'UTR length (nt)",
    
    y = "Genes"
    
  )

ggplot2::ggsave(
  
  "figures/png/UTR_length_distribution.png",
  
  p,
  
  width = 8,
  
  height = 6,
  
  dpi = 600
  
)

message("✓ UTRdb processing completed.")