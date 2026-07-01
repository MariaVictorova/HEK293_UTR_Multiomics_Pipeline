###############################################################################
# 07_statistics.R
#
# Statistical analyses
###############################################################################

message("--------------------------------------------------------")
message("Step 7: Statistical analyses")
message("--------------------------------------------------------")

###############################################################################
# Load annotated dataset
###############################################################################

df_full <- readRDS(
  "results/tables/df_full_annotated.rds"
)

###############################################################################
# Helper function
###############################################################################

save_test <- function(test, filename){
  
  out <- data.frame(
    
    statistic = unname(test$statistic),
    
    p_value = test$p.value
    
  )
  
  write.csv(
    out,
    filename,
    row.names = FALSE
  )
  
}

###############################################################################
# Spearman correlations
###############################################################################

message("Running Spearman correlations...")

corr_list <- list(
  
  UTR_vs_half_life =
    cor.test(
      df_full$log_utr,
      df_full$log_half_life,
      method = "spearman"
    ),
  
  UTR_vs_abundance =
    cor.test(
      df_full$log_utr,
      df_full$log_abundance,
      method = "spearman"
    ),
  
  Half_life_vs_abundance =
    cor.test(
      df_full$log_half_life,
      df_full$log_abundance,
      method = "spearman"
    ),
  
  Translation_vs_abundance =
    cor.test(
      df_full$log_translation_metric,
      df_full$log_abundance,
      method = "spearman"
    )
  
)

corr_summary <- data.frame(
  
  Comparison = character(),
  
  Rho = numeric(),
  
  P_value = numeric()
  
)

for(i in names(corr_list)){
  
  corr_summary <- rbind(
    
    corr_summary,
    
    data.frame(
      
      Comparison = i,
      
      Rho = unname(corr_list[[i]]$estimate),
      
      P_value = corr_list[[i]]$p.value
      
    )
    
  )
  
}

write.csv(
  
  corr_summary,
  
  "results/statistics/correlation_results.csv",
  
  row.names = FALSE
  
)

###############################################################################
# Linear regression
###############################################################################

message("Running linear regression...")

lm_half <- lm(
  log_half_life ~ log_utr,
  data = df_full
)

lm_abundance <- lm(
  log_abundance ~ log_utr,
  data = df_full
)

lm_translation <- lm(
  log_translation_metric ~ log_utr,
  data = df_full
)

regression_summary <- data.frame(
  
  Model = c(
    
    "Half-life",
    
    "Abundance",
    
    "Translation"
    
  ),
  
  R2 = c(
    
    summary(lm_half)$r.squared,
    
    summary(lm_abundance)$r.squared,
    
    summary(lm_translation)$r.squared
    
  ),
  
  P_value = c(
    
    coef(summary(lm_half))[2,4],
    
    coef(summary(lm_abundance))[2,4],
    
    coef(summary(lm_translation))[2,4]
    
  )
  
)

write.csv(
  
  regression_summary,
  
  "results/statistics/regression_results.csv",
  
  row.names = FALSE
  
)

###############################################################################
# Wilcoxon tests
###############################################################################

message("Running Wilcoxon tests...")

thresholds <- c(
  "short_utr_64",
  "short_utr_100",
  "short_utr_250"
)

wilcox_summary <- data.frame()

for(th in thresholds){
  
  group <- df_full[[th]]
  
  ############################################################
  # Protein abundance
  ############################################################
  
  w1 <- wilcox.test(
    
    df_full$abundance[group],
    
    df_full$abundance[!group]
    
  )
  
  ############################################################
  # Half-life
  ############################################################
  
  w2 <- wilcox.test(
    
    df_full$half_life[group],
    
    df_full$half_life[!group]
    
  )
  
  ############################################################
  # Translation metric
  ############################################################
  
  w3 <- wilcox.test(
    
    df_full$translation_metric[group],
    
    df_full$translation_metric[!group]
    
  )
  
  wilcox_summary <- rbind(
    
    wilcox_summary,
    
    data.frame(
      
      Threshold = rep(th,3),
      
      Variable = c(
        "Abundance",
        "Half-life",
        "Translation"
      ),
      
      W = c(
        
        unname(w1$statistic),
        
        unname(w2$statistic),
        
        unname(w3$statistic)
        
      ),
      
      P_value = c(
        
        w1$p.value,
        
        w2$p.value,
        
        w3$p.value
        
      )
      
    )
    
  )
  
}

write.csv(
  
  wilcox_summary,
  
  "results/statistics/wilcoxon_results.csv",
  
  row.names = FALSE
  
)

###############################################################################
# Kruskal-Wallis
###############################################################################

message("Running Kruskal-Wallis test...")

kw <- kruskal.test(
  
  utr_length ~ protein_class,
  
  data = df_full
  
)

save_test(
  
  kw,
  
  "results/statistics/kruskal_results.csv"
  
)

###############################################################################
# Pairwise Wilcoxon
###############################################################################

message("Running pairwise comparisons...")

pw <- pairwise.wilcox.test(
  
  df_full$utr_length,
  
  df_full$protein_class,
  
  p.adjust.method = "BH"
  
)

pw_df <- as.data.frame(as.table(pw$p.value))

colnames(pw_df) <- c(
  
  "Group1",
  
  "Group2",
  
  "Adjusted_P"
  
)

write.csv(
  
  pw_df,
  
  "results/statistics/pairwise_wilcoxon.csv",
  
  row.names = FALSE
  
)

###############################################################################
# Summary statistics by protein class
###############################################################################

summary_table <- df_full %>%
  
  dplyr::group_by(protein_class) %>%
  
  dplyr::summarise(
    
    Genes = dplyr::n(),
    
    Median_UTR = median(utr_length),
    
    Median_half_life = median(half_life),
    
    Median_abundance = median(abundance),
    
    Median_translation = median(translation_metric),
    
    .groups = "drop"
    
  )

write.csv(
  
  summary_table,
  
  "results/statistics/summary_statistics.csv",
  
  row.names = FALSE
  
)

###############################################################################
# Console report
###############################################################################

message("")
message("===============================================")
message("Summary")
message("===============================================")

print(corr_summary)

message("")
print(regression_summary)

message("")
print(summary_table)

message("")
message("Kruskal-Wallis p = ",
        signif(kw$p.value,3))

message("")
message("✓ Statistical analyses completed.")