###############################################################################
# 09_make_figures.R
#
# Generate all publication figures
###############################################################################

message("--------------------------------------------------------")
message("Step 9: Making figures")
message("--------------------------------------------------------")

###############################################################################
# Load plotting functions
###############################################################################

source("scripts/08_plot_functions.R")

###############################################################################
# Load annotated dataset
###############################################################################

df_full <- readRDS(
  "results/tables/df_full_annotated.rds"
)

###############################################################################
# Create output folders
###############################################################################

dir.create("figures/html",
           recursive = TRUE,
           showWarnings = FALSE)

dir.create("figures/png",
           recursive = TRUE,
           showWarnings = FALSE)

dir.create("figures/pdf",
           recursive = TRUE,
           showWarnings = FALSE)

###############################################################################
# Figure 1
# 3'UTR length vs mRNA half-life
# Colour = protein abundance
###############################################################################

message("Figure 1")

fig1 <- make_scatter(
  
  data = df_full,
  
  x = "log_utr",
  
  y = "log_half_life",
  
  colour = "log_abundance",
  
  title = "3'UTR length vs mRNA half-life",
  
  xlab = "log10 3'UTR length (nt)",
  
  ylab = "log10 mRNA half-life (hours)",
  
  highlight_gene = "RPL8"
  
)

htmlwidgets::saveWidget(
  
  fig1,
  
  "figures/html/Figure1_UTR_vs_half_life.html",
  
  selfcontained=TRUE
  
)

###############################################################################
# Figure 2
# mRNA half-life vs protein abundance
# Colour = UTR length
###############################################################################

message("Figure 2")

fig2 <- make_scatter(
  
  data=df_full,
  
  x="log_half_life",
  
  y="log_abundance",
  
  colour="utr_length",
  
  title="mRNA half-life vs protein abundance",
  
  xlab="log10 mRNA half-life (hours)",
  
  ylab="log10 protein abundance"
  
)

htmlwidgets::saveWidget(
  
  fig2,
  
  "figures/html/Figure2_half_life_vs_abundance.html",
  
  selfcontained=TRUE
  
)

###############################################################################
# Figure 3
# Translation metric vs abundance
###############################################################################

message("Figure 3")

fig3 <- make_scatter(
  
  data=df_full,
  
  x="log_translation_metric",
  
  y="log_abundance",
  
  colour="utr_length",
  
  title="Translation efficiency proxy vs protein abundance",
  
  xlab="log10 (abundance / half-life)",
  
  ylab="log10 protein abundance"
  
)

htmlwidgets::saveWidget(
  
  fig3,
  
  "figures/html/Figure3_translation_vs_abundance.html",
  
  selfcontained=TRUE
  
)

###############################################################################
# Figure 4
# PCA
###############################################################################

message("Figure 4")

fig4 <- make_pca(df_full)

htmlwidgets::saveWidget(
  
  fig4,
  
  "figures/html/Figure4_PCA.html",
  
  selfcontained=TRUE
  
)

###############################################################################
# Figure 5
# UMAP
###############################################################################

message("Figure 5")

fig5 <- make_umap(df_full)

htmlwidgets::saveWidget(
  
  fig5,
  
  "figures/html/Figure5_UMAP.html",
  
  selfcontained=TRUE
  
)

###############################################################################
# Figure 6
# Violin plot
###############################################################################

message("Figure 6")

fig6 <- make_violin(df_full)

ggsave(
  
  filename="figures/png/Figure6_Violin.png",
  
  plot=fig6,
  
  width=10,
  
  height=7,
  
  dpi=600
  
)

ggsave(
  
  filename="figures/pdf/Figure6_Violin.pdf",
  
  plot=fig6,
  
  width=10,
  
  height=7
  
)

###############################################################################
# Finished
###############################################################################

message("")
message("========================================")
message("All figures generated successfully.")
message("========================================")