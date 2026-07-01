###############################################################################
# 08_plot_functions.R
#
# Reusable plotting functions
###############################################################################

message("--------------------------------------------------------")
message("Loading plotting functions")
message("--------------------------------------------------------")

library(ggplot2)
library(plotly)
library(viridis)
select <- dplyr::select
filter <- dplyr::filter
rename <- dplyr::rename
mutate <- dplyr::mutate
arrange <- dplyr::arrange
group_by <- dplyr::group_by
summarise <- dplyr::summarise
left_join <- dplyr::left_join

###############################################################################
# Common theme
###############################################################################

theme_publication <- function(){
  
  theme_minimal(base_size = 16)+
    
    theme(
      
      panel.grid.minor = element_blank(),
      
      plot.title = element_text(face="bold"),
      
      axis.title = element_text(face="bold"),
      
      legend.title = element_text(face="bold")
      
    )
  
}

###############################################################################
# Scatter plot
###############################################################################

make_scatter <- function(
    
  data,
  
  x,
  
  y,
  
  colour,
  
  title,
  
  xlab,
  
  ylab,
  
  highlight_gene = NULL
  
){
  
  library(ggrepel)
  
  p <- ggplot(
    
    data,
    
    aes(
      
      x = .data[[x]],
      
      y = .data[[y]],
      
      colour = .data[[colour]],
      
      text = paste0(
        
        "Gene: ", gene,
        
        "<br>UTR: ", utr_length, " nt",
        
        "<br>Half-life: ", round(half_life,2), " h",
        
        "<br>Protein abundance: ", round(abundance,2)
        
      )
      
    )
    
  ) +
    
    geom_point(
      alpha = 0.75,
      size = 2
    ) +
    
    scale_colour_viridis_c(option = "turbo") +
    
    theme_publication() +
    
    labs(
      
      title = title,
      
      x = xlab,
      
      y = ylab,
      
      colour = "Colour scale"
      
    )
  
  ###############################################################
  # Highlight selected gene(s)
  ###############################################################
  
  if(!is.null(highlight_gene)){
    
    highlight_df <- data %>%
      dplyr::filter(gene %in% highlight_gene)
    
    p <- p +
      
      geom_point(
        
        data = highlight_df,
        
        aes(
          
          x = .data[[x]],
          
          y = .data[[y]]
          
        ),
        
        inherit.aes = FALSE,
        
        size = 5,
        
        shape = 21,
        
        fill = NA,          # transparent fill
        
        colour = "black",
        
        stroke = 0.35       # about one-quarter of the previous thickness
        
      ) +
      
      ggrepel::geom_label_repel(
        
        data = highlight_df,
        
        aes(
          
          x = .data[[x]],
          
          y = .data[[y]],
          
          label = gene
          
        ),
        
        inherit.aes = FALSE,
        
        size = 2,
        
        fontface = "bold",
        
        fill = "transparent",
        
        colour = "black",
        
        box.padding = 0.2,
        
        point.padding = 0.1,
        
        segment.size = 0.8,
        
        arrow = arrow(
          
          length = unit(0.02, "npc"),
          
          type = "closed"
          
        )
        
      )
    
  }
  
  ggplotly(
    p,
    tooltip = "text"
  )
  
  
}

###############################################################################
# PCA
###############################################################################

make_pca <- function(
    
  data
  
){
  
  x <- data |>
    
    dplyr::select(
      
      log_utr,
      
      log_half_life,
      
      log_abundance,
      
      log_translation_metric
      
    )
  
  pca <- prcomp(
    
    x,
    
    scale.=TRUE
    
  )
  
  out <- cbind(
    
    as.data.frame(pca$x),
    
    data
    
  )
  
  p <- ggplot(
    
    out,
    
    aes(
      
      PC1,
      
      PC2,
      
      colour=protein_class,
      
      text=gene
      
    )
    
  )+
    
    geom_point(
      
      alpha=.8,
      
      size=2
      
    )+
    
    theme_publication()
  
  ggplotly(
    
    p,
    
    tooltip="text"
    
  )
  
}

###############################################################################
# UMAP
###############################################################################

make_umap <- function(
    
  data
  
){
  
  x <- data |>
    
    dplyr::select(
      
      log_utr,
      
      log_half_life,
      
      log_abundance,
      
      log_translation_metric
      
    )
  
  um <- uwot::umap(
    
    x
    
  )
  
  out <- cbind(
    
    as.data.frame(um),
    
    data
    
  )
  
  names(out)[1:2] <- c(
    
    "UMAP1",
    
    "UMAP2"
    
  )
  
  p <- ggplot(
    
    out,
    
    aes(
      
      UMAP1,
      
      UMAP2,
      
      colour=protein_class,
      
      text=gene
      
    )
    
  )+
    
    geom_point(
      
      alpha=.8,
      
      size=2
      
    )+
    
    theme_publication()
  
  ggplotly(
    
    p,
    
    tooltip="text"
    
  )
  
}

###############################################################################
# Violin plot
###############################################################################

make_violin <- function(data){
  
  library(dplyr)
  
  ##########################################################################
  # Calculate statistics for ordering and labels
  ##########################################################################
  
  class_stats <- data %>%
    group_by(protein_class) %>%
    summarise(
      n = n(),
      median_utr = median(utr_length, na.rm = TRUE),
      q1 = quantile(utr_length, 0.25, na.rm = TRUE),
      q3 = quantile(utr_length, 0.75, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    arrange(median_utr)
  
  ##########################################################################
  # Add sample size labels
  ##########################################################################
  
  data <- data %>%
    left_join(
      class_stats %>%
        select(protein_class, n),
      by = "protein_class"
    ) %>%
    mutate(
      protein_class_label = paste0(
        protein_class,
        " (n=",
        n,
        ")"
      ),
      protein_class_label = factor(
        protein_class_label,
        levels = paste0(
          class_stats$protein_class,
          " (n=",
          class_stats$n,
          ")"
        )
      )
    )
  
  ##########################################################################
  # Plot
  ##########################################################################
  
  ggplot(
    data,
    aes(
      x = utr_length,
      y = protein_class_label,
      fill = protein_class
    )
  ) +
    
    geom_violin(
      trim = FALSE,
      alpha = 0.7,
      colour = "grey30",
      linewidth = 0.3
    ) +
    
    geom_boxplot(
      width = 0.12,
      outlier.size = 0.4,
      colour = "black",
      alpha = 0.9
    ) +
    
    ########################################################################
  # Median point
  ########################################################################
  
  stat_summary(
    fun = median,
    geom = "point",
    shape = 21,
    size = 2.6,
    fill = "white",
    colour = "black",
    stroke = 0.7
  ) +
    
    ########################################################################
  # IQR
  ########################################################################
  
  stat_summary(
    fun.data = function(x){
      
      data.frame(
        
        y = 1,
        
        ymin = quantile(x,0.25),
        
        ymax = quantile(x,0.75)
        
      )
      
    },
    
    geom = "errorbar",
    
    width = 0,
    
    linewidth = 1.2,
    
    colour = "black"
    
  ) +
    
    ########################################################################
  # Log scale
  ########################################################################
  
  scale_x_log10(
    
    breaks = c(
      10,
      30,
      100,
      300,
      1000,
      3000,
      10000
    ),
    
    labels = c(
      "10",
      "30",
      "100",
      "300",
      "1k",
      "3k",
      "10k"
    )
    
  ) +
    
    labs(
      
      x = "3'UTR length (nt, log10 scale)",
      
      y = "Protein class"
      
    ) +
    
    theme_publication() +
    
    theme(
      
      legend.position = "none",
      
      axis.text.y = element_text(face = "bold"),
      
      plot.title = element_text(face = "bold")
      
    )
  
}

message("✓ Plot functions loaded.")