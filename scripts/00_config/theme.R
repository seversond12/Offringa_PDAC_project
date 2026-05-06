# Standardized ggplot2 theme for Offringa PDAC project
# This ensures consistent plot styling across all visualizations

library(ggplot2)
library(cowplot)

# Set default theme for all plots
theme_set(theme_cowplot() +
              theme(
                  plot.title = element_text(
                      hjust = 0.5,       # center
                      face = "bold",     # bold
                      size = 16          # bigger font
                  ),
                  axis.title = element_text(size = 14),   # bigger axis labels
                  axis.text  = element_text(size = 12),   # bigger tick labels
                  legend.text = element_text(size = 10),  # reasonable legend text
                  legend.title = element_text(size = 12)  # reasonable legend title
              )
)

# Additional theme modifications for specific plot types
theme_angled_x_axis <- theme(axis.text.x = element_text(angle = 45, hjust = 1))
theme_vertical_x_axis <- theme(axis.text.x = element_text(angle = 90, hjust = 0.5, vjust = 0.5))
theme_small_legend <- theme(legend.text = element_text(size = 6))
theme_bottom_legend <- theme(legend.position = "bottom")

# Function to apply common plot formatting
format_plot <- function(p, title = NULL, xlab = NULL, ylab = NULL) {
  if (!is.null(title)) p <- p + ggtitle(title)
  if (!is.null(xlab)) p <- p + xlab(xlab)
  if (!is.null(ylab)) p <- p + ylab(ylab)
  return(p)
}