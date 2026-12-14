
library(glmmTMB)
library(plotly)
library(dplyr)
pred_grid <- expand.grid(
  pca1 = seq(min(data$pca1, na.rm = TRUE),
             max(data$pca1, na.rm = TRUE), length.out = 100),
  pca2 = seq(min(data$pca2, na.rm = TRUE),
             max(data$pca2, na.rm = TRUE), length.out = 100),
  Comps = levels(data$Comps),
  Block_unique = NA,
  population = NA
)

pred_grid$Comps <- factor(pred_grid$Comps, levels = levels(data$Comps))

pred_grid$seeds_pred <- predict(
  lm2,
  newdata = pred_grid,
  type = "response",
  re.form = NA,
  allow.new.levels = TRUE
)

p <- plot_ly()

for (comp in levels(data$Comps)) {
  
  temp <- filter(pred_grid, Comps == comp)
  
  z <- matrix(temp$seeds_pred, nrow = 100, ncol = 100)
  
  p <- p %>% add_surface(
    x = sort(unique(temp$pca1)),
    y = sort(unique(temp$pca2)),
    z = z,
    name = comp,
    opacity = 0.65,
    showscale = FALSE
  )
}

p %>% layout(
  scene = list(
    xaxis = list(title = "PCA1"), yaxis = list(title = "PCA2"), zaxis = list(title = "Predicted seed count"))
)

Comps.colors <- c(n = "#e78c51", y = "#349481")

p <- plot_ly()

# Treatment surfaces
for (comp in levels(data$Comps)) {
  
  temp <- filter(pred_grid, Comps == comp)
  
  z <- t(matrix(temp$seeds_pred, nrow = 100, ncol = 100))
  
  p <- p %>% add_surface(
    x = sort(unique(temp$pca1)),
    y = sort(unique(temp$pca2)),
    z = z,
    name = comp,
    
    colorscale = list(
      list(0, Comps.colors[comp]),
      list(1, Comps.colors[comp])
    ),
    
    opacity = 0.55,
    showscale = FALSE,
    showlegend = FALSE,
    
    hovertemplate = paste0(
      "PCA1: %{x:.2f}<br>",
      "PCA2: %{y:.2f}<br>",
      "Seeds: %{z:.2f}<extra></extra>"
    )
  )
}

# Persistence threshold: z = 1
grid_x <- seq(min(data$pca1, na.rm = TRUE),
              max(data$pca1, na.rm = TRUE), length.out = 15)

grid_y <- seq(min(data$pca2, na.rm = TRUE),
              max(data$pca2, na.rm = TRUE), length.out = 15)

# Dotted grid lines along PCA1
for (yy in grid_y) {
  
  p <- p %>% add_trace(
    type = "scatter3d",
    mode = "lines",
    x = grid_x,
    y = rep(yy, length(grid_x)),
    z = rep(1, length(grid_x)),
    
    line = list(
      color = "black",
      width = 2,
      dash = "dot"
    ),
    
    showlegend = FALSE,
    hoverinfo = "skip"
  )
}

# Dotted grid lines along PCA2
for (xx in grid_x) {
  
  p <- p %>% add_trace(
    type = "scatter3d",
    mode = "lines",
    x = rep(xx, length(grid_y)),
    y = grid_y,
    z = rep(1, length(grid_y)),
    
    line = list(
      color = "black",
      width = 2,
      dash = "dot"
    ),
    
    showlegend = FALSE,
    hoverinfo = "skip"
  )
}

# Reference line
z_line = 14
p <- p %>% add_trace(
  type = "scatter3d",
  mode = "lines",
  
  x = rep(0.4659, length(z_line)),
  y = rep(0.5517, length(z_line)),
  z = z_line,
  
  line = list(
    color = "black",
    width = 5,
    dash = "longdash"
  ),
  
  showlegend = FALSE,
  hoverinfo = "skip"
)

# Layout
p <- plotly::layout(
  p,
  
  paper_bgcolor = "white",
  plot_bgcolor = "white",
  showlegend = FALSE,
  
  font = list(
    family = "Arial",
    color = "black",
    size = 12
  ),
  
  scene = list(
    
    bgcolor = "white",
    
    xaxis = list(
      title = list(text = "PCA axis 1", font = list(size = 14)),
      showbackground = FALSE,
      showgrid = FALSE,
      zeroline = FALSE,
      showline = TRUE,
      linecolor = "black",
      linewidth = 2,
      ticks = "outside",
      tickcolor = "black",
      tickfont = list(size = 11),
      showspikes = FALSE
    ),
    
    yaxis = list(
      title = list(text = "PCA axis 2", font = list(size = 14)),
      showbackground = FALSE,
      showgrid = FALSE,
      zeroline = FALSE,
      showline = TRUE,
      linecolor = "black",
      linewidth = 2,
      ticks = "outside",
      tickcolor = "black",
      tickfont = list(size = 11),
      showspikes = FALSE
    ),
    
    zaxis = list(
      title = list(
        text = "Per capita pop. growth (λ)",
        font = list(size = 14)
      ),
      rangemode = "tozero",
      showbackground = FALSE,
      showgrid = FALSE,
      zeroline = FALSE,
      showline = TRUE,
      linecolor = "black",
      linewidth = 2,
      ticks = "outside",
      tickcolor = "black",
      tickfont = list(size = 11),
      showspikes = FALSE
    ),
    
    camera = list(
      eye = list(x = 1.6, y = 1.6, z = 1.1)
    ),
    
    aspectmode = "manual",
    aspectratio = list(
      x = 1.2,
      y = 1.2,
      z = 0.85
    )
  )
)

p

# SVG export
plotly::save_image(
  p,
  file = here("figures", "3D_surface.svg"),
  width = 1200,
  height = 1040,
  scale = 1
)

# PDF export
plotly::save_image(
  p,
  file = here("figures", "3D_surface.pdf"),
  width = 1200,
  height = 1040,
  scale = 1
)
