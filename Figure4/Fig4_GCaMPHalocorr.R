library(ggplot2)
library(dplyr)
library(plotrix)
library(zoo)
library(stringr)
library(tidyr)
library(purrr)
library(viridisLite)


dat=read.csv("~/Documents/GS_Halo/2508_2phalo/JF585_CA3CA1/250815_JF585/LT585L/images/fordff/slice2roi2d/5pulserect_2/slice2_roi2d_boutondffs_5pulse_iterate0to75_trace.csv")
cor_results=dat %>%
  group_by(curr_ring_dil) %>%
  summarise(
    cor_test = list(cor.test(wholemaskgreen, wholemaskred, method = "pearson")),
    .groups = "drop"
  ) %>%
  mutate(
    r = sapply(cor_test, function(x) x$estimate),
    p = sapply(cor_test, function(x) x$p.value)
  ) %>%
  select(curr_ring_dil, r, p)


####

cor_results <- cor_results %>%
  mutate(neglogp = -log10(p))

# Shift 
shift_amount <- 5
cor_results <- cor_results %>%
  mutate(curr_ring_dil_shifted = curr_ring_dil + shift_amount)


# Compute inner/outer radii

ring_edges <- cor_results %>%
  arrange(curr_ring_dil_shifted) %>%
  mutate(
    r_in  = lag(curr_ring_dil_shifted, default = 0),
    r_out = curr_ring_dil_shifted,
    ring_id = row_number()
  )

# Function to build quarter-circle annulus polygons

make_ring_quarter <- function(r_in, r_out, value, ring_id, steps = 200) {
  theta <- seq(0, pi/2, length.out = steps)  # top-right quarter
  data.frame(
    x = c(r_in*cos(theta), rev(r_out*cos(theta))),
    y = c(r_in*sin(theta), rev(r_out*sin(theta))),
    neglogp = value,
    ring_id = ring_id
  )
}


# 5) Build polygons
rings_poly <- pmap_dfr(
  list(ring_edges$r_in, ring_edges$r_out, ring_edges$neglogp, ring_edges$ring_id),
  make_ring_quarter
)


# 6) Plot quarter-circle bullseye
ggplot(rings_poly, aes(x, y, group = ring_id, fill = neglogp)) +
  geom_polygon(color = "white", size = 0.25) +
  coord_equal() +
  scale_fill_gradientn(colors = c("#ffe6f0", "#ff66cc", "#990066")) +
  labs(
    fill = expression(-log[10](p)),
    x = "Ring dilation"
  ) +
  scale_x_continuous(
    breaks = seq(0, max(cor_results$curr_ring_dil_shifted), by = 5),
    labels = seq(0, max(cor_results$curr_ring_dil_shifted), by = 5)
  ) +
  theme_minimal(base_size = 14) +
  theme(
    axis.title.y  = element_blank(),
    axis.text.y   = element_blank(),
    axis.ticks.y  = element_blank(),
    panel.grid    = element_blank(),
    axis.text.x   = element_text(size = 8),
    axis.ticks.x  = element_line(size = 0.3)  # << show x ticks
  )

ggsave('~/Documents/GS_Halo/MANUSCRIPT_PREP/Slicefig/JF585_CA3CA1/slice2roi2d_boutonplot_correlation_5p_ring75_bullseyeupdatepeak.pdf', width = 4, height =4, dpi=300)
