# ED2 / Supplementary Fig. 2: 全部方法 × 移位 × 筛选的覆盖热图（含跨实验室 HCT116* / HEK293T*）
# 数据：results/figures_r/ed2/data/ed2_heatmap.csv（kind, cell_line, method, marg, low）
# 输出：results/figures_r/ed2/output/ed2.{pdf,png}
# 运行：Rscript results/figures_r/ed2/code/ed2.R

library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork)

MM <- 1 / 25.4
KINDS <- c("random", "half_depth", "tilt_study", "family", "tilt_rho")
KIND_LAB <- c(random = "Random", half_depth = "Half depth", tilt_study = "Annotation tilt",
              family = "Held-out GO family", tilt_rho = "Quality tilt (λ = 1.2)")
LINES <- c("K562", "RPE1", "HepG2", "Jurkat", "HCT116*", "HEK293T*")
METH <- c("SCP", "NCP-model", "NCP-design", "NCP-prior", "NCP-xline", "NCP-nocell", "CQR-xline",
          "Mondrian", "WCP-xline", "Rob2-xline", "Rob3-xline", "Oracle-Mond", "Oracle-CQR", "DM-NCP-xline")

d <- read.csv("results/figures_r/ed2/data/ed2_heatmap.csv") |>
  pivot_longer(c(marg, low), names_to = "what", values_to = "cov") |>
  mutate(kind = factor(kind, levels = KINDS, labels = KIND_LAB[KINDS]),
         cell_line = factor(cell_line, levels = LINES),
         method = factor(method, levels = rev(METH)))

panel <- function(w, title) {
  ggplot(filter(d, what == w), aes(cell_line, method, fill = cov)) +
    geom_tile(colour = "white", linewidth = 0.3) +
    geom_text(aes(label = sub("^0", "", sprintf("%.2f", cov)),
                  colour = cov < 0.65), size = 1.45, family = "Arial") +
    scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black"), guide = "none") +
    # 发散色标以目标 0.90 为中心：红 = 欠覆盖，蓝 = 过覆盖
    scale_fill_gradient2(low = "#B2182B", mid = "#F7F7F7", high = "#2166AC", midpoint = 0.9,
                         limits = c(0.45, 1), oob = scales::squish, name = title) +
    facet_grid(~kind, scales = "free_x", space = "free_x") +
    labs(x = NULL, y = NULL) +
    theme_minimal(base_size = 6, base_family = "Arial") +
    theme(panel.grid = element_blank(), axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
          strip.text = element_text(size = 6), legend.key.width = unit(3, "pt"),
          legend.title = element_text(size = 6, angle = 90), legend.title.position = "left")
}

p <- (panel("marg", "Marginal coverage") / panel("low", "Coverage, lowest-reliability third")) +
  plot_annotation(tag_levels = "a",
                  caption = "* X-Atlas/Orion (second laboratory); cross-line priors from the four Weissman-laboratory screens.") &
  theme(plot.tag = element_text(size = 8, face = "bold"), plot.caption = element_text(size = 6, hjust = 0))

cairo_pdf("results/figures_r/ed2/output/ed2.pdf", width = 183 / 25.4, height = 150 / 25.4)
print(p); dev.off()
svglite::svglite("results/figures_r/ed2/output/ed2.svg", width = 183 / 25.4, height = 150 / 25.4)
print(p); dev.off()
ggsave("results/figures_r/ed2/output/ed2.png", p, width = 183, height = 150, units = "mm", dpi = 600)
message("ed2 saved")
