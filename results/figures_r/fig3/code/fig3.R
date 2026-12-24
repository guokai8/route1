# Fig. 3: Checking split-half reliability without clone labels
# 数据：results/figures_r/fig3/data/（由 code/figures/export_r_data.py 的 fig3() 导出）
# 输出：results/figures_r/fig3/output/fig3.{pdf,png}
# 运行：Rscript results/figures_r/fig3/code/fig3.R

library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork)

COL <- list(base = "#888888", base_dark = "#444444", ours = "#2255AA",
            robust = "#00897B", oracle = "#AA3399", bad = "#CC3322")
MM <- 1 / 25.4
SCREENS <- c("K562 (Replogle)", "RPE1 (Replogle)", "HepG2 (Nadig)", "Jurkat (Nadig)",
             "HCT116 (X-Atlas)", "HEK293T (X-Atlas)", "CD4+ T D1 (Zhu)", "CD4+ T D2 (Zhu)")
SHORT <- c("K562", "RPE1", "HepG2", "Jurkat", "HCT116", "HEK293T", "T cell D1", "T cell D2")
TYPE_COL <- c("No inflation" = COL$base, "Axis-confined" = COL$bad, "Clonal" = COL$oracle)
screen_type <- function(s) ifelse(grepl("HEK293T", s), "Axis-confined", ifelse(grepl("CD4", s), "Clonal", "No inflation"))

theme_nat <- function() {
  theme_classic(base_size = 7, base_family = "Arial") +
    theme(axis.line = element_line(linewidth = 0.4),
          legend.key.size = unit(5, "pt"),
          legend.text = element_text(size = 6),
          legend.title = element_blank(),
          strip.background = element_blank(),
          strip.text = element_text(size = 6.5, hjust = 0))
}

g <- read.csv("results/figures_r/fig3/data/c1a_guides.csv") |>
  mutate(type = factor(screen_type(screen), names(TYPE_COL)),
         screen = factor(screen, SCREENS, SHORT))

# a：非靶向 guide 的信度（真值 0），NTC 回归前后
ga <- g |> pivot_longer(c(rh, rh_c), names_to = "ver", values_to = "rel") |>
  mutate(ver = factor(ver, c("rh", "rh_c"), c("As measured", "After NTC regression")))
frac <- ga |> group_by(screen, ver) |> summarise(f = mean(rel >= 0.5), .groups = "drop") |>
  mutate(ylab = ifelse(ver == "As measured", 1.16, 1.05))
pa <- ggplot(ga, aes(screen, rel, fill = ver)) +
  geom_hline(yintercept = 0.5, linetype = "dashed", linewidth = 0.4, colour = COL$base_dark) +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = COL$base) +
  geom_boxplot(outlier.size = 0.2, outlier.alpha = 0.3, linewidth = 0.3, width = 0.7,
               position = position_dodge(0.8)) +
  geom_text(data = frac, aes(screen, ylab, label = paste0(round(100 * f), "%"), colour = ver),
            size = 1.6, inherit.aes = FALSE, show.legend = FALSE) +
  scale_fill_manual(values = c("As measured" = "#DDDDDD", "After NTC regression" = "#9DB4E0"),
                    labels = c("As measured", "After NTC regression"), name = "Numbers: fraction ≥ 0.5") +
  scale_colour_manual(values = c("As measured" = COL$base_dark, "After NTC regression" = COL$ours)) +
  coord_cartesian(ylim = c(-0.6, 1.22)) +
  labs(x = NULL, y = "Split-half reliability of\nnon-targeting guides (truth 0)") +
  theme_nat() + theme(legend.position = "top", legend.justification = "left",
                      axis.text.x = element_text(angle = 30, hjust = 1))

# b：剂量—反应（信度 vs 细胞数）
gb <- g |> filter(n_cells > 0)
rho_b <- gb |> group_by(screen, type) |>
  summarise(rs = cor(rh, n_cells, method = "spearman"), .groups = "drop")
pb <- ggplot(gb, aes(n_cells, rh, colour = type)) +
  geom_point(size = 0.25, alpha = 0.35) +
  geom_smooth(method = "loess", se = FALSE, linewidth = 0.6, span = 1, formula = y ~ x) +
  geom_label(data = rho_b, aes(x = Inf, y = -Inf, label = sprintf("ρ = %+.2f", rs)),
             hjust = 1.04, vjust = -0.25, size = 1.9, inherit.aes = FALSE,
             fill = scales::alpha("white", 0.85), linewidth = 0, label.padding = unit(0.9, "pt")) +
  facet_wrap(~screen, nrow = 2) +
  scale_x_log10() + scale_colour_manual(values = TYPE_COL) +
  coord_cartesian(ylim = c(-0.5, 1)) +
  labs(x = "Cells per non-targeting guide", y = "Split-half reliability") +
  theme_nat() + theme(legend.position = "none", panel.spacing = unit(3, "pt"))

# c：T 细胞 12 个样本：随机对半 vs 克隆不相交（同一批非靶向 guide；中位与四分位距）
zs <- read.csv("results/figures_r/fig3/data/c1g_zhu_samples.csv") |>
  mutate(cond = factor(cond, c("Rest", "Stim8hr", "Stim48hr"), c("rest", "8 h", "48 h")),
         lab = factor(paste(donor, cond), rev(paste(rep(c("D1", "D2", "D3", "D4"), each = 3), c("rest", "8 h", "48 h")))),
         halves = factor(halves, c("Random halves", "Clone-disjoint halves")))
pz <- ggplot(zs, aes(med, lab, colour = halves)) +
  geom_vline(xintercept = 0, linewidth = 0.3, colour = COL$base) +
  geom_line(aes(group = lab), colour = "#CCCCCC", linewidth = 0.4) +
  geom_errorbar(aes(xmin = q25, xmax = q75), orientation = "y", width = 0, linewidth = 0.4, alpha = 0.6) +
  geom_point(size = 1.3) +
  geom_hline(yintercept = c(3.5, 6.5, 9.5), linewidth = 0.2, colour = "#E0E0E0") +
  scale_colour_manual(values = c("Random halves" = COL$oracle, "Clone-disjoint halves" = COL$base_dark),
                      labels = c("Random", "Clone-disjoint")) +
  scale_x_continuous(breaks = c(0, 0.25, 0.5)) +
  labs(x = "Pseudo-perturbation\nreliability", y = NULL) +
  theme_nat() + theme(legend.position = "top", legend.direction = "vertical", legend.justification = "left",
                      axis.text.y = element_text(size = 5.5))

# d：模拟：NTC 回归只去掉沿主轴的膨胀
sim <- read.csv("results/figures_r/fig3/data/c1c_sim.csv") |>
  mutate(scenario = factor(scenario, c("clean", "iso-Kfix", "iso-Kscale", "axis-Kfix", "axis-Kscale", "mixed"),
                           c("None", "Clonal, fixed K", "Clonal, K ∝ cells", "Axis, fixed K", "Axis, K ∝ cells", "Mixed"))) |>
  pivot_longer(c(rh_med, rh_c_med), names_to = "ver", values_to = "med") |>
  mutate(ver = factor(ver, c("rh_med", "rh_c_med"), c("As measured", "After NTC regression")))
pc <- ggplot(sim, aes(scenario, med, fill = ver)) +
  geom_col(position = position_dodge(0.75), width = 0.7) +
  geom_hline(yintercept = 0, linewidth = 0.3) +
  scale_fill_manual(values = c("As measured" = "#BBBBBB", "After NTC regression" = COL$ours)) +
  scale_y_continuous(limits = c(-0.02, 0.6), expand = c(0, 0)) +
  labs(x = NULL, y = "Median pseudo-perturbation\nreliability (truth 0)") +
  theme_nat() + theme(legend.position = "inside", legend.position.inside = c(0.02, 0.98),
                      legend.justification = c(0, 1), axis.text.x = element_text(size = 5.5, angle = 35, hjust = 1))

# e / f：HEK293T 主轴得分跟着 guide 走（HCT116 同文库、独立转导）；Weissman 筛选中的同名 guide 对则不相关
sc <- read.csv("results/figures_r/fig3/data/c1d_axis_scores.csv")
r_d <- cor(sc$hct116, sc$hek293t)
pd1 <- ggplot(sc, aes(hct116, hek293t)) +
  geom_point(size = 0.3, alpha = 0.35, colour = COL$bad) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 0.5, colour = COL$base_dark, formula = y ~ x) +
  annotate("text", x = -Inf, y = Inf, label = sprintf("r = %.2f\nn = %d pairs", r_d, nrow(sc)),
           hjust = -0.1, vjust = 1.2, size = 1.9) +
  labs(x = "Axis score, HCT116", y = "Axis score, HEK293T") +
  theme_nat()
cl <- read.csv("results/figures_r/fig3/data/c1d_crosslab.csv") |>
  mutate(screen = factor(screen, rev(c("HCT116", "K562", "RPE1", "HepG2", "Jurkat"))),
         lab = ifelse(screen == "HCT116", "X-Atlas", "Weissman"))
pd2 <- ggplot(cl, aes(r, screen, colour = lab)) +
  geom_vline(xintercept = 0, linewidth = 0.3, colour = COL$base) +
  geom_errorbar(aes(xmin = lo, xmax = hi), orientation = "y", width = 0, linewidth = 2.2, colour = "#E6E6E6") +
  geom_point(size = 1.8) +
  scale_x_continuous(breaks = c(-0.2, 0, 0.2)) +
  scale_colour_manual(values = c("X-Atlas" = COL$bad, "Weissman" = COL$base_dark)) +
  labs(x = "Correlation with HEK293T\naxis score (grey: null 95%)", y = NULL) +
  theme_nat() + theme(legend.position = "none")

# g：信度估错的后果（HEK293T；预测、误差和先验不变，只替换实测信度）
dn <- read.csv("results/figures_r/fig3/data/c1e_downstream.csv") |>
  pivot_longer(c(prior_r, scp_low, ncp_low, power), names_to = "metric", values_to = "v") |>
  mutate(metric = factor(metric, c("prior_r", "scp_low", "ncp_low", "power"),
                         c("Prior vs\nmeasured r", "Standard,\nlow third", "Prior,\nlow third", "Power")),
         shift = factor(shift, c("random", "tilt_rho"), c("Random", "Quality tilt")),
         version = factor(version, c("Corrected", "Uncorrected")))
pe <- ggplot(dn, aes(metric, v, fill = version)) +
  geom_col(position = position_dodge(0.75), width = 0.7) +
  facet_wrap(~shift, nrow = 1) +
  scale_fill_manual(values = c("Corrected" = COL$ours, "Uncorrected" = "#BBBBBB")) +
  scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
  labs(x = NULL, y = "Value") +
  theme_nat() + theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0),
                      axis.text.x = element_text(size = 5.2, angle = 35, hjust = 1))

fig <- (pa | pb | pz) / (pc | (pd1 | pd2) | pe) +
  plot_layout(heights = c(1, 1.05)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(size = 8, face = "bold"))
fig[[1]] <- fig[[1]] + plot_layout(widths = c(1.15, 1.25, 0.55))
fig[[2]] <- fig[[2]] + plot_layout(widths = c(1, 1.15, 1.3))

cairo_pdf("results/figures_r/fig3/output/fig3.pdf", width = 183 / 25.4, height = 150 / 25.4)
print(fig); dev.off()
svglite::svglite("results/figures_r/fig3/output/fig3.svg", width = 183 / 25.4, height = 150 / 25.4)
print(fig); dev.off()
ggsave("results/figures_r/fig3/output/fig3.png", fig, width = 183, height = 150, units = "mm", dpi = 600)
message("fig3 saved")
