# Fig. 2: Per-perturbation accuracy dominated by reliability; confidence score diagnostics
# 数据来源：results/figures_r/fig2/data/
# 输出：results/figures_r/fig2/output/fig2.{pdf,png}
# 运行：Rscript results/figures_r/fig2/code/fig2.R

library(ggplot2)
library(dplyr)
library(patchwork)
library(scales)
library(ggrepel)

# ── 配色与主题────────────────────────────────────
COL <- list(
  base      = "#888888",
  base_dark = "#444444",
  ours      = "#2255AA",
  robust    = "#00897B",
  oracle    = "#AA3399",
  bad       = "#CC3322"
)
LINES <- c("K562","RPE1","HepG2","Jurkat")
SHAPES <- c("K562"=16,"RPE1"=15,"HepG2"=18,"Jurkat"=17)

# Score ordering for panel b (bottom to top = most informative last)
SCORE_ORDER <- c("Cell count","Target basal expression","-Embedding novelty",
                 "-NN distance","Prediction norm","Measured reliability ρ̂ (oracle)")

theme_nat <- function() {
  theme_classic(base_size = 7, base_family = "Arial") +
    theme(
      axis.line        = element_line(linewidth = 0.4),
      axis.tick        = element_line(linewidth = 0.3),
      axis.tick.length = unit(2, "pt"),
      legend.key.size  = unit(4, "pt"),
      legend.text      = element_text(size = 6),
      legend.title     = element_blank(),
      strip.background = element_blank(),
      strip.text       = element_text(size = 7, hjust = 0)
    )
}

# ── Panel a: accuracy r vs reliability ρ̂ ────────────────────────────────────
fig2a_data <- read.csv("results/figures_r/fig2/data/fig2a_accuracy_vs_rho.csv") |>
  mutate(cell_line = factor(cell_line, levels = LINES))

pa <- fig2a_data |>
  ggplot(aes(x = rho, y = r_mean)) +
  geom_point(size = 0.3, alpha = 0.35, colour = COL$base) +
  # 上限 √ρ̂：完美预测与观测的期望相关（x = ρ̂，故虚线为 y = √x，不是 y = x）
  geom_function(fun = function(x) sqrt(pmax(x, 0)), linetype = "dashed", linewidth = 0.4,
                colour = COL$base_dark) +
  facet_wrap(~cell_line, nrow = 1) +
  stat_summary_bin(fun = "mean", binwidth = 0.05, geom = "line",
                   colour = COL$ours, linewidth = 0.6) +
  scale_x_continuous(limits = c(-0.2, 1.05), breaks = c(0, 0.5, 1.0)) +
  scale_y_continuous(breaks = c(-0.2, 0, 0.5, 1.0)) +
  labs(x = "Measured reliability ρ̂", y = "Accuracy r (mean baseline)") +
  theme_nat() +
  theme(panel.spacing = unit(4, "pt"))

# Add n and ρs annotations per facet
rho_stats <- fig2a_data |>
  group_by(cell_line) |>
  summarise(n = n(),
            rhos = cor(rho, r_mean, method = "spearman", use = "complete.obs"),
            .groups = "drop") |>
  mutate(label = paste0("ρs = ", round(rhos, 2), "\nn = ", formatC(n, format = "d", big.mark = ",")))

pa <- pa +
  geom_text(data = rho_stats,
            aes(x = -Inf, y = Inf, label = label),
            hjust = -0.1, vjust = 1.3, size = 6 / .pt, family = "Arial", inherit.aes = FALSE)

# ── Panel b: ΔAUGRC confidence scores ────────────────────────────────────────
fig2b_data <- read.csv("results/figures_r/fig2/data/fig2b_delta_augrc.csv") |>
  filter(!is.na(delta_augrc)) |>
  mutate(cell_line = factor(cell_line, levels = LINES),
         score = factor(score, levels = SCORE_ORDER))

pb <- fig2b_data |>
  ggplot(aes(x = delta_augrc, y = score, shape = cell_line)) +
  geom_vline(xintercept = 0, linewidth = 0.4, colour = COL$base_dark) +
  geom_point(size = 2, colour = COL$base_dark) +
  scale_x_continuous(breaks = c(-0.04, 0, 0.04)) +
  scale_shape_manual(values = SHAPES) +
  labs(x = "ΔAUGRC vs random (higher = better)", y = NULL) +
  theme_nat() +
  theme(axis.text.y = element_text(size = 6), legend.key.height = unit(7, "pt"))

# ── Panel c: GEARS metric × confidence ───────────────────────────────────────
fig2c_data <- read.csv("results/figures_r/fig2/data/fig2c_metric_ci.csv") |>
  mutate(
    score_lab = recode(score,
      gears_unc = "GEARS\nuncertainty",
      nn_dist   = "−NN\ndistance",
      pred_norm = "Prediction\nnorm"),
    metric_lab = factor(metric_label,
      levels = c("Pearson r", "-MSE (all genes)", "-MSE (top 20)")),
    score_lab = factor(score_lab,
      levels = c("GEARS\nuncertainty","−NN\ndistance","Prediction\nnorm"))
  )

score_colours <- c(
  "GEARS\nuncertainty" = COL$bad,
  "−NN\ndistance"      = COL$ours,
  "Prediction\nnorm"   = COL$base
)

pc <- ggplot(fig2c_data, aes(x = metric_lab, colour = score_lab)) +
  geom_hline(yintercept = 0, linewidth = 0.4, colour = COL$base) +
  geom_errorbar(aes(ymin = lo, ymax = hi, group = score_lab),
                position = position_dodge(0.5), width = 0, linewidth = 0.6) +
  geom_point(aes(y = rhos, shape = "raw"),
             position = position_dodge(0.5), size = 2.5, fill = "white",
             stroke = 0.8) +
  geom_errorbar(aes(ymin = p_lo, ymax = p_hi, group = score_lab),
                position = position_dodge2(0.5, padding = 0.5), width = 0,
                linewidth = 0.6, alpha = 0.6) +
  geom_point(aes(y = partial, shape = "partial"),
             position = position_dodge(0.5), size = 2.5) +
  scale_shape_manual(values = c("raw" = 1, "partial" = 19),
                     labels = c("raw", "partial | effect size")) +
  scale_colour_manual(values = score_colours) +
  labs(x = NULL, y = "Spearman(confidence, accuracy)") +
  scale_x_discrete(labels = c("Pearson r", "-MSE\n(all)", "-MSE\n(top 20)")) +
  guides(colour = guide_legend(title = NULL),
         shape  = guide_legend(title = "open: raw\nfilled: partial")) +
  theme_nat() +
  theme(legend.key.height = unit(9, "pt"))

# ── Panel d: GEARS confidence vs r, coloured by dispersion ───────────────────
fig2d_data <- read.csv("results/figures_r/fig2/data/fig2d_mechanism.csv")

rhos_d <- with(fig2d_data, cor(gears_unc, r_gears, method = "spearman", use = "complete.obs"))

pd <- fig2d_data |>
  ggplot(aes(x = gears_unc, y = r_gears, colour = dvar)) +
  geom_point(size = 0.5, alpha = 0.6) +
  scale_colour_viridis_c(name = "Δ Cell\nvariance",
                         option = "viridis", guide = guide_colorbar(barwidth = 0.4, barheight = 4)) +
  annotate("text", x = -Inf, y = -Inf,
           label = paste0("ρs = ", round(rhos_d, 2)),
           hjust = -0.2, vjust = -0.5, size = 6 / .pt) +
  labs(x = "GEARS confidence exp(-mean log σ²)",
       y = "Accuracy r (GEARS)") +
  theme_nat() +
  theme(legend.position = "right", legend.text = element_text(size = 5.5), legend.title = element_text(size = 5.5))

# ── Assemble ──────────────────────────────────────────────────────────────────
fig2 <- (pa / (pb | pc | pd)) +
  plot_layout(heights = c(1, 1.4)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(size = 8, face = "bold"))

MM <- 1 / 25.4
cairo_pdf("results/figures_r/fig2/output/fig2.pdf", width = 183 / 25.4, height = 120 / 25.4)
print(fig2); dev.off()
svglite::svglite("results/figures_r/fig2/output/fig2.svg", width = 183 / 25.4, height = 120 / 25.4)
print(fig2); dev.off()
ggsave("results/figures_r/fig2/output/fig2.png",
       fig2, width = 183, height = 120, units = "mm", dpi = 600)
message("fig2 saved")
