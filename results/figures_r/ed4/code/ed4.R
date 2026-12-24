# ED4 / Supplementary Fig. 4: 深度模型 GEARS 与 scGPT（K562）上的 C3
# 数据：ed4_gears_bounds.csv（model, method, marg, low, augrc, info）、ed4_gears_select.csv（model, method, fdr, power）
# 输出：results/figures_r/ed4/output/ed4.{pdf,png}
# 运行：Rscript results/figures_r/ed4/code/ed4.R

library(ggplot2)
library(dplyr)
library(patchwork)

MM <- 1 / 25.4
METH <- c("Standard", "+ model conf", "+ cross-line prior", "Γ = 2", "Γ = 3", "Oracle")
MCOL <- c("Standard" = "#BBBBBB", "+ model conf" = "#444444", "+ cross-line prior" = "#2255AA",
          "Γ = 2" = "#00897B", "Γ = 3" = "#7FBFC6", "Oracle" = "#AA3399")

b <- read.csv("results/figures_r/ed4/data/ed4_gears_bounds.csv") |> mutate(method = factor(method, METH))
s <- read.csv("results/figures_r/ed4/data/ed4_gears_select.csv") |>
  mutate(method = factor(method, c("model-conf", "xline-conf"), c("+ model\nconf", "+ cross-line\nprior"))) |>
  tidyr::pivot_longer(c(fdr, power), names_to = "what", values_to = "v") |>
  mutate(what = factor(what, c("fdr", "power"), c("FDR", "Power")))

th <- theme_classic(base_size = 7, base_family = "Arial") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none",
        strip.background = element_blank(), strip.text = element_text(size = 7, face = "bold"),
        panel.spacing.y = unit(8, "pt"))

bar <- function(col, ylab, lim, ref = NULL) {
  g <- ggplot(b, aes(method, .data[[col]], fill = method)) +
    geom_col(width = 0.7) + scale_fill_manual(values = MCOL) +
    coord_cartesian(ylim = lim) + facet_grid(model ~ .) + labs(x = NULL, y = ylab) + th
  if (!is.null(ref)) g <- g + geom_hline(yintercept = ref, linetype = "dashed", linewidth = 0.4)
  g
}
pa <- bar("low", "Coverage, lowest-reliability third", c(0.7, 1), 0.9)
pb <- bar("info", "Informative bounds (< 0.8)", c(0, 0.5))
pc <- bar("augrc", "AUGRC (lower = better)", c(0.25, 0.36))
pd <- ggplot(s, aes(method, v, fill = method, alpha = what)) +
  geom_col(position = position_dodge(0.75), width = 0.7) +
  geom_hline(yintercept = 0.2, linetype = "dashed", linewidth = 0.4) +
  scale_fill_manual(values = c("+ model\nconf" = "#444444", "+ cross-line\nprior" = "#2255AA"), guide = "none") +
  scale_alpha_manual(values = c(FDR = 0.4, Power = 1), name = NULL) +
  scale_y_continuous(limits = c(0, 1.02), breaks = c(0, 0.5, 1), expand = expansion(mult = c(0.03, 0.04))) +
  facet_grid(model ~ .) + labs(x = NULL, y = "Conformal selection (r > 0.3)") + th + theme(legend.position = "top")

p <- (pa | pb | pc | pd) + plot_layout(widths = c(1, 1, 1, 0.8)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(size = 8, face = "bold"))

cairo_pdf("results/figures_r/ed4/output/ed4.pdf", width = 183 / 25.4, height = 105 / 25.4)
print(p); dev.off()
svglite::svglite("results/figures_r/ed4/output/ed4.svg", width = 183 / 25.4, height = 105 / 25.4)
print(p); dev.off()
ggsave("results/figures_r/ed4/output/ed4.png", p, width = 183, height = 105, units = "mm", dpi = 600)
message("ed4 saved")
