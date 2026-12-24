# Fig. 5：普适性——10 个筛选、4 类扰动、4 类模型
# 数据：results/figures_r/fig5/data/fig5_summary.csv（code/figures/export_fig5.py 生成）
# 输出：results/figures_r/fig5/output/fig5.{pdf,png}
# 运行：Rscript results/figures_r/fig5/code/fig5.R

library(ggplot2)
library(dplyr)
library(patchwork)

MM <- 1 / 25.4
d <- read.csv("results/figures_r/fig5/data/fig5_summary.csv") |>
  mutate(label = paste0(screen, " · ", model),
         type = factor(type, c("CRISPRi, single gene", "CRISPRa, combinatorial", "Chemical")))
d$label <- factor(d$label, rev(d$label))

COL_STD <- "#AAAAAA"
COL_REL <- "#2255AA"
th <- theme_classic(base_size = 6.5, base_family = "Arial") +
  theme(strip.background = element_blank(), strip.text.y = element_text(angle = 0, hjust = 0, face = "bold", size = 6.5),
        strip.placement = "outside", panel.spacing.y = unit(1.5, "mm"), axis.title.y = element_blank(),
        legend.position = "top", legend.key.size = unit(3, "mm"), legend.margin = margin(0, 0, 0, 0))

pa <- ggplot(d, aes(rho_s, label)) +
  geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey70") +
  geom_segment(aes(x = 0, xend = rho_s, yend = label), linewidth = 0.4, colour = "grey60") +
  geom_point(size = 1.4, colour = "black") +
  facet_grid(type ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_x_continuous(limits = c(0, 0.85), breaks = c(0, 0.4, 0.8)) +
  labs(x = "Spearman ρ, accuracy vs reliability") + th +
  theme(strip.text.y.left = element_text(angle = 90, face = "bold", size = 6.5))

dumbbell <- function(lo, hi, xlab, xlim, ref = NULL) {
  dd <- tidyr::pivot_longer(d, c(all_of(lo), all_of(hi)), names_to = "what", values_to = "v") |>
    mutate(what = factor(what, c(lo, hi), c("Standard / model-side", "Reliability-aware (+ priors)")))
  g <- ggplot(d, aes(y = label)) +
    geom_segment(aes(x = .data[[lo]], xend = .data[[hi]], yend = label), linewidth = 0.4, colour = "grey75") +
    geom_point(data = dd, aes(x = v, colour = what, shape = guarantee), size = 1.4) +
    scale_colour_manual(values = c(COL_STD, COL_REL), name = NULL) +
    scale_shape_manual(values = c("finite-sample" = 16, "asymptotic (grouped pooling)" = 17, "none (training-pool calibration)" = 1),
                       name = "Calibration guarantee") +
    facet_grid(type ~ ., scales = "free_y", space = "free_y") +
    coord_cartesian(xlim = xlim) + labs(x = xlab) + th +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), strip.text.y = element_blank())
  if (!is.null(ref)) g <- g + geom_vline(xintercept = ref, linetype = "dashed", linewidth = 0.3)
  g
}
pb <- dumbbell("cov_std", "cov_rel", "Coverage, lowest-reliability third", c(0.66, 1.01), 0.9)
pc <- dumbbell("pow_std", "pow_rel", "Power of conformal selection (FDR ≤ 0.2)", c(0, 1.03)) +
  geom_text(aes(x = 1.09, label = sprintf("%.2f", fdr_rel)), hjust = 0, size = 1.9, colour = COL_REL) +
  geom_text(data = data.frame(type = factor(levels(d$type)[1], levels(d$type))), aes(x = 1.09, y = Inf, label = "FDR"),
            inherit.aes = FALSE, hjust = 0, vjust = -0.35, size = 1.9, colour = COL_REL) +
  coord_cartesian(xlim = c(0, 1.03), clip = "off") +
  theme(plot.margin = margin(4, 11, 2, 2, "mm"))

fig <- (pa | pb | pc) + plot_layout(widths = c(1, 1, 1.05), guides = "collect") +
  plot_annotation(tag_levels = "a") &
  theme(
    plot.tag = element_text(size = 8, face = "bold"),
    legend.position = "top",
    legend.box = "vertical",
    legend.spacing.y = unit(1, "pt"),
    legend.margin = margin(0, 0, 3, 0, "mm")
  )

cairo_pdf("results/figures_r/fig5/output/fig5.pdf", width = 183 / 25.4, height = 148 / 25.4)
print(fig); dev.off()
svglite::svglite("results/figures_r/fig5/output/fig5.svg", width = 183 / 25.4, height = 148 / 25.4)
print(fig); dev.off()
ggsave("results/figures_r/fig5/output/fig5.png", fig, width = 183, height = 148, units = "mm", dpi = 600)
message("fig5 saved")
