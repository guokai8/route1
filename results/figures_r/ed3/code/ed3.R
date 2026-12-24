# ED3 / Supplementary Fig. 3: Γ-稳健校准的稳健性 / 效率取舍（随质量倾斜 λ）
# 数据：ed3_bounds.csv（cell_line, gamma, lam, marg, info）、ed3_select.csv（cell_line, gamma, lam, fdr, power）
# 输出：results/figures_r/ed3/output/ed3.{pdf,png}
# 运行：Rscript results/figures_r/ed3/code/ed3.R

library(ggplot2)
library(dplyr)
library(patchwork)

MM <- 1 / 25.4
LINES <- c("K562", "RPE1", "HepG2", "Jurkat")
GCOL <- c("Γ = 1" = "#2255AA", "Γ = 2" = "#00897B", "Γ = 3" = "#7FBFC6", "Oracle" = "#AA3399")
GLTY <- c("Γ = 1" = "solid", "Γ = 2" = "solid", "Γ = 3" = "solid", "Oracle" = "dashed")

b <- read.csv("results/figures_r/ed3/data/ed3_bounds.csv") |> mutate(cell_line = factor(cell_line, LINES))
s <- read.csv("results/figures_r/ed3/data/ed3_select.csv") |> mutate(cell_line = factor(cell_line, LINES))

th <- theme_classic(base_size = 7, base_family = "Arial") +
  theme(strip.background = element_blank(), strip.text = element_text(size = 7, hjust = 0),
        legend.title = element_text(size = 6), legend.key.width = unit(18, "pt"),
        legend.key.height = unit(7, "pt"), panel.spacing = unit(8, "pt"))
xs <- scale_x_continuous(breaks = c(0, 0.6, 1.2), labels = c("0", "0.6", "1.2"))

pa <- ggplot(b, aes(lam, marg, colour = gamma, linetype = gamma)) +
  geom_hline(yintercept = 0.9, linetype = "dotted", linewidth = 0.4) +
  geom_line(linewidth = 0.6) + geom_point(size = 1) +
  facet_wrap(~cell_line, nrow = 1) + xs +
  scale_colour_manual(values = GCOL, name = "Γ") + scale_linetype_manual(values = GLTY, name = "Γ") +
  coord_cartesian(ylim = c(0.6, 1)) +
  labs(x = NULL, y = "Marginal coverage") + th

pb <- ggplot(filter(b, gamma != "Oracle"), aes(lam, info, colour = gamma, linetype = gamma)) +
  geom_line(linewidth = 0.6) + geom_point(size = 1) +
  facet_wrap(~cell_line, nrow = 1) + xs +
  scale_colour_manual(values = GCOL, guide = "none") + scale_linetype_manual(values = GLTY, guide = "none") +
  coord_cartesian(ylim = c(0, 0.75)) +
  labs(x = NULL, y = "Informative bounds\n(upper bound < 0.8)") + th + theme(legend.position = "none")

sl <- tidyr::pivot_longer(s, c(fdr, power), names_to = "what", values_to = "v") |>
  mutate(what = factor(what, c("fdr", "power"), c("FDR", "Power")))
pc <- ggplot(sl, aes(lam, v, colour = gamma, linetype = what)) +
  geom_hline(yintercept = 0.2, linetype = "dotted", linewidth = 0.4) +
  geom_line(linewidth = 0.6) + geom_point(size = 1) +
  facet_wrap(~cell_line, nrow = 1) + xs +
  scale_colour_manual(values = GCOL, guide = "none") +
  scale_linetype_manual(values = c(FDR = "solid", Power = "dashed"), name = "Selection") +
  coord_cartesian(ylim = c(0, 1)) +
  labs(x = "Quality tilt λ", y = "Conformal selection\n(relative threshold)") + th

p <- (pa / pb / pc) + plot_layout(guides = "collect") + plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(size = 8, face = "bold"), legend.position = "right")

cairo_pdf("results/figures_r/ed3/output/ed3.pdf", width = 183 / 25.4, height = 130 / 25.4)
print(p); dev.off()
svglite::svglite("results/figures_r/ed3/output/ed3.svg", width = 183 / 25.4, height = 130 / 25.4)
print(p); dev.off()
ggsave("results/figures_r/ed3/output/ed3.png", p, width = 183, height = 130, units = "mm", dpi = 600)
message("ed3 saved")
