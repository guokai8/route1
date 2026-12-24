# 新 Fig. 4：留出的 K562 全基因组筛选上的锁定检验；按先验可得性分层校准；试点规模
# 数据：results/figures_r/fig_locked/data/（endpoints.csv、strata.csv、pilot.csv）
# 输出：results/figures_r/fig_locked/output/fig_locked.{pdf,png}
# 运行：Rscript results/figures_r/fig_locked/code/fig_locked.R

library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork)

MM <- 1 / 25.4
COL <- c("Standard" = "#888888", "+ model confidence" = "#444444", "Reliability-aware" = "#2255AA", "Γ = 2" = "#00897B")
theme_nat <- function() {
  theme_classic(base_size = 7, base_family = "Arial") +
    theme(axis.line = element_line(linewidth = 0.4),
          legend.key.size = unit(5, "pt"), legend.text = element_text(size = 6), legend.title = element_blank(),
          strip.background = element_blank(), strip.text = element_text(size = 7, hjust = 0))
}
D <- "results/figures_r/fig_locked/data/"
ep <- read.csv(paste0(D, "endpoints.csv")) |> mutate(method = factor(method, levels = names(COL)))
st <- read.csv(paste0(D, "strata.csv"))
pl <- read.csv(paste0(D, "pilot_multi.csv"), check.names = FALSE)

# a：锁定检验，低信度三分之一覆盖（全部 / 分诊子集），95% bootstrap 区间
pa <- ep |> ggplot(aes(method, low, colour = method)) +
  geom_hline(yintercept = 0.9, linetype = "dashed", linewidth = 0.3) +
  geom_pointrange(aes(ymin = low_lo, ymax = low_hi), size = 0.25, linewidth = 0.4) +
  facet_wrap(~subset) + scale_colour_manual(values = COL, guide = "none") +
  coord_cartesian(ylim = c(0.75, 1)) +
  labs(x = NULL, y = "Coverage, lowest-reliability third") +
  theme_nat() + theme(axis.text.x = element_text(angle = 35, hjust = 1))

# b：有信息上界的比例
pb <- ep |> ggplot(aes(method, info, fill = method)) + geom_col(width = 0.7) +
  facet_wrap(~subset) + scale_fill_manual(values = COL, guide = "none") +
  scale_y_continuous(labels = scales::percent) +
  labs(x = NULL, y = "Informative bounds (r > 0.2 guaranteed)") +
  theme_nat() + theme(axis.text.x = element_text(angle = 35, hjust = 1))

# c：按先验可得性分层校准
SCR_MAP <- c(
  "K562 GW (locked)" = "K562 GW\n(locked)",
  "HCT116 GW*" = "HCT116 GW*\n ",
  "HEK293T GW*" = "HEK293T GW*\n ",
  "CD4+ T cells (pre-reg.)" = "CD4+ T cells\n(pre-reg.)"
)
pc <- st |>
  mutate(
    method = factor(method, levels = c("Pooled", "Stratified")),
    screen = factor(SCR_MAP[screen], levels = unname(SCR_MAP))
  ) |>
  ggplot(aes(stratum, cov, fill = method)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.7) +
  geom_hline(yintercept = 0.9, linetype = "dashed", linewidth = 0.3) +
  facet_wrap(~screen, nrow = 1) +
  scale_fill_manual(values = c("Pooled" = "#9DB4D6", "Stratified" = "#2255AA")) +
  coord_cartesian(ylim = c(0.6, 1)) +
  labs(x = NULL, y = "Marginal coverage within stratum") +
  theme_nat() + theme(
    legend.position = "bottom",
    strip.text = element_text(size = 6.2, hjust = 0.5, lineheight = 1.05),
    axis.text.x = element_text(angle = 22, hjust = 1)
  )

# d：试点规模（训练池大小，含跨细胞系/跨实验室无同线先验）
REG_MAP <- c(
  "K562 GW (all priors)" = "K562 GW (all priors)",
  "K562 GW (no K562-ess prior)" = "K562 GW (no K562-ess)",
  "HCT116 GW* (cross-lab, ess. priors)" = "HCT116 GW* (ess. only)"
)
REG_COL <- c("K562 GW (all priors)" = "#2255AA", "K562 GW (no K562-ess)" = "#00897B", "HCT116 GW* (ess. only)" = "#CC7722")
pl_long <- pl |>
  mutate(regime = factor(REG_MAP[regime], levels = unname(REG_MAP))) |>
  transmute(n_P, regime, `Reliability ρs` = rho_spearman, `Selection power` = `sel_nocell|power`) |>
  pivot_longer(c(`Reliability ρs`, `Selection power`), names_to = "metric", values_to = "value")
pd <- ggplot(pl_long, aes(n_P, value, colour = regime, linetype = metric, shape = metric)) +
  geom_line(linewidth = 0.45) + geom_point(size = 1.1) +
  scale_x_log10(breaks = c(250, 500, 1000, 2000, 4000)) +
  scale_colour_manual(values = REG_COL) +
  scale_linetype_manual(values = c("Reliability ρs" = "solid", "Selection power" = "dashed")) +
  scale_shape_manual(values = c("Reliability ρs" = 16, "Selection power" = 17)) +
  guides(
    colour = guide_legend(ncol = 1, order = 1),
    linetype = guide_legend(nrow = 1, order = 2),
    shape = guide_legend(nrow = 1, order = 2)
  ) +
  coord_cartesian(ylim = c(0, 0.8)) +
  labs(x = "Training pool (measured perturbations)", y = "Value") +
  theme_nat() + theme(
    legend.position = "bottom",
    legend.box = "vertical",
    legend.spacing.y = unit(1, "pt"),
    legend.margin = margin(0, 0, 0, 0)
  )

p <- (pa | pb) / (pc | pd) + plot_layout(heights = c(1, 1.15), widths = c(1.25, 1)) + plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(size = 8, face = "bold"))
cairo_pdf("results/figures_r/fig_locked/output/fig_locked.pdf", width = 183 / 25.4, height = 158 / 25.4)
print(p); dev.off()
svglite::svglite("results/figures_r/fig_locked/output/fig_locked.svg", width = 183 / 25.4, height = 158 / 25.4)
print(p); dev.off()
ggsave("results/figures_r/fig_locked/output/fig_locked.png", p, width = 183, height = 158, units = "mm", dpi = 600)
