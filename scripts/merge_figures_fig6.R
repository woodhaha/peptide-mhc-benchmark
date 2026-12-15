# Fig6 转化应用合并：蛋白扫描(A) + 突变(B)
suppressMessages({
  library(ggplot2); library(dplyr); library(tidyr); library(tibble); library(readr)
  library(forcats); library(stringr); library(patchwork)
})

outdir <- "06_Bioinformatics_Submission/figures"
dir.create(outdir, showWarnings = FALSE)

npg_navy <- "#3C5488FF"; npg_red <- "#E64B35FF"; npg_green <- "#00A087FF"
npg_orange <- "#F39B7FFF"; npg_grey <- "#999999"

save_both <- function(p, name, w = 7.2, h = 4.5, dpi = 300) {
  ggsave(file.path(outdir, paste0(name, ".png")), p, width = w, height = h, dpi = dpi)
  ggsave(file.path(outdir, paste0(name, ".pdf")), p, width = w, height = h, device = cairo_pdf)
  cat("  saved", name, "\n")
}

# ── Panel A: 蛋白扫描 ──
scan <- read_csv("02_Data/cleaned/protein_epitope_scan_extended.csv", show_col_types = FALSE)
scan <- scan %>%
  rename(bind_class = pred_class) %>%
  mutate(bind_class = factor(bind_class, levels = c("SB", "WB", "NB")))
pA <- scan %>%
  count(protein, bind_class) %>%
  group_by(protein) %>% mutate(pct = n / sum(n)) %>% ungroup() %>%
  mutate(protein = fct_reorder(protein, pct * (bind_class == "SB"), .fun = sum)) %>%
  ggplot(aes(x = protein, y = pct, fill = bind_class)) +
  geom_col(alpha = 0.9) +
  scale_fill_manual(values = c("SB" = npg_red, "WB" = npg_orange, "NB" = npg_grey),
                    labels = c("SB" = "Strong binder", "WB" = "Weak binder", "NB" = "Non-binder")) +
  scale_y_continuous(labels = scales::percent) +
  labs(
       subtitle = "HLA-A*02:01 | Deep FFN | 3,357 9-mer windows",
       x = NULL, y = "Proportion", fill = "Predicted class") +
  coord_flip() +
  theme_minimal(base_size = 9.5) +
  theme(plot.title = element_text(face = "bold", size = 10.5),
        plot.subtitle = element_text(size = 7.5, color = "grey35"),
        legend.position = "bottom")

# ── Panel B: 突变 ──
mut <- read_csv("02_Data/cleaned/mutation_scan_results.csv", show_col_types = FALSE)
delta <- mut %>%
  filter(effect != "unchanged", abs(delta_score) >= 0.2, !(wt_class == "NB" & mut_class == "NB")) %>%  # Table 8 class-changing / binder-altering events (excludes NB->NB KRAS A146T)
  mutate(
    mut_clean = str_replace(mutation, " -- .*", ""),
    protein   = ifelse(str_detect(mut_clean, "p53"), "p53", "KRAS"),
    label     = paste0(mut_clean, "\n", wt_peptide, " \u2192 ", mut_peptide),
    effect_f  = factor(effect, levels = c("CREATED (neoepitope)", "ENHANCED", "DESTROYED", "WEAKENED"))
  )
pB <- ggplot(delta, aes(x = reorder(label, delta_score), y = delta_score, fill = effect_f)) +
  geom_col(width = 0.55, alpha = 0.9) +
  geom_hline(yintercept = 0, linewidth = 0.8, color = "gray40") +
  geom_text(aes(label = sprintf("%+.3f", delta_score),
                y = ifelse(delta_score > 0, delta_score + 0.03, delta_score - 0.03),
                hjust = ifelse(delta_score > 0, 0, 1)),
            size = 3.0, fontface = "bold", color = "gray20") +
  # short keys: the full level names ("CREATED (neoepitope)" + "ENHANCED" on one row) made the
  # legend wider than the column, so ENHANCED/WEAKENED printed off the right canvas edge.
  scale_fill_manual(values = c("CREATED (neoepitope)" = npg_green, "ENHANCED" = npg_navy,
                                "DESTROYED" = npg_red, "WEAKENED" = npg_orange),
                    labels = c("Created", "Enhanced", "Destroyed", "Weakened")) +
  # delta_score is mapped to y and only coord_flip() turns it horizontal, so the continuous
  # scale has to be the y one. Headroom on both ends: the -0.348 label printed into the row-label
  # column (reads as "-1.348") and "+0.499" clipped to "+0.49" at the canvas edge.
  scale_y_continuous(limits = c(-0.72, 0.72),
                     breaks = c(-0.6, -0.4, -0.2, 0.0, 0.2, 0.4, 0.6)) +
  coord_flip() +
  labs(
       subtitle = "HLA-A*02:01 | 7 epitope-altering events",
       x = NULL, y = "\u0394 binding score", fill = "Effect") +
  theme_minimal(base_size = 9.5) +
  theme(plot.title = element_text(face = "bold", size = 10.5),
        plot.subtitle = element_text(size = 7.5, color = "grey35"),
        panel.grid.major.y = element_blank(), legend.position = "bottom") +
  guides(fill = guide_legend(nrow = 2, byrow = TRUE))

# ── 合成 2 面板 ──
fig6 <- (pA | pB) + plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 13))
save_both(fig6, "Figure6_translation", w = 7.2, h = 6.5)
cat("✓ Figure6_translation done\n")
