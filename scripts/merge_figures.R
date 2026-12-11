# 美化合并图：Fig1 = 架构(A) + per-class F1(B) + 标签源(C) + 编码(D)，2×2
suppressMessages({
  library(ggplot2); library(dplyr); library(tidyr); library(tibble); library(patchwork)
})

outdir <- "F:/Researching/Peptide epitope/06_Bioinformatics_Submission/figures"
dir.create(outdir, showWarnings = FALSE)

# NPG palette
npg_navy <- "#3C5488FF"; npg_red <- "#E64B35FF"; npg_green <- "#00A087FF"
npg_orange <- "#F39B7FFF"; npg_blue <- "#4DBBD5FF"; npg_purple <- "#B09C85"
npg_grey <- "#999999"
nature_6 <- c(npg_navy, npg_red, npg_green, npg_orange, npg_blue, npg_purple)

save_both <- function(p, name, w = 7.2, h = 4.5, dpi = 300) {
  ggsave(file.path(outdir, paste0(name, ".png")), p, width = w, height = h, dpi = dpi)
  ggsave(file.path(outdir, paste0(name, ".pdf")), p, width = w, height = h, device = cairo_pdf)
  cat("  saved", name, "\n")
}

# ── 架构数据（Table 2 五种子均值±SD；per-class F1 = Table S1 单种子代表值）──
mhcflurry <- tribble(
  ~Model, ~Accuracy, ~SD, ~NB_F1, ~WB_F1, ~SB_F1,
  "MHCflurry 2.2.1", 100.0, 0.0, 1.000, 1.000, 1.000,
  "CNN",            91.5,  0.8, 0.968, 0.872, 0.902,
  "Deep FFN",       90.6,  1.2, 0.962, 0.873, 0.900,
  "FFN (Nielsen)",  89.8,  1.1, 0.968, 0.866, 0.886,
  "LSTM",           89.7,  0.9, 0.965, 0.872, 0.904,
  "ResNet",         87.6,  1.8, 0.964, 0.882, 0.903,
  "Random Forest",  79.7,  0.4, 0.925, 0.702, 0.775
) %>% mutate(Model = factor(Model, levels = rev(c(
  "MHCflurry 2.2.1", "CNN", "Deep FFN", "FFN (Nielsen)", "LSTM", "ResNet", "Random Forest"))))
nature_7 <- c("grey60", nature_6)

# ── Panel A: 架构 ──
pA <- ggplot(mhcflurry, aes(x = Accuracy, y = Model, fill = Model)) +
  geom_col(width = 0.6, alpha = 0.9) +
  geom_errorbarh(aes(xmin = Accuracy - SD, xmax = Accuracy + SD),
                 height = 0.18, linewidth = 0.5, color = "gray25",
                 data = ~ filter(.x, Model != "MHCflurry 2.2.1")) +
  geom_text(aes(label = ifelse(Model == "MHCflurry 2.2.1",
                               "100.0%\u2020", sprintf("%.1f%%", Accuracy))),
            hjust = -0.15, size = 3.0, fontface = "bold") +
  scale_fill_manual(values = setNames(nature_7, levels(mhcflurry$Model)), guide = "none") +
  labs(
       subtitle = "MHCflurry labels, 5-seed mean \u00b1 SD",
       x = "Accuracy (%)", y = NULL) +
  xlim(0, 130) +  # headroom so the "100.0%†" label renders complete
  theme_minimal(base_size = 9.5) +
  theme(plot.title = element_text(face = "bold", size = 10.5),
        plot.subtitle = element_text(size = 7.5, color = "grey35"),
        panel.grid.major.y = element_blank())

# ── Panel B: per-class F1 (Deep FFN) ──
deep_f1 <- mhcflurry %>% filter(Model == "Deep FFN") %>%
  select(NB_F1, WB_F1, SB_F1) %>%
  pivot_longer(everything(), names_to = "Class", values_to = "F1") %>%
  mutate(Class = factor(Class, levels = c("SB_F1", "WB_F1", "NB_F1"),
                        labels = c("Strong\nbinder", "Weak\nbinder", "Non\nbinder")))
pB <- ggplot(deep_f1, aes(x = Class, y = F1, fill = Class)) +
  geom_col(width = 0.5, alpha = 0.9) +
  geom_text(aes(label = sprintf("%.3f", F1)), vjust = -0.5, size = 3.4, fontface = "bold") +
  scale_fill_manual(values = c(npg_red, npg_orange, npg_navy), guide = "none") +
  labs(
       subtitle = "Weak-binder class is the bottleneck",
       y = "F1 score", x = NULL) +
  ylim(0, 1.05) +
  theme_minimal(base_size = 9.5) +
  theme(plot.title = element_text(face = "bold", size = 10.5),
        plot.subtitle = element_text(size = 7.5, color = "grey35"))

# ── Panel C: 标签源 ──
label_df <- tribble(~Label_Source, ~Accuracy,
  "MHCflurry 2.2.1", 90.6, "PSSM (biophysics)", 82.6, "Random (i.i.d.)", 34.5
) %>% mutate(Label_Source = factor(Label_Source, levels = rev(c("MHCflurry 2.2.1", "PSSM (biophysics)", "Random (i.i.d.)"))))
pC <- ggplot(label_df, aes(x = Accuracy, y = Label_Source, fill = Label_Source)) +
  geom_col(width = 0.5, alpha = 0.9) +
  geom_text(aes(label = sprintf("%.1f%%", Accuracy)), hjust = -0.15, size = 3.2, fontface = "bold") +
  scale_fill_manual(values = c(npg_navy, npg_red, "grey60"), guide = "none") +
  labs(
       subtitle = "PSSM on a separate pool",
       x = "Accuracy (%)", y = NULL) +
  xlim(0, 110) +  # headroom: the 90.6% label clipped at 100
  theme_minimal(base_size = 9.5) +
  theme(plot.title = element_text(face = "bold", size = 10.5),
        plot.subtitle = element_text(size = 7.5, color = "grey35"),
        panel.grid.major.y = element_blank())

# ── Panel D: 编码 ──
esm_data <- tribble(~Encoding, ~Accuracy, ~Type, ~Label,
  "BLOSUM62 (baseline)", 92.1, "Baseline", "92.1% (CV)",
  "ESM-2 t33 (650M) per-position", 92.4, "Per-position", "92.4% (CV)",
  "ESM-2 t6 mean-pooled", 65.9, "Pooled", "65.9%",
  "ESM-2 t12 per-position + L2", 91.5, "Per-position", "91.5%",
  "ESM-2 t12 per-position", 90.9, "Per-position", "90.9%",
  "ESM-2 t6 per-position", 93.3, "Per-position", "93.3% (82.2% CV)"
) %>% mutate(
  Encoding = factor(Encoding, levels = rev(c(
    "ESM-2 t6 per-position", "ESM-2 t12 per-position", "ESM-2 t12 per-position + L2",
    "ESM-2 t33 (650M) per-position", "ESM-2 t6 mean-pooled", "BLOSUM62 (baseline)"))),
  Type = factor(Type, levels = c("Baseline", "Per-position", "Pooled")))
pD <- ggplot(esm_data, aes(x = Accuracy, y = Encoding, fill = Type)) +
  geom_col(width = 0.5, alpha = 0.9) +
  geom_text(aes(label = Label), hjust = -0.12, size = 2.7, fontface = "bold") +
  scale_fill_manual(values = c("Baseline" = npg_grey, "Per-position" = npg_navy, "Pooled" = npg_red)) +
  labs(
       subtitle = "CV: t6 overfits; 650M matches BLOSUM62",
       x = "Accuracy (%)", y = NULL, fill = NULL) +
  xlim(0, 178) +  # headroom: long CV labels otherwise clip at the canvas edge
  theme_minimal(base_size = 9.5) +
  theme(plot.title = element_text(face = "bold", size = 10.5),
        plot.subtitle = element_text(size = 7.5, color = "grey35"),
        panel.grid.major.y = element_blank(), legend.position = "bottom",
        legend.text = element_text(size = 7.5), legend.key.size = unit(0.35, "cm"))

# ── 合成 2×2 ──
fig1 <- (pA | pC) / (pB | pD) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 13))
save_both(fig1, "Figure1_benchmark_setup", w = 7.2, h = 7.2)
cat("✓ Beautified Figure1_benchmark_setup done\n")
