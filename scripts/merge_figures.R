# Figure 1 = Architecture (A) + Per-class F1 (B) + Label-source controls (C) + Unified 5-fold CV Encodings (D), 2x2
suppressMessages({
  library(ggplot2); library(dplyr); library(tidyr); library(tibble); library(patchwork); library(jsonlite)
})

outdir <- "06_Bioinformatics_Submission/figures"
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

# ── Load verified 5-seed results (Table 2 & Table S1) ──
ms <- fromJSON("02_Data/cleaned/multiseed_results.json")
model_order <- c("MHCflurry 2.2.1", "Deep FFN", "LSTM", "CNN", "FFN (Nielsen)", "ResNet", "Random Forest")
mhcflurry <- bind_rows(
  tibble(Model = "MHCflurry 2.2.1", Accuracy = 100.0, SD = 0.0,
         NB_F1 = 1.0, WB_F1 = 1.0, SB_F1 = 1.0, NB_SD = 0, WB_SD = 0, SB_SD = 0),
  lapply(model_order[-1], function(nm) {
    d <- ms[[nm]]
    tibble(Model = nm, Accuracy = d$mean * 100, SD = d$sd * 100,
           NB_F1 = d$nb_f1_mean, WB_F1 = d$wb_f1_mean, SB_F1 = d$sb_f1_mean,
           NB_SD = d$nb_f1_sd, WB_SD = d$wb_f1_sd, SB_SD = d$sb_f1_sd)
  }) %>% bind_rows()
) %>% mutate(Model = factor(Model, levels = rev(model_order)))
nature_7 <- c("grey60", nature_6)

# ── Panel A: Architectures (5-seed mean +/- SD) ──
pA <- ggplot(mhcflurry, aes(x = Accuracy, y = Model, fill = Model)) +
  geom_col(width = 0.6, alpha = 0.9) +
  geom_errorbarh(aes(xmin = Accuracy - SD, xmax = Accuracy + SD),
                 height = 0.18, linewidth = 0.5, color = "gray25",
                 data = ~ filter(.x, Model != "MHCflurry 2.2.1")) +
  geom_text(aes(label = ifelse(Model == "MHCflurry 2.2.1",
                               "100.0%\u2020", sprintf("%.1f%%", Accuracy))),
            hjust = -0.15, size = 3.0, fontface = "bold") +
  scale_fill_manual(values = setNames(nature_7, levels(mhcflurry$Model)), guide = "none") +
  labs(subtitle = "MHCflurry labels, 5-seed mean \u00b1 SD", x = "Accuracy (%)", y = NULL) +
  scale_x_continuous(limits = c(0, 132), breaks = c(0, 25, 50, 75, 100)) +
  theme_minimal(base_size = 9.5) +
  theme(plot.subtitle = element_text(size = 7.5, color = "grey35"),
        panel.grid.major.y = element_blank())

# ── Panel B: Per-class F1 for Deep FFN (5-seed mean +/- SD) ──
df_row <- mhcflurry %>% filter(Model == "Deep FFN")
deep_f1 <- tibble(
  Class = factor(c("Strong\nbinder", "Weak\nbinder", "Non\nbinder"),
                 levels = c("Strong\nbinder", "Weak\nbinder", "Non\nbinder")),
  F1 = c(df_row$SB_F1, df_row$WB_F1, df_row$NB_F1),
  SD = c(df_row$SB_SD, df_row$WB_SD, df_row$NB_SD)
)
pB <- ggplot(deep_f1, aes(x = Class, y = F1, fill = Class)) +
  geom_col(width = 0.5, alpha = 0.9) +
  geom_errorbar(aes(ymin = F1 - SD, ymax = F1 + SD), width = 0.15, linewidth = 0.5, color = "gray25") +
  geom_text(aes(y = F1 + SD + 0.02, label = sprintf("%.3f", F1)), vjust = 0, size = 3.3, fontface = "bold") +
  scale_fill_manual(values = c(npg_red, npg_orange, npg_navy), guide = "none") +
  labs(subtitle = "Deep FFN 5-seed per-class F1", y = "F1 score", x = NULL) +
  ylim(0, 1.08) +
  theme_minimal(base_size = 9.5) +
  theme(plot.subtitle = element_text(size = 7.5, color = "grey35"))

# ── Panel C: Label-source controls (all 3 with 5-seed mean +/- SD) ──
pssm_ms <- fromJSON("02_Data/cleaned/pssm_multiseed_results.json")
label_df <- tribble(~Label_Source, ~Accuracy, ~SD,
  "MHCflurry 2.2.1", df_row$Accuracy, df_row$SD,
  "PSSM (biophysics)", pssm_ms$models$`Deep FFN`$mean * 100, pssm_ms$models$`Deep FFN`$sd * 100,
  "Random (i.i.d.)", 34.5, 1.7
) %>% mutate(Label_Source = factor(Label_Source, levels = rev(c("MHCflurry 2.2.1", "PSSM (biophysics)", "Random (i.i.d.)"))))
pC <- ggplot(label_df, aes(x = Accuracy, y = Label_Source, fill = Label_Source)) +
  geom_col(width = 0.5, alpha = 0.9) +
  geom_errorbarh(aes(xmin = Accuracy - SD, xmax = Accuracy + SD),
                 height = 0.15, linewidth = 0.5, color = "gray25") +
  geom_text(aes(x = Accuracy + SD, label = sprintf("%.1f%%", Accuracy)), hjust = -0.15, size = 3.2, fontface = "bold") +
  scale_fill_manual(values = c("MHCflurry 2.2.1" = npg_navy, "PSSM (biophysics)" = npg_red, "Random (i.i.d.)" = "grey60"), guide = "none") +
  labs(subtitle = "5-seed mean \u00b1 SD (PSSM on 15K pool)", x = "Accuracy (%)", y = NULL) +
  scale_x_continuous(limits = c(0, 118), breaks = c(0, 25, 50, 75, 100)) +
  theme_minimal(base_size = 9.5) +
  theme(plot.subtitle = element_text(size = 7.5, color = "grey35"),
        panel.grid.major.y = element_blank())

# ── Panel D: Unified 5-fold CV encodings (all 6 strategies) ──
cv <- fromJSON("02_Data/cleaned/esm2_cv_unified_summary.json")
enc_spec <- tribble(
  ~Key, ~Encoding, ~Type,
  "BLOSUM62", "BLOSUM62 (180d)", "Baseline",
  "ESM-2 t12 per-pos", "ESM-2 t12 per-pos", "Per-position",
  "ESM-2 t12 + L2", "ESM-2 t12 + L2", "Per-position",
  "ESM-2 t33 (650M) per-pos", "ESM-2 t33 (650M)", "Per-position",
  "ESM-2 t6 per-pos", "ESM-2 t6 per-pos", "Per-position",
  "ESM-2 t6 mean pool", "ESM-2 t6 mean pool", "Pooled"
)
esm_data <- enc_spec %>% rowwise() %>% mutate(
  Accuracy = cv[[Key]]$cv_acc_mean,
  SD = cv[[Key]]$cv_acc_sd,
  Label = sprintf("%.1f \u00b1 %.1f%%", Accuracy, SD)
) %>% ungroup() %>% mutate(
  Encoding = factor(Encoding, levels = rev(enc_spec$Encoding)),
  Type = factor(Type, levels = c("Baseline", "Per-position", "Pooled"))
)
pD <- ggplot(esm_data, aes(x = Accuracy, y = Encoding, fill = Type)) +
  geom_col(width = 0.5, alpha = 0.9) +
  geom_errorbarh(aes(xmin = Accuracy - SD, xmax = Accuracy + SD),
                 height = 0.16, linewidth = 0.5, color = "gray25") +
  geom_text(aes(x = Accuracy + SD, label = Label), hjust = -0.10, size = 2.8, fontface = "bold") +
  scale_fill_manual(values = c("Baseline" = npg_grey, "Per-position" = npg_navy, "Pooled" = npg_red)) +
  labs(subtitle = "Unified 5-fold CV (mean \u00b1 SD)", x = "Accuracy (%)", y = NULL, fill = NULL) +
  scale_x_continuous(limits = c(0, 142), breaks = c(0, 25, 50, 75, 100)) +
  theme_minimal(base_size = 9.5) +
  theme(plot.subtitle = element_text(size = 7.5, color = "grey35"),
        panel.grid.major.y = element_blank(), legend.position = "bottom",
        legend.text = element_text(size = 7.5), legend.key.size = unit(0.35, "cm"))

# ── 2x2 Layout in STRICT citation order: A=Arch, B=Per-class F1, C=Label source, D=Encodings ──
fig1 <- (pA | pB) / (pC | pD) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 13))
save_both(fig1, "Figure1_benchmark_setup", w = 7.2, h = 7.2)
cat("Figure1_benchmark_setup done\n")
