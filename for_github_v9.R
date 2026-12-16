# ==============================================================================
# PURPLE MARTIN TISSUE TROPISM: DATA ANALYSIS & VISUALIZATION
# ==============================================================================

# Load required packages
library(tidyverse)
library(lme4)         # Mixed-effects models
library(emmeans)      # Post-hoc pairwise comparisons
library(lmerTest)     # p-values for lme4 models
library(performance)  # Model diagnostics
library(corrplot)     # Correlation heatmaps
library(multcompView) # Significance letter extraction
library(multcomp)
library(patchwork)    # Plot assembly

set.seed(20251102)    # geom_jitter in Figures 1 and 2 is random without this


# ==============================================================================
# FIGURE PALETTE — light teal / gold (colorblind-safe) with Lavender integration
# ==============================================================================

pal_age    <- c("asy" = "#2B9E9E", "sy" = "#D4A017")   # box fills
pal_age_pt <- c("asy" = "#1B7C7C", "sy" = "#8F6C0F")   # jittered points

# Updated Figure 2 palette to match the lavender theme
pal_cat    <- c("Whole Body"     = "#F2E6EB", 
                "Organs (Avg)"   = "#D7C0CC", 
                "Feathers (Avg)" = "#906C7E")
pal_cat_pt <- c("Whole Body"     = "#5E4352", 
                "Organs (Avg)"   = "#5E4352", 
                "Feathers (Avg)" = "#5E4352") # Darker shade for contrast

# Shared base theme
theme_pm <- function(base_size = 11) {
  theme_classic(base_size = base_size) +
    theme(
      axis.text        = element_text(face = "plain", color = "black"),
      axis.title       = element_text(face = "plain"),
      legend.text      = element_text(face = "plain"),
      axis.line        = element_line(linewidth = 0.4, color = "black"),
      axis.ticks       = element_line(linewidth = 0.3, color = "black"),
      strip.background = element_blank(),
      strip.text       = element_text(face = "plain", size = 10)
    )
}


# ==============================================================================
# 1. DATA IMPORT & PREPARATION
# ==============================================================================

setwd("/Users/victoriawiley/Library/CloudStorage/Dropbox/Documents/_PhD/Manuscripts/_submitted/2_Chapter 2 - tissue tropism/env tox and chem/final_submission_dec2026/figures")

# Load primary tissue data (testes excluded from current analyses)
df <- read.csv("/Users/victoriawiley/Library/CloudStorage/Dropbox/Documents/_PhD/Research/ch2_tissue_tropism/analysis/reanalysis_nov2026/all_data_wide_uncorrected.csv") %>%
  dplyr::select(-testes_ug_g)

df_feathers <- read.csv("/Users/victoriawiley/Library/CloudStorage/Dropbox/Documents/_PhD/Research/ch2_tissue_tropism/analysis/reanalysis_nov2026/feather_data_uncorrected.csv")

# Convert tissue data to long format for modeling
df_long <- df %>%
  dplyr::select(bird_id, sex, age, ends_with("_ug_g")) %>%
  pivot_longer(
    cols = ends_with("_ug_g"),
    names_to = "tissue_type",
    values_to = "hg_conc"
  ) %>%
  filter(!is.na(hg_conc)) %>%
  mutate(tissue_type = str_replace(tissue_type, "_ug_g", ""))


# ==============================================================================
# 2. ASSUMPTION CHECKS (NORMALITY & VARIANCE)
# ==============================================================================

# Global raw data model for diagnostics
model_global_raw <- lmer(hg_conc ~ tissue_type * age + (1 | bird_id), data = df_long)
check_model(model_global_raw)

# Formal statistical tests for assumptions
print("--- SHAPIRO-WILK TEST (RAW) ---")
print(shapiro.test(resid(model_global_raw)))

print("--- BARTLETT'S TEST (TISSUE ONLY) ---")
print(bartlett.test(hg_conc ~ tissue_type, data = df_long))

print("--- BARTLETT'S TEST (TISSUE x AGE) ---")
print(bartlett.test(hg_conc ~ interaction(tissue_type, age), data = df_long))

# Log10-transformation assessment
df_long <- df_long %>%
  mutate(log_hg = log10(hg_conc))

model_global_log <- lmer(log_hg ~ tissue_type * age + (1 | bird_id), data = df_long)

print("--- SHAPIRO-WILK TEST (LOG-TRANSFORMED) ---")
print(shapiro.test(resid(model_global_log)))

print("--- BARTLETT'S TEST (LOG-TRANSFORMED) ---")
print(bartlett.test(log_hg ~ tissue_type, data = df_long))


# ==============================================================================
# 3. DEMOGRAPHIC EFFECTS (AGE & SEX)
# ==============================================================================

# 3A. Internal Tissues
model_organs <- lmer(hg_conc ~ tissue_type * age + tissue_type * sex + (1 | bird_id),
                     data = df_long)
anova(model_organs)

print("--- Age Comparisons within Internal Tissues ---")
summary(emmeans(model_organs, pairwise ~ age | tissue_type, adjust = "tukey")$contrasts)

print("--- Sex Comparisons within Internal Tissues ---")
summary(emmeans(model_organs, pairwise ~ sex | tissue_type, adjust = "tukey")$contrasts)

# 3B. External Tissues (Feathers)
df_feathers_long <- df_feathers %>%
  dplyr::select(bird_id, sex, age, rr, rl, crown, pr, pl, dorsal, breast) %>%
  pivot_longer(
    cols = c(rr, rl, crown, pr, pl, dorsal, breast),
    names_to = "feather_type",
    values_to = "hg_conc"
  ) %>%
  filter(!is.na(hg_conc))

model_feathers <- lmer(hg_conc ~ feather_type * age + feather_type * sex + (1 | bird_id),
                       data = df_feathers_long)
anova(model_feathers)

print("--- Age Comparisons within Feathers ---")
summary(emmeans(model_feathers, pairwise ~ age | feather_type, adjust = "tukey")$contrasts)

print("--- Sex Comparisons within Feathers ---")
summary(emmeans(model_feathers, pairwise ~ sex | feather_type, adjust = "tukey")$contrasts)


# ==============================================================================
# 4. TISSUE TROPISM COMPARISONS -- FIGURE 1
# ==============================================================================

# Define and apply consistent tissue ordering
tissue_order <- c("wb", "gi", "pec", "gas", "brain", "heart", "lung", "liver")
df_long <- df_long %>%
  mutate(tissue_type = factor(tissue_type, levels = tissue_order))

# Ensure age factor levels match strictly for position dodging
df_long$age <- factor(df_long$age, levels = c("asy", "sy"))

df_asy <- df_long %>% filter(age == "asy")
df_sy  <- df_long %>% filter(age == "sy")

model_asy <- lmer(hg_conc ~ tissue_type + (1 | bird_id), data = df_asy)
model_sy  <- lmer(hg_conc ~ tissue_type + (1 | bird_id), data = df_sy)

# Post-hoc letters 
cld_tissue <- bind_rows(
  multcomp::cld(emmeans(model_asy, ~ tissue_type), alpha = 0.05,
                Letters = letters, adjust = "tukey") %>%
    as.data.frame() %>% mutate(age = "asy"),
  multcomp::cld(emmeans(model_sy,  ~ tissue_type), alpha = 0.05,
                Letters = letters, adjust = "tukey") %>%
    as.data.frame() %>% mutate(age = "sy")
) %>%
  mutate(
    .group = str_squish(.group),
    age    = factor(age, levels = c("asy", "sy"))
  )

max_vals_tissue <- df_long %>%
  group_by(tissue_type, age) %>%
  summarize(max_hg = max(hg_conc, na.rm = TRUE), .groups = 'drop')

cld_tissue_plot <- left_join(cld_tissue, max_vals_tissue, by = c("tissue_type", "age"))

# Constant vertical offsets (data units) so every tissue's label sits the same
# distance above its box; a multiplicative offset crowds the low tissues.
lab_gap  <- 0.040 * diff(range(df_long$hg_conc, na.rm = TRUE))
star_gap <- 0.095 * diff(range(df_long$hg_conc, na.rm = TRUE))

# Asterisks derived from the model rather than hard-coded, so they cannot go stale.
age_tab <- as.data.frame(
    summary(emmeans(model_organs, pairwise ~ age | tissue_type,
                    adjust = "tukey")$contrasts)) %>%
  mutate(stars = case_when(p.value < 0.001 ~ "***", p.value < 0.01 ~ "**",
                           p.value < 0.05  ~ "*",   TRUE ~ "")) %>%
  filter(stars != "")

sig_asterisk <- df_long %>%
  filter(tissue_type %in% age_tab$tissue_type) %>%
  group_by(tissue_type) %>%
  summarize(y_position = max(hg_conc, na.rm = TRUE) + star_gap, .groups = "drop") %>%
  left_join(age_tab %>% dplyr::select(tissue_type, label = stars), by = "tissue_type")

# Build Figure 1
fig1 <- ggplot(df_long, aes(x = tissue_type, y = hg_conc, fill = age)) +
  geom_boxplot(alpha = 0.6, outlier.shape = NA, linewidth = 0.35,
               position = position_dodge(width = 0.8)) +
  geom_jitter(aes(color = age), alpha = 0.55, size = 0.5,
              position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.8)) +
  geom_text(data = cld_tissue_plot,
            aes(x = tissue_type, y = max_hg + lab_gap, label = .group, group = age),
            position = position_dodge(width = 0.8),
            inherit.aes = FALSE, size = 3.0, color = "gray20") +
  geom_text(data = sig_asterisk,
            aes(x = tissue_type, y = y_position, label = label),
            inherit.aes = FALSE, size = 4) +
  scale_fill_manual(values = pal_age, labels = c("asy" = "Adult", "sy" = "Subadult")) +
  scale_color_manual(values = pal_age_pt, labels = c("asy" = "Adult", "sy" = "Subadult")) +
  scale_x_discrete(labels = c("wb" = "Whole body", "gi" = "GI tract", "pec" = "Pectoralis",
                              "gas" = "Gastrocnemius", "brain" = "Brain", "heart" = "Heart",
                              "lung" = "Lung", "liver" = "Liver")) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.20))) +
  theme_pm(base_size = 11) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "top",
    legend.title = element_blank(),
    panel.grid.major.y = element_line(linewidth = 0.2, color = "gray92")
  ) +
  labs(x = "Tissue", y = "THg concentration (μg/g dry wt)")

# Reset graphics drivers if a background PDF device crashed previously
graphics.off()

# Print to screen and save
print(fig1)
ggsave("Figure1_uncorrected.pdf", plot = fig1, width = 6.9, height = 5, units = "in", device = cairo_pdf)


# ==============================================================================
# 5. VIOLIN PLOT: WHOLE BODY VS ORGANS VS FEATHERS  --  FIGURE 2
# ==============================================================================

# Merge organ and feather data
df_merged <- df %>%
  dplyr::select(bird_id, ends_with("_ug_g")) %>%
  inner_join(df_feathers, by = "bird_id")

# Calculate aggregate category metrics
sophisticated_data <- df_merged %>%
  rowwise() %>%
  mutate(
    `Feathers (Avg)` = mean(c_across(c(rr, rl, crown, pr, pl, dorsal, breast)), na.rm = TRUE),
    `Organs (Avg)`   = mean(c_across(c(brain_ug_g, liver_ug_g, lung_ug_g, pec_ug_g,
                                       heart_ug_g, gi_ug_g, gas_ug_g)), na.rm = TRUE),
    `Whole Body`     = wb_ug_g
  ) %>%
  ungroup() %>%
  dplyr::select(bird_id, `Whole Body`, `Organs (Avg)`, `Feathers (Avg)`) %>%
  pivot_longer(cols = c(`Whole Body`, `Organs (Avg)`, `Feathers (Avg)`),
               names_to = "Tissue_Type",
               values_to = "Hg") %>%
  filter(!is.na(Hg)) %>%
  mutate(Tissue_Type = factor(Tissue_Type,
                              levels = c("Whole Body", "Organs (Avg)", "Feathers (Avg)")))

# Build Aggregate Violin Plot
fig2 <- ggplot(sophisticated_data, aes(x = Tissue_Type, y = Hg)) +
  geom_violin(aes(fill = Tissue_Type), alpha = 0.6, trim = FALSE,
              color = "gray30", linewidth = 0.4) +
  geom_jitter(aes(color = Tissue_Type), width = 0.12, alpha = 0.55, size = 0.5) +
  geom_boxplot(width = 0.1, fill = "white", color = "gray20",
               outlier.shape = NA, alpha = 0.9, linewidth = 0.4) +
  
  scale_fill_manual(values = pal_cat) +
  scale_color_manual(values = pal_cat_pt) +
  scale_x_discrete(labels = c("Whole Body"     = "Whole body",
                              "Organs (Avg)"   = "Organs (Avg)",
                              "Feathers (Avg)" = "Feathers (Avg)")) +
  
  theme_pm(base_size = 11) +
  theme(
    legend.position = "none",
    panel.grid.major.y = element_line(linewidth = 0.2, color = "gray92"),
    axis.title.x = element_text(margin = margin(t = 8))
  ) +
  labs(x = "Tissue", y = "THg concentration (μg/g dry wt)")

print(fig2)

ggsave("Figure2_uncorrected.pdf", plot = fig2, width = 5.5, height = 4.5,
       units = "in", device = cairo_pdf)


# ==============================================================================
# 6. LINEAR REGRESSION: ORGANS VS WHOLE BODY  --  FIGURE 3
# ==============================================================================

# Format data for regression
df_reg <- df %>%
  dplyr::select(bird_id, sex, age, wb_ug_g, ends_with("_ug_g")) %>%
  pivot_longer(
    cols = ends_with("_ug_g") & !wb_ug_g,
    names_to = "organ_type",
    values_to = "organ_hg"
  ) %>%
  mutate(organ_type = str_replace(organ_type, "_ug_g", "")) %>%
  filter(!is.na(organ_hg) & !is.na(wb_ug_g)) %>%
  mutate(organ_type = recode(organ_type,
                             "gi" = "GI tract",
                             "pec" = "Pectoralis",
                             "gas" = "Gastrocnemius",
                             "brain" = "Brain",
                             "heart" = "Heart",
                             "lung" = "Lung",
                             "liver" = "Liver"
  ))

# Calculate regression statistics
reg_labels <- df_reg %>%
  group_by(organ_type) %>%
  summarize(
    r_squared = summary(lm(wb_ug_g ~ organ_hg))$r.squared,
    p_value   = summary(lm(wb_ug_g ~ organ_hg))$coefficients[2, 4],
    .groups = "drop"
  ) %>%
  mutate(
    p_format   = if_else(p_value < 0.001, "italic(p) < 0.001",
                         sprintf("italic(p) == %.3f", p_value)),
    plot_label = sprintf("atop(italic(R)^2 == %.2f, %s)", r_squared, p_format)
  ) %>%
  arrange(desc(r_squared))

# Set factor levels to order facets by R-squared (largest to smallest)
ordered_organs <- reg_labels$organ_type
df_reg$organ_type     <- factor(df_reg$organ_type,     levels = ordered_organs)
reg_labels$organ_type <- factor(reg_labels$organ_type, levels = ordered_organs)

# Define terrain color palette for the 7 organs 
# (sampling from n=9 avoids the invisible off-white at the end of the spectrum)
pal_terrain <- setNames(terrain.colors(9)[1:7], ordered_organs)

p_top <- ggplot(df_reg %>% filter(organ_type %in% ordered_organs[1:3]),
                aes(x = organ_hg, y = wb_ug_g)) +
  geom_point(alpha = 0.6, color = "black", size = 0.8, shape = 16) +
  geom_smooth(aes(color = organ_type, fill = organ_type), method = "lm", linewidth = 0.6, alpha = 0.25) +
  scale_color_manual(values = pal_terrain) +
  scale_fill_manual(values = pal_terrain) +
  facet_wrap(~ organ_type, ncol = 3) +
  geom_text(
    data = reg_labels %>% filter(organ_type %in% ordered_organs[1:3]),
    aes(x = Inf, y = Inf, label = sprintf("italic(R)^2 == %.2f", r_squared)),
    hjust = 1.1, vjust = 1.3, size = 3.4, color = "gray20",
    parse = TRUE, inherit.aes = FALSE
  ) +
  geom_text(
    data = reg_labels %>% filter(organ_type %in% ordered_organs[1:3]),
    aes(x = Inf, y = Inf, label = p_format),
    hjust = 1.1, vjust = 2.9, size = 3.4, color = "gray20",
    parse = TRUE, inherit.aes = FALSE
  ) +
  coord_cartesian(xlim = c(0, 2.0), ylim = c(0, 1.0)) +
  theme_pm(base_size = 11) +
  theme(
    panel.grid.major   = element_line(linewidth = 0.2, color = "gray92"),
    panel.border       = element_rect(color = "gray80", fill = NA, linewidth = 0.5),
    strip.text         = element_text(size = 11),
    axis.line          = element_blank(),
    axis.line.x        = element_blank(),
    axis.line.x.bottom = element_blank(),
    axis.line.x.top    = element_blank(),
    axis.line.y        = element_blank(),
    axis.line.y.left   = element_blank(),
    axis.line.y.right  = element_blank(),
    axis.title.x  = element_blank(),
    axis.text.x   = element_blank(),
    axis.ticks.x  = element_blank(),
    axis.title.y  = element_blank(),
    panel.spacing = unit(1, "lines"),
    legend.position = "none"
  ) +
  labs(y = NULL)

p_bottom <- ggplot(df_reg %>% filter(organ_type %in% ordered_organs[4:7]),
                   aes(x = organ_hg, y = wb_ug_g)) +
  geom_point(alpha = 0.6, color = "black", size = 0.8, shape = 16) +
  geom_smooth(aes(color = organ_type, fill = organ_type), method = "lm", linewidth = 0.6, alpha = 0.25) +
  scale_color_manual(values = pal_terrain) +
  scale_fill_manual(values = pal_terrain) +
  facet_wrap(~ organ_type, ncol = 4) +
  geom_text(
    data = reg_labels %>% filter(organ_type %in% ordered_organs[4:7]),
    aes(x = Inf, y = Inf, label = sprintf("italic(R)^2 == %.2f", r_squared)),
    hjust = 1.1, vjust = 1.3, size = 3.4, color = "gray20",
    parse = TRUE, inherit.aes = FALSE
  ) +
  geom_text(
    data = reg_labels %>% filter(organ_type %in% ordered_organs[4:7]),
    aes(x = Inf, y = Inf, label = p_format),
    hjust = 1.1, vjust = 2.9, size = 3.4, color = "gray20",
    parse = TRUE, inherit.aes = FALSE
  ) +
  coord_cartesian(xlim = c(0, 2.0), ylim = c(0, 1.0)) +
  theme_pm(base_size = 11) +
  theme(
    panel.grid.major = element_line(linewidth = 0.2, color = "gray92"),
    panel.border     = element_rect(color = "gray80", fill = NA, linewidth = 0.5),
    strip.text       = element_text(size = 11),
    axis.line        = element_blank(),
    axis.title.x  = element_text(margin = margin(t = 10)),
    axis.title.y  = element_blank(),
    axis.text.x   = element_text(size = 8),
    panel.spacing = unit(1, "lines"),
    legend.position = "none"
  ) +
  labs(
    x = "Organ THg (\u03bcg/g dry wt)",
    y = NULL
  )

global_y_axis <- ggplot() +
  annotate("text", x = 0, y = 0, label = "Whole-body THg (\u03bcg/g dry wt)",
           angle = 90, size = 3.8) +
  theme_void()

plot_grid <- (p_top + plot_spacer() + plot_layout(widths = c(3, 1))) / p_bottom
fig3 <- global_y_axis + plot_grid + plot_layout(widths = c(0.03, 1))

print(fig3)
ggsave("Figure3_uncorrected.pdf", plot = fig3, width = 11, height = 6,
       units = "in", device = cairo_pdf)



# ==============================================================================
# 7. CORRELATION HEAT MAP: ORGANS AND FEATHERS  --  FIGURE 4
# ==============================================================================

pal_corr      <- colorRampPalette(c("#2F4B85", "#F8FAFC", "#C1553A"))(200)  # S1/S2 heatmaps
pal_corr_fig4 <- colorRampPalette(c("#F8FAFC", "#C1553A"))(200)             # Fig 4: white at 0 -> red at 1


# Format dataset for correlation matrix
cor_data_final <- df_merged %>%
  dplyr::select(brain_ug_g, heart_ug_g, lung_ug_g, liver_ug_g, gi_ug_g,
                pec_ug_g, gas_ug_g, wb_ug_g,
                pr, pl, rr, rl, crown, dorsal, breast) %>%
  rename(
    Brain = brain_ug_g, Liver = liver_ug_g, Lung = lung_ug_g,
    Heart = heart_ug_g, Pectoralis = pec_ug_g,
    `GI tract` = gi_ug_g, Gastrocnemius = gas_ug_g,
    `Whole body` = wb_ug_g,
    `R. rectrix` = rr, `L. rectrix` = rl, Crown = crown,
    `R. primary` = pr, `L. primary` = pl, Dorsal = dorsal, Breast = breast
  )

# Calculate correlations
res_final <- cor(cor_data_final, method = "pearson", use = "pairwise.complete.obs")

# Matrix of p-values for the same pairs
p_final <- corrplot::cor.mtest(cor_data_final, method = "pearson")$p
diag(p_final) <- 0

# Flat light blue for non-significant cells
pal_ns <- rep("#BFD3E6", 200)

# Split the matrix; NA cells are skipped because na.label = " "
res_sig <- res_final; res_sig[p_final >= 0.05] <- NA
res_ns  <- res_final; res_ns[p_final <  0.05] <- NA

# Arguments shared by both passes
args_common <- list(
  method      = "circle",
  type        = "upper",
  is.corr     = FALSE,
  col.lim     = c(0, 1),
  addCoef.col = "black",
  number.cex  = 0.5,
  diag        = FALSE,
  mar         = c(0, 0, 1, 0),
  na.label    = " "
)

# Significant cells on the red ramp, then non-significant cells overlaid in blue
draw_fig4 <- function() {
  suppressWarnings(do.call(corrplot, c(list(corr = res_sig, col = pal_corr_fig4,
                                            tl.col = "black", tl.srt = 45, tl.cex = 0.7, cl.cex = 0.7), args_common)))
  suppressWarnings(do.call(corrplot, c(list(corr = res_ns, col = pal_ns,
                                            tl.pos = "n", cl.pos = "n", bg = "transparent", add = TRUE), args_common)))
}

# Build Correlation Matrix Plot (screen)
draw_fig4()

# Export as vector PDF
cairo_pdf("Figure4_uncorrected.pdf", width = 6.9, height = 6)
draw_fig4()
dev.off()

# Extract Top Predictors/Proxies
cor_long <- as.data.frame(as.table(res_final))

organs   <- c("Brain", "Liver", "Lung", "Heart", "Pectoralis",
              "GI tract", "Gastrocnemius", "Whole body")
feathers <- c("R. rectrix", "L. rectrix", "Crown", "R. primary",
              "L. primary", "Dorsal", "Breast")

top_proxies <- cor_long %>%
  filter(Var1 %in% organs) %>%
  filter(Var2 %in% feathers) %>%
  arrange(Var1, desc(Freq)) %>%
  group_by(Var1) %>%
  slice_max(Freq, n = 1) %>%
  ungroup() %>%
  rowwise() %>%
  mutate(
    p_value = cor.test(cor_data_final[[as.character(Var1)]],
                       cor_data_final[[as.character(Var2)]],
                       method = "pearson")$p.value
  ) %>%
  ungroup() %>%
  mutate(
    p_format = if_else(p_value < 0.001, "< 0.001", sprintf("%.3f", p_value))
  ) %>%
  dplyr::select(
    `Internal Tissue` = Var1,
    `External Proxy`  = Var2,
    `Pearson r`       = Freq,
    `p-value`         = p_format
  )

print("--- TOP PROXIES (WITH P-VALUES) ---")
print(top_proxies)

# Check exact correlation value for specific pairs
print(round(res_final["Lung", c("R. primary", "L. primary")], 4))

# ==============================================================================
# 8. INDIVIDUAL Z-SCORE HEATMAPS  --  SUPPLEMENTAL FIGURES
# ==============================================================================

# 8A. Internal Organs
ind_plot_data_organs <- df %>%
  dplyr::select(bird_id, age, brain_ug_g, liver_ug_g, lung_ug_g,
                pec_ug_g, heart_ug_g, gi_ug_g, gas_ug_g) %>%
  mutate(across(where(is.numeric), ~as.numeric(scale(.x)))) %>%
  pivot_longer(cols = ends_with("_ug_g"),
               names_to = "tissue",
               values_to = "z_score") %>%
  mutate(tissue = str_replace(tissue, "_ug_g", "")) %>%
  mutate(tissue = recode(tissue,
                         "gi" = "GI Tract",
                         "pec" = "Pectoralis",
                         "gas" = "Gastrocnemius",
                         "brain" = "Brain",
                         "heart" = "Heart",
                         "lung" = "Lung",
                         "liver" = "Liver")) %>%
  drop_na(z_score)

heatmap_data_organs <- ind_plot_data_organs %>%
  group_by(bird_id) %>%
  mutate(total_organ_burden = sum(z_score, na.rm = TRUE)) %>%
  ungroup() %>%
  mutate(bird_id = fct_reorder(as.character(bird_id), total_organ_burden))

figS1 <- ggplot(heatmap_data_organs, aes(x = tissue, y = bird_id, fill = z_score)) +
  geom_tile(color = "white") +
  scale_fill_gradientn(colors = pal_corr, name = "Z-score") +
  theme_minimal(base_size = 10) +
  theme(
    axis.text.x  = element_text(angle = 45, hjust = 1, face = "plain", size = 8, color = "black"),
    axis.text.y  = element_blank(),
    axis.ticks.y = element_blank(),
    axis.title.x = element_text(face = "plain", size = 9, margin = margin(t = 8)),
    axis.title.y = element_text(face = "plain", size = 9, margin = margin(r = 8)),
    legend.title = element_text(face = "plain", size = 9),
    panel.grid   = element_blank()
  ) +
  labs(x = "Organ", y = "Individual bird")

print(figS1)

ggsave("FigureS1.pdf", plot = figS1, width = 4.5, height = 9,
       units = "in", device = cairo_pdf)


# 8B. External Feathers
heatmap_feathers <- df_feathers %>%
  dplyr::select(bird_id, age,
                matches("^(rr|rl|crown|pr|pl|dorsal|breast)$", ignore.case = TRUE)) %>%
  mutate(across(where(is.numeric), ~as.numeric(scale(.x)))) %>%
  pivot_longer(cols = -c(bird_id, age),
               names_to = "feather_type",
               values_to = "z_score") %>%
  mutate(feather_type = str_to_lower(feather_type)) %>%
  mutate(feather_type = recode(feather_type,
                               "rr" = "R. Rectrix",
                               "rl" = "L. Rectrix",
                               "crown" = "Crown",
                               "pr" = "R. Primary",
                               "pl" = "L. Primary",
                               "dorsal" = "Dorsal",
                               "breast" = "Breast")) %>%
  drop_na(z_score)

heatmap_feathers <- heatmap_feathers %>%
  group_by(bird_id) %>%
  mutate(total_feather = sum(z_score, na.rm = TRUE)) %>%
  ungroup() %>%
  mutate(bird_id = fct_reorder(as.character(bird_id), total_feather))

figS2 <- ggplot(heatmap_feathers, aes(x = feather_type, y = bird_id, fill = z_score)) +
  geom_tile(color = "white") +
  scale_fill_gradientn(colors = pal_corr, name = "Z-score") +
  theme_minimal(base_size = 10) +
  theme(
    axis.text.x  = element_text(angle = 45, hjust = 1, face = "plain", size = 8, color = "black"),
    axis.text.y  = element_blank(),
    axis.ticks.y = element_blank(),
    axis.title.x = element_text(face = "plain", size = 9, margin = margin(t = 8)),
    axis.title.y = element_text(face = "plain", size = 9, margin = margin(r = 8)),
    legend.title = element_text(face = "plain", size = 9),
    panel.grid   = element_blank()
  ) +
  labs(x = "Feather", y = "Individual bird")

print(figS2)

ggsave("FigureS2.pdf", plot = figS2, width = 4.5, height = 9,
       units = "in", device = cairo_pdf)


# ==============================================================================
# 9. SUMMARY STATISTICS EXPORT  --  TABLE 1
# ==============================================================================

# Extract CLD letters for summary table
emm_asy <- emmeans(model_asy, ~ tissue_type)
cld_asy <- cld(emm_asy, alpha = 0.05, Letters = letters, adjust = "tukey") %>%
  mutate(Letter = str_squish(.group), age = "asy") %>%
  dplyr::select(tissue_type, age, Letter)

emm_sy <- emmeans(model_sy, ~ tissue_type)
cld_sy <- cld(emm_sy, alpha = 0.05, Letters = letters, adjust = "tukey") %>%
  mutate(Letter = str_squish(.group), age = "sy") %>%
  dplyr::select(tissue_type, age, Letter)

cld_combined <- bind_rows(cld_asy, cld_sy)

# Compile table of means, standard deviations, and min/max ranges
combined_table <- df_long %>%
  group_by(tissue_type, age) %>%
  summarize(
    n = n(),
    Mean = mean(hg_conc, na.rm = TRUE),
    SD   = sd(hg_conc, na.rm = TRUE),
    Min  = min(hg_conc, na.rm = TRUE),
    Max  = max(hg_conc, na.rm = TRUE),
    .groups = 'drop'
  ) %>%
  left_join(cld_combined, by = c("tissue_type", "age")) %>%
  mutate(Letter = replace_na(Letter, "")) %>%
  mutate(
    `THg (ug/g)` = sprintf("%.3f ± %.3f %s", Mean, SD, Letter),
    `min-max`    = sprintf("%.3f – %.3f", Min, Max)
  ) %>%
  dplyr::select(tissue_type, age, n, `THg (ug/g)`, `min-max`) %>%
  pivot_wider(
    id_cols = tissue_type,
    names_from = age,
    values_from = c(n, `THg (ug/g)`, `min-max`)
  ) %>%
  rename(
    `Adult (n)`           = n_asy,
    `Adult THg (ug/g)`    = `THg (ug/g)_asy`,
    `Adult min-max`       = `min-max_asy`,
    `Subadult (n)`        = n_sy,
    `Subadult THg (ug/g)` = `THg (ug/g)_sy`,
    `Subadult min-max`    = `min-max_sy`
  ) %>%
  mutate(tissue_type = recode(tissue_type,
                              "wb" = "Whole Body",
                              "gi" = "GI Tract",
                              "pec" = "Pectoralis",
                              "gas" = "Gastrocnemius",
                              "brain" = "Brain",
                              "heart" = "Heart",
                              "lung" = "Lung",
                              "liver" = "Liver"
  )) %>%
  arrange(factor(tissue_type, levels = c(
    "Whole Body", "GI Tract", "Pectoralis", "Gastrocnemius",
    "Brain", "Heart", "Lung", "Liver"
  ))) %>%
  dplyr::select(
    Tissue = tissue_type,
    `Adult (n)`, `Adult THg (ug/g)`, `Adult min-max`,
    `Subadult (n)`, `Subadult THg (ug/g)`, `Subadult min-max`
  )

print("--- FINAL COMBINED WIDE TABLE ---")
print(combined_table, width = Inf)

write_csv(combined_table, "Table_1_Combined_Tissues_uncorrected.csv")

# Global Min/Max/Mean Summaries
internal_stats <- df_long %>%
  summarize(
    min_ug_g  = min(hg_conc, na.rm = TRUE),
    max_ug_g  = max(hg_conc, na.rm = TRUE),
    mean_ug_g = mean(hg_conc, na.rm = TRUE)
  )

print("--- INTERNAL TISSUE STATS ---")
print(internal_stats)

external_stats <- df_feathers_long %>%
  summarize(
    min_ug_g  = min(hg_conc, na.rm = TRUE),
    max_ug_g  = max(hg_conc, na.rm = TRUE),
    mean_ug_g = mean(hg_conc, na.rm = TRUE)
  )

print("--- EXTERNAL TISSUE STATS ---")
print(external_stats)


# ==============================================================================
# 10. BLOOD-EQUIVALENT CONVERSION  --  TABLE 3
# ==============================================================================

# Convert tissue THg (ug/g dw) to blood-equivalent THg (ug/g ww)
# Equations compiled by Ackerman et al. (2016)
blood_equiv <- df %>%
  left_join(df_feathers, by = "bird_id") %>%
  mutate(
    blood_from_muscle_ww = exp(1.080 * log(pec_ug_g)   - 1.024),
    blood_from_liver_ww  = exp(0.970 * log(liver_ug_g) - 1.929),
    blood_from_breast_ww = exp(0.673 * log(breast)     - 1.673)
  ) %>%
  dplyr::select(bird_id, blood_from_liver_ww, blood_from_muscle_ww, blood_from_breast_ww)

print(blood_equiv)   # n = Inf is a tibble argument; blood_equiv is a data.frame

# Summary statistics and threshold exceedances
blood_summary <- blood_equiv %>%
  pivot_longer(cols = starts_with("blood_from"),
               names_to = "source", values_to = "blood_ww") %>%
  filter(!is.na(blood_ww)) %>%
  group_by(source) %>%
  summarize(
    n      = n(),
    Mean   = mean(blood_ww),
    SD     = sd(blood_ww),
    Median = median(blood_ww),
    Min    = min(blood_ww),
    Max    = max(blood_ww),
    n_0.2  = sum(blood_ww > 0.2), pct_0.2 = 100 * mean(blood_ww > 0.2),
    n_0.3  = sum(blood_ww > 0.3), pct_0.3 = 100 * mean(blood_ww > 0.3),
    n_0.4  = sum(blood_ww > 0.4), pct_0.4 = 100 * mean(blood_ww > 0.4),
    n_0.5  = sum(blood_ww > 0.5), pct_0.5 = 100 * mean(blood_ww > 0.5),
    .groups = "drop"
  )

print("--- BLOOD-EQUIVALENT SUMMARY (Table 3) ---")
print(blood_summary, width = Inf)

write_csv(blood_summary, "Table_3_Blood_Equivalent.csv")


# ==============================================================================
# SESSION INFO (for reproducibility)
# ==============================================================================
sessionInfo()

getwd()

# ==============================================================================
# 11. INDIVIDUAL-LEVEL DATA EXPORT  --  SUPPLEMENTAL TABLE S1
# ==============================================================================

# Whole-bird mass recorded at dissection. metadata.csv carries a UTF-8 BOM, so
# read.csv renames "Bird #" to "X...Bird.." — match columns by pattern, not by
# literal name. as.numeric() also turns bird 43's flagged estimate ("*29.28")
# into NA, which is intended: the sheet notes it was never actually weighed.
# Bird 11 has no mass recorded at all. Both appear blank in the table.
meta <- read.csv("/Users/victoriawiley/Library/CloudStorage/Dropbox/Documents/_PhD/Research/ch2_tissue_tropism/analysis/reanalysis_nov2026/metadata.csv")

body_mass <- tibble(
  bird_id     = suppressWarnings(as.numeric(meta[[grep("Bird",        names(meta))[1]]])),
  body_mass_g = suppressWarnings(as.numeric(meta[[grep("^X?\\.*Mass", names(meta))[1]]]))
) %>%
  filter(!is.na(bird_id))

u <- function(x) paste0(x, " (ug/g dw)")

table_s1 <- df %>%
  dplyr::select(bird_id, age, sex, wb_ug_g, brain_ug_g, heart_ug_g, lung_ug_g,
                liver_ug_g, gi_ug_g, pec_ug_g, gas_ug_g) %>%
  left_join(dplyr::select(df_feathers, bird_id, crown, breast, dorsal, pr, pl, rr, rl),
            by = "bird_id") %>%
  left_join(body_mass, by = "bird_id") %>%
  relocate(body_mass_g, .after = sex) %>%
  mutate(age         = recode(age, "asy" = "Adult", "sy" = "Subadult"),
         body_mass_g = round(body_mass_g, 2),
         across(c(ends_with("_ug_g"), crown, breast, dorsal, pr, pl, rr, rl),
                ~ round(.x, 3))) %>%
  arrange(age, bird_id) %>%
  as_tibble() %>%
  rename(`Bird ID` = bird_id, Age = age, Sex = sex, `Body mass (g)` = body_mass_g,
         !!u("Whole body")    := wb_ug_g,    !!u("Brain")         := brain_ug_g,
         !!u("Heart")         := heart_ug_g, !!u("Lung")          := lung_ug_g,
         !!u("Liver")         := liver_ug_g, !!u("GI tract")      := gi_ug_g,
         !!u("Pectoralis")    := pec_ug_g,   !!u("Gastrocnemius") := gas_ug_g,
         !!u("Crown")         := crown,      !!u("Breast")        := breast,
         !!u("Dorsal")        := dorsal,     !!u("R. primary")    := pr,
         !!u("L. primary")    := pl,         !!u("R. rectrix")    := rr,
         !!u("L. rectrix")    := rl)

cat("Table S1:", nrow(table_s1), "birds |",
    sum(table_s1$Age == "Adult"), "adults,", sum(table_s1$Age == "Subadult"), "subadults | body mass n =",
    sum(!is.na(table_s1$`Body mass (g)`)), "\n")

write_csv(table_s1, "Table_S1_individual_data.csv", na = "")

