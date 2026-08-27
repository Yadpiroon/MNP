# =========================
# Boxplot (2 methods) + facets (2 matrices)
# =========================
setwd("C:/Users/Yadpiroon Siri/OneDrive - University of Yamanashi/PhD_1drive/PhD year 1/Oversea program/Overseas2/MNP Analysis")
# Packages
library(tidyverse)
library(scales)
library(tidyverse)
library(ggpubr)
library(ggplot2)
library(readxl)
library(dplyr)
library(stringr)
library(rstatix)
library(readxl)
library(reshape2)
library(cowplot)
library(lubridate)

ConcBxp <- read_excel("ConcBxp.xlsx", col_types = c("text",
                                                    "text", "text", "date", "numeric"))
head(ConcBxp)

ConcBxp

#####1 Virus####
virus <- ConcBxp %>%
  filter(
    Matrix %in% c("Wastewater", "River"),
    Target %in% c("SARS-CoV-2", "InfA", "PMMoV", "Phi6"),
    Method %in% c("Raw", "MNPs"),
    !is.na(Copies_L)
  )

unique(virus$Matrix)
unique(virus$Target)
unique(virus$Method)
sum(is.na(virus$Copies_L))

head(virus)

virus <- virus %>%
  mutate(
    Matrix = factor(Matrix, levels = c("Wastewater", "River")),
    Target = factor(Target, levels = c("SARS-CoV-2", "InfA", "PMMoV", "Phi6")),
    Method = factor(Method, levels = c("Raw", "MNPs"))
  )
virus

stat_results <- virus %>%
  group_by(Matrix, Target) %>%
  filter(n_distinct(Method) == 2) %>%     # ensure both Raw & MNPs exist
  wilcox_test(Copies_L ~ Method) %>%      # Raw vs MNPs
  adjust_pvalue(method = "BH") %>%        # optional multiple-testing correction
  add_significance("p.adj")
stat_results

# ---Plot
# 1) Prepare virus dataframe (clean + factor order)
virus <- virus %>%
  filter(!is.na(Copies_L)) %>%  # safety
  mutate(
    Matrix = factor(Matrix, levels = c("Wastewater", "River")),
    Target = factor(Target, levels = c("SARS-CoV-2", "InfA", "PMMoV", "Phi6")),
    Method = factor(Method, levels = c("Raw", "MNPs"))
  )

# 2) Colors (same as your style)
method_fill <- c("Raw" = "#E64B35", "MNPs" = "#4DBBD5")
method_line <- c("Raw" = "#B33A2B", "MNPs" = "#2B6F86")

# 3) Stats: Raw vs MNPs for each Matrix x Target (Wilcoxon + BH)
stat_df <- virus %>%
  group_by(Matrix, Target) %>%
  filter(n_distinct(Method) == 2) %>%     # ensure both Raw & MNPs exist
  wilcox_test(Copies_L ~ Method) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance("p.adj") %>%
  left_join(
    virus %>%
      group_by(Matrix, Target) %>%
      summarise(y.position = max(Copies_L, na.rm = TRUE) + 0.3, .groups = "drop"),
    by = c("Matrix", "Target")
  )

stat_df <- stat_df %>%
  mutate(
    p.star = case_when(
      p.adj < 0.001 ~ "***",
      p.adj < 0.01  ~ "**",
      p.adj < 0.05  ~ "*",
      TRUE          ~ "ns"
    )
  )

# 4) Plot (uses virus data)
p1 <- ggplot(virus, aes(x = Target, y = Copies_L, fill = Method, color = Method)) +
  facet_wrap(~ Matrix, nrow = 1) +

  # Mean point (shape differs by Method)
  stat_summary(
    fun = mean,
    geom = "point",
    aes(shape = Method),
    size = 4,
    stroke = 1,
    fill = "white",
    position = position_dodge(width = 0.75)
  ) +

  # Mean ± SD error bars
  stat_summary(
    fun.data = mean_sdl,
    fun.args = list(mult = 1),
    geom = "errorbar",
    width = 0.45,
    linewidth = 0.75,
    position = position_dodge(width = 0.75)
  ) +

  geom_jitter(
    position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.75),
    size = 1.0,
    alpha = 0.2
  ) +

  stat_summary(
    fun = mean,
    geom = "point",
    shape = 21,
    size = 2.4,
    stroke = 0.8,
    fill = "white",
    position = position_dodge(width = 0.75),
    show.legend = FALSE
  ) +

  # Stars + bracket line (BH-adjusted)
  stat_pvalue_manual(
    stat_df,
    label = "p.star",
    y.position = "y.position",
    xmin = "Target", xmax = "Target",
    tip.length = 0.01,
    bracket.size = 0.7,
    size = 5,
    hide.ns = TRUE,
    inherit.aes = FALSE
  ) +

  scale_fill_manual(values = method_fill) +
  scale_color_manual(values = method_line) +

  # Since Copies_L is already log10
  scale_y_continuous(
    breaks = seq(0, 12, by = 2),
    limits = c(0, 12),
    expand = expansion(mult = c(0.02, 0.08))
  ) +

  labs(
    x = NULL,
    y = expression(Concentration~(log[10]~copies/L)),
    fill = NULL,
    color = NULL
  ) +

  geom_hline(
    yintercept = 1.5,
    linetype = "dashed",
    color = "red",
    linewidth = 0.8
  ) +

  annotate(
    "text",
    x = Inf,
    y = 1.5,
    label = "LOQ",
    color = "red",
    hjust = 1.1,
    vjust = -0.5,
    size = 4,
    fontface = "bold"
  ) +

  theme_classic(base_size = 14) +
  theme(
    axis.title.x = element_text(color = "black", face = "bold"),
    axis.title.y = element_text(color = "black", face = "bold"),
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", size = 16),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
    legend.position = "top",
    legend.text = element_text(size = 13),
    panel.spacing = unit(1.0, "lines"),
    plot.margin = margin(10, 10, 10, 10)
  ) +
  guides(
    shape = guide_legend(nrow = 1),
    fill  = "none",
    color = "none"
  )

p1
ggsave(file="Fig1.jpeg", p1, width= 190, height = 110, units = "mm", dpi=900)


#####2 Bacteria####
ConcBxp
bacteria <- ConcBxp %>%
  filter(
    Matrix %in% c("Wastewater", "River"),
    Target %in% c("sul1", "pBI143"),
    Method %in% c("MNPs"),
    !is.na(Copies_L)
  )

unique(bacteria$Matrix)
unique(bacteria$Target)
unique(bacteria$Method)
sum(is.na(bacteria$Copies_L))

head(bacteria)

bacteria <- bacteria %>%
  mutate(
    Matrix = factor(Matrix, levels = c("Wastewater", "River")),
    Target = factor(Target, levels = c("sul1", "pBI143")),
    Method = factor(Method, levels = c("Filtration", "MNPs"))
  )
bacteria

stat_resultsb <- bacteria %>%
  group_by(Matrix, Target) %>%
  filter(n_distinct(Method) == 2) %>%     # ensure both Raw & MNPs exist
  wilcox_test(Copies_L ~ Method) %>%      # Raw vs MNPs
  adjust_pvalue(method = "BH") %>%        # optional multiple-testing correction
  add_significance("p.adj")
stat_resultsb

# ---Plot
# 1) Prepare virus dataframe (clean + factor order)
bacteria <- bacteria %>%
  filter(!is.na(Copies_L)) %>%  # safety
  mutate(
    Matrix = factor(Matrix, levels = c("Wastewater", "River")),
    Target = factor(Target, levels = c("sul1", "pBI143")),
    Method = factor(Method, levels = c("Filtration", "MNPs"))
  )

# 2) Colors (same as your style)
method_fill <- c("Filtration" = "#E64B35", "MNPs" = "#4DBBD5")
method_line <- c("Filtration" = "#B33A2B", "MNPs" = "#2B6F86")

# 3) Stats: Raw vs MNPs for each Matrix x Target (Wilcoxon + BH)
stat_df1 <- bacteria %>%
  group_by(Matrix, Target) %>%
  filter(n_distinct(Method) == 2) %>%     # ensure both Raw & MNPs exist
  wilcox_test(Copies_L ~ Method) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance("p.adj") %>%
  left_join(
    bacteria %>%
      group_by(Matrix, Target) %>%
      summarise(y.position = max(Copies_L, na.rm = TRUE) + 0.3, .groups = "drop"),
    by = c("Matrix", "Target")
  )

stat_df1 <- stat_df1 %>%
  mutate(
    p.star = case_when(
      p.adj < 0.001 ~ "***",
      p.adj < 0.01  ~ "***",
      p.adj < 0.05  ~ "***",
      TRUE          ~ "ns"
    )
  )

# 4) Plot (uses bacteria data)
p2 <- ggplot(bacteria, aes(x = Target, y = Copies_L, fill = Method, color = Method)) +
  facet_wrap(~ Matrix, nrow = 1) +

  # Mean point (shape differs by Method)
  stat_summary(
    fun = mean,
    geom = "point",
    aes(shape = Method),
    size = 4,
    stroke = 1,
    fill = "white",
    position = position_dodge(width = 0.75)
  ) +

  # Mean ± SD error bars
  stat_summary(
    fun.data = mean_sdl,
    fun.args = list(mult = 1),
    geom = "errorbar",
    width = 0.45,
    linewidth = 0.75,
    position = position_dodge(width = 0.75)
  ) +

  geom_jitter(
    position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.75),
    size = 1.0,
    alpha = 0.2
  ) +

  stat_summary(
    fun = mean,
    geom = "point",
    shape = 21,
    size = 2.4,
    stroke = 0.8,
    fill = "white",
    position = position_dodge(width = 0.75),
    show.legend = FALSE
  ) +

  # Stars + bracket line (BH-adjusted)
  stat_pvalue_manual(
    stat_df1,
    label = "p.star",
    y.position = "y.position",
    xmin = "Target", xmax = "Target",
    tip.length = 0.01,
    bracket.size = 0.7,
    size = 5,
    hide.ns = TRUE,
    inherit.aes = FALSE
  ) +

  scale_fill_manual(values = method_fill) +
  scale_color_manual(values = method_line) +

  # Since Copies_L is already log10
  scale_y_continuous(
    breaks = seq(0, 12, by = 2),
    limits = c(0, 12),
    expand = expansion(mult = c(0.02, 0.08))
  ) +

  labs(
    x = NULL,
    y = expression(Concentration~(log[10]~copies/L)),
    fill = NULL,
    color = NULL
  ) +

  scale_x_discrete(
    labels = c(
      sul1   = expression(italic("sul1")),
      pBI143 = "pBI143"
    )
  ) +

  theme_classic(base_size = 14) +
  theme(
    axis.title.x = element_text(color = "black", face = "bold"),
    axis.title.y = element_text(color = "black", face = "bold"),
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", size = 16),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
    legend.position = "top",
    legend.text = element_text(size = 13),
    panel.spacing = unit(1.0, "lines"),
    plot.margin = margin(10, 10, 10, 10)
  ) +
  guides(
    shape = guide_legend(nrow = 1),
    fill  = "none",
    color = "none"
  )
p1
p2

# ggsave("Fig_Boxplot_Log10_Raw_vs_MNPs.png", p, width = 9.5, height = 4.2, dpi = 600)

Fig1 <- plot_grid(
  p1,
  p2,
  ncol = 1,
  labels = c("A", "B"),
  label_size = 12)

ggsave(file="Fig1.jpeg", Fig1, width= 190, height = 220, units = "mm", dpi=900)

#### Table 34####
# ── Summary table by Site ─────────────────────────────────────────────────────

library(dplyr)
library(tidyr)
library(openxlsx)

# ── 1) Sample count per site (fill in your actual n per site) ─────────────────
total_n_site <- tibble(
  zone = c("DD", "JJ", "NK", "CN", "PF", "BB", "AS", "TL", "LL", "WK"),
  Total = c(4, 4, 4, 4, 4, 4, 4, 4, 4, 4)   # ← replace with actual n per site
)

# ── 2) Function: summary table by site for one target set ─────────────────────
make_site_table <- function(df, target_set, threshold = 1.4) {
  
  df_long <- df %>%
    filter(!is.na(zone)) %>%
    select(zone, all_of(target_set)) %>%
    pivot_longer(
      cols      = all_of(target_set),
      names_to  = "Target",
      values_to = "Value"
    )
  
  summary_df <- df_long %>%
    group_by(zone, Target) %>%
    summarise(
      Positive_n = sum(Value > threshold, na.rm = TRUE),
      Mean       = mean(Value[Value > threshold], na.rm = TRUE),
      SD         = sd(Value[Value > threshold],   na.rm = TRUE),
      .groups    = "drop"
    ) %>%
    left_join(total_n_site, by = "zone") %>%
    mutate(
      Percent    = round(Positive_n / Total * 100, 0),
      Pos_fmt    = paste0(Positive_n, "/", Total, " (", Percent, "%)"),
      MeanSD     = case_when(
        Positive_n == 0 ~ "ND",
        Positive_n == 1 ~ paste0(round(Mean, 2), " (n=1)"),
        TRUE            ~ paste0(round(Mean, 2), " ± ", round(SD, 2))
      )
    ) %>%
    select(zone, Target, Pos_fmt, MeanSD)
  
  # Wide format: rows = site, columns = target
  wide_pos <- summary_df %>%
    select(zone, Target, Pos_fmt) %>%
    pivot_wider(names_from = Target, values_from = Pos_fmt) %>%
    mutate(Metric = "Positive n/total (%)") %>%
    relocate(zone, Metric)
  
  wide_mean <- summary_df %>%
    select(zone, Target, MeanSD) %>%
    pivot_wider(names_from = Target, values_from = MeanSD) %>%
    mutate(Metric = "Mean ± SD (log10 copies/L)") %>%
    relocate(zone, Metric)
  
  # Interleave: pos row then mean row per site
  result <- bind_rows(wide_pos, wide_mean) %>%
    arrange(zone, Metric)
  
  # Reorder site rows to match zone_order
  zone_order <- c("DD", "JJ", "NK", "CN", "PF", "BB", "AS", "TL", "LL", "WK")
  result <- result %>%
    mutate(zone = factor(zone, levels = zone_order)) %>%
    arrange(zone, desc(Metric)) %>%   # pos row first, then mean row
    mutate(zone = as.character(zone))
  
  return(result)
}

# ── 3) Build tables ───────────────────────────────────────────────────────────
table_virus_site <- make_site_table(dPCR_mnps, virus_set_plot, threshold = 1.4)
table_arg_site   <- make_site_table(dPCR_mnps, arg_set_plot,   threshold = 1.4)

# ── 4) Export to Excel ────────────────────────────────────────────────────────
wb <- createWorkbook()

# --- Virus sheet ---
addWorksheet(wb, "Virus_by_site")
writeData(wb, "Virus_by_site", table_virus_site)

# Style header
headerStyle <- createStyle(
  fontColour = "#FFFFFF", fgFill = "#4472C4",
  halign = "center", textDecoration = "bold",
  border = "Bottom"
)
addStyle(wb, "Virus_by_site", headerStyle,
         rows = 1, cols = 1:ncol(table_virus_site), gridExpand = TRUE)

# Alternate row shading per site (every 2 rows)
for (i in seq(2, nrow(table_virus_site), by = 2)) {
  rowStyle <- createStyle(fgFill = "#DCE6F1")
  addStyle(wb, "Virus_by_site", rowStyle,
           rows = c(i, i + 1), cols = 1:ncol(table_virus_site),
           gridExpand = TRUE, stack = TRUE)
}

setColWidths(wb, "Virus_by_site", cols = 1:ncol(table_virus_site), widths = "auto")

# --- ARG sheet ---
addWorksheet(wb, "ARG_by_site")
writeData(wb, "ARG_by_site", table_arg_site)

addStyle(wb, "ARG_by_site", headerStyle,
         rows = 1, cols = 1:ncol(table_arg_site), gridExpand = TRUE)

for (i in seq(2, nrow(table_arg_site), by = 2)) {
  rowStyle <- createStyle(fgFill = "#DCE6F1")
  addStyle(wb, "ARG_by_site", rowStyle,
           rows = c(i, i + 1), cols = 1:ncol(table_arg_site),
           gridExpand = TRUE, stack = TRUE)
}

setColWidths(wb, "ARG_by_site", cols = 1:ncol(table_arg_site), widths = "auto")

# --- Save ---
saveWorkbook(wb, "Table_by_site.xlsx", overwrite = TRUE)

cat("✔ Table_by_site.xlsx saved successfully\n")

#####3 Short term compare####
head(virus)

datadf <- virus %>%
  filter(
    Matrix == "Wastewater",
    Method == "MNPs",
    Target %in% c("SARS-CoV-2", "InfA"),
    as.Date(Date) %in% as.Date(c(
      "2025-10-06",
      "2025-10-14",
      "2025-10-20",
      "2025-10-27"
    ))
  ) %>%
  mutate(Date = as.Date(Date)) %>%
  group_by(Date, Target) %>%
  summarise(
    Mean_Copies_L = mean(Copies_L, na.rm = TRUE),
    .groups = "drop"
  )
head(datadf)
datadf <- datadf %>%
  tidyr::pivot_wider(
    names_from = Target,
    values_from = Mean_Copies_L
  )
head(datadf)

datadf <- datadf %>%
  mutate(across(where(is.numeric), ~ replace_na(.x, 0)))
head(datadf)

datadf <- datadf %>%
  mutate(
    Flu   = c(8236, 7545, 6289, 3086),
    Covid = c(0, 5, 3, 3)
  )
datadf

graphSARS <- datadf %>%
  mutate(Date = as.Date(Date)) %>%
  arrange(Date)

y_min <- 0
y_max <- 5
flu_max <- max(graphSARS$Covid, na.rm = TRUE)
scale_factor <- (y_max - y_min) / flu_max
LOQ <- 1.5

fp_sars <- ggplot(graphSARS) +
    geom_col(
    aes(x = Date, y = Covid * scale_factor, fill = "SARS-CoV-2 weekly new cases"),
    width = 2, alpha = 0.8
  ) +
  geom_text(
    aes(
      x = Date,
      y = Covid,
      label = Covid
    ),
    vjust = -0.5,
    size = 3.2,
    color = "black"
  ) +

  # Line = SARS-CoV-2 (log10 copies/L)
  geom_line(
    aes(x = Date, y = `SARS-CoV-2`, color = "SARS-CoV-2 concentration", group = 1),
    linewidth = 0.9
  ) +
  geom_point(
    aes(x = Date, y = `SARS-CoV-2`, color = "SARS-CoV-2 concentration"),
    size = 2.4, shape = 21, fill = "white", stroke = 0.8
  ) +

  # LOQ line + label
  geom_hline(yintercept = LOQ, linetype = "dashed", color = "red", linewidth = 0.8) +
  annotate("text", x = max(graphSARS$Date), y = LOQ,
           label = "LOQ", vjust = -0.6, hjust = -1.5,
           color = "red", fontface = "bold", size = 3.5) +

  # X axis: show all 4 dates
  scale_x_date(
    name = "Date",
    breaks = graphSARS$Date,
    date_labels = "%m-%d",
    expand = expansion(mult = c(0.2, 0.2))
  ) +

  scale_y_continuous(
    name = expression("SARS-CoV-2 concentration " * (Log[10] * " copies/L")),
    limits = c(y_min, y_max),
    breaks = seq(0, 6, by = 2),
    expand = expansion(mult = c(0.02, 0.20)),
    sec.axis = sec_axis(
      ~ . / scale_factor,
      name = "SARS-CoV-2 weekly new cases")
  ) +

  # Colors
  scale_fill_manual(values = c("SARS-CoV-2 weekly new cases" = "#349cf7")) +
  scale_color_manual(values = c("SARS-CoV-2 concentration" = "#f76fea")) +

  # Labels / theme
  labs(
    title = "SARS-CoV-2",
    fill = NULL,
    color = NULL
  ) +
  theme_bw() +
  theme(
    axis.title.x = element_text(color = "black", size = 10, face = "bold"),
    axis.title.y = element_text(color = "black", size = 10, face = "bold"),
    axis.text.x  = element_text(color = "black", size = 9),
    axis.text.y  = element_text(color = "black", size = 9),
    legend.title = element_text(color = "black", size = 9, face = "bold", angle = 180),
    legend.position = "top",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6)
  )

fp_sars

graphSARS1 <- datadf %>%
  mutate(Date = as.Date(Date)) %>%
  arrange(Date)

y_min1 <- 0
y_max1 <- 5
flu_max1 <- max(graphSARS1$Flu, na.rm = TRUE)
flu_max1
scale_factor1 <- (y_max1 - y_min1) / flu_max1
LOQ <- 1.5

fp_sars1 <- ggplot(graphSARS1) +
  geom_col(
    aes(x = Date, y = Flu * scale_factor1, fill = "Influenza weekly new cases"),
    width = 2,
    alpha = 0.85
  ) +
  geom_text(
    aes(
      x = Date,
      y = Flu * scale_factor1,
      label = Flu
    ),
    vjust = -0.8,
    size = 3.2,
    color = "black"
  ) +

  geom_line(
    aes(x = Date, y = InfA, color = "InfA concentration", group = 1),
    linewidth = 0.9
  ) +
  geom_point(
    aes(x = Date, y = InfA, color = "InfA concentration"),
    size = 2.4, shape = 21, fill = "white", stroke = 0.8
  ) +

  # LOQ line + label
  geom_hline(yintercept = LOQ, linetype = "dashed", color = "red", linewidth = 0.8) +
  annotate("text", x = max(graphSARS1$Date), y = LOQ,
           label = "LOQ", vjust = -0.6, hjust = -1.5,
           color = "red", fontface = "bold", size = 3.5) +

  # X axis: show all 4 dates
  scale_x_date(
    name = "Date",
    breaks = graphSARS1$Date,
    date_labels = "%m-%d",
    expand = expansion(mult = c(0.2, 0.2))
  ) +

  scale_y_continuous(
    name = expression("InfA concentration " * (Log[10] * " copies/L")),
    limits = c(y_min1, y_max1),
    breaks = seq(0, 6, by = 2),
    expand = expansion(mult = c(0.02, 0.20)),
    sec.axis = sec_axis(
      ~ . / scale_factor1,
      name = "Influenza weekly new cases"
    )
  ) +

  # Colors
  scale_fill_manual(values = c("Influenza weekly new cases" = "#349cf7")) +
  scale_color_manual(values = c("InfA concentration" = "#f76fea")) +

  # Labels / theme
  labs(
    title = "InfA",
    fill = NULL,
    color = NULL
  ) +
  theme_bw() +
  theme(
    axis.title.x = element_blank(),
    axis.title.y = element_text(color = "black", size = 10, face = "bold"),
    axis.text.x  = element_text(color = "black", size = 9),
    axis.text.y  = element_text(color = "black", size = 9),
    legend.title = element_text(color = "black", size = 9, face = "bold", angle = 180),
    legend.position = "top",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6)
  )

fp_sars1


Fig2 <- plot_grid(
  fp_sars1,
  fp_sars,
  ncol = 1,
  labels = c("A", "B"),
  label_size = 12)

ggsave(file="Fig2.jpeg", Fig2, width= 140, height = 200, units = "mm", dpi=900)



#### dPCR Table####
library(dplyr)
library(tidyr)
library(openxlsx)
library(readxl)
library(stringr)
dPCR <- read_excel("dPCR.xlsx", col_types = c("text",
                                              "text", "text", "numeric", "numeric",
                                              "numeric", "numeric", "numeric", "numeric",
                                              "numeric", "numeric", "numeric", "numeric",
                                              "numeric", "numeric", "numeric", "numeric",
                                              "numeric"))
View(dPCR)
dPCR$Name

dPCR <- dPCR %>%
  mutate(
    Name_letter = str_extract(Name, "[A-Za-z]+"),
    Name_number = as.numeric(str_extract(Name, "[0-9]+"))
  )
dPCR$Name_letter

dPCR %>%
  count(Name_letter)

water_quality <- c(
  "Turbidity", "DO", "pH", "Total coliforms", "E. coli"
)
water_quality

arg_set <- c(
  "ampC", "NDM", "vanA", "mcr", "mecA"
)

virus_set <- c(
  "SARS", "InfA", "NoVGI", "NoVGII", "Env"
)
virus_set

dPCR_clean <- dPCR %>%
  mutate(
    # Water quality: NA → 0
    across(all_of(water_quality), ~ replace_na(.x, 0)),

    # ARGs: NA → 1.4
    across(all_of(arg_set), ~ replace_na(.x, 1.4)),

    # Viruses: NA → 1.4
    across(all_of(virus_set), ~ replace_na(.x, 1.4))
  )

colSums(is.na(select(dPCR_clean, all_of(water_quality))))
colSums(is.na(select(dPCR_clean, all_of(arg_set))))
colSums(is.na(select(dPCR_clean, all_of(virus_set))))

dPCR_clean

targets <- c(
  "ampC", "mecA", "vanA", "mcr", "NDM",
  "SARS", "Env", "InfA", "NoVGI", "NoVGII"
)

# 1) Total samples per Matrix
total_n <- tibble(
  Matrix = c("Wastewater", "River"),
  Total  = c(16, 24)
)

# 2) Function to create table for one Type (Filtration)
make_summary_table <- function(df, type_name, threshold = 1.4) {

  df_type <- df %>%
    filter(Type == type_name) %>%
    mutate(Matrix = Site) %>%                       # keep consistent naming
    select(Matrix, all_of(targets)) %>%
    pivot_longer(
      cols = all_of(targets),
      names_to = "Parameter",
      values_to = "Value"
    )

  summary_df <- df_type %>%
    group_by(Matrix, Parameter) %>%
    summarise(
      Positive_n = sum(Value > threshold, na.rm = TRUE),
      Mean = mean(Value[Value > threshold], na.rm = TRUE),
      SD   = sd(Value[Value > threshold], na.rm = TRUE),
      .groups = "drop"
    ) %>%
    left_join(total_n, by = "Matrix") %>%
    mutate(
      Percent = round(Positive_n / Total * 100, 0),
      Pos_fmt = paste0(Positive_n, " (", Percent, ")"),
      MeanSD  = ifelse(
        is.na(Mean),
        "NA",
        paste0(round(Mean, 2), " ± ", round(SD, 2))
      )
    )

  final_table <- summary_df %>%
    select(Matrix, Parameter, Pos_fmt, MeanSD) %>%
    pivot_longer(
      cols = c(Pos_fmt, MeanSD),
      names_to = "Metric",
      values_to = "Value"
    ) %>%
    mutate(
      Metric = recode(
        Metric,
        Pos_fmt = "Positive samples n (%)",
        MeanSD  = "Mean ± SD (log10 copies/L)"
      )
    ) %>%
    pivot_wider(
      names_from = Parameter,
      values_from = Value
    ) %>%
    arrange(Matrix, Metric)

  return(final_table)
}

# 3) Create both tables
table_MNPs <- make_summary_table(dPCR_clean, "MNPs", threshold = 1.4)
table_Filt <- make_summary_table(dPCR_clean, "Filtration", threshold = 1.4)

# 4) Export to Excel (2 sheets)
wb <- createWorkbook()

addWorksheet(wb, "MNPs")
writeData(wb, "MNPs", table_MNPs)

addWorksheet(wb, "Filtration")
writeData(wb, "Filtration", table_Filt)

saveWorkbook(wb, "Table_Targets_ByMethod.xlsx", overwrite = TRUE)

### Each zone table (Positive samples n only) ####
dPCR %>%
  count(Name_letter)
name_freq <- dPCR %>%
  count(Name_letter) %>%
  mutate(
    zone = case_when(
      Name_letter %in% c("PF", "BB") ~ "Culture",
      Name_letter %in% c("AS", "TL") ~ "Com",
      Name_letter %in% c("LL", "WK") ~ "Sub",
      Name_letter %in% c("DD", "JJ", "NK", "CN") ~ Name_letter,
      TRUE ~ NA_character_
    )
  )

name_freq

dPCR <- dPCR %>%
  mutate(
    zone = case_when(
      Name_letter %in% c("PF", "BB") ~ "Culture",
      Name_letter %in% c("AS", "TL") ~ "Com",
      Name_letter %in% c("LL", "WK") ~ "Sub",
      Name_letter %in% c("DD", "JJ", "NK", "CN") ~ Name_letter,
      TRUE ~ NA_character_
    )
  )
dPCR
table(dPCR$zone, useNA = "ifany")

dPCR %>%
  select(zone, all_of(arg_set)) %>%
  filter(!is.na(zone)) %>%
  distinct(zone) %>%
  summarise(n_zone = n())
table(dPCR$zone, useNA = "ifany")
dPCR %>%
  select(zone, all_of(arg_set)) %>%
  filter(!is.na(zone)) %>%
  distinct(zone) %>%
  summarise(n_zone = n())
dPCR %>%
  select(zone, all_of(virus_set)) %>%
  filter(!is.na(zone)) %>%
  distinct(zone) %>%
  summarise(n_zone = n())
dPCR %>%
  filter(!is.na(zone)) %>%
  distinct(zone)
dPCR %>%
  filter(Type == "Filtration", !is.na(zone)) %>%
  select(zone, all_of(arg_set)) %>%   # keeps it explicitly "for ARG set"
  count(zone)

library(dplyr)
library(tidyr)

# 1) Total samples per zone (Filtration only)
total_n_zone <- dPCR %>%
  filter(Type == "Filtration", !is.na(zone)) %>%
  count(zone, name = "Total")

# 2) Long format for ARGs
arg_long <- dPCR %>%
  filter(Type == "Filtration", !is.na(zone)) %>%
  select(zone, all_of(arg_set)) %>%
  pivot_longer(
    cols = all_of(arg_set),
    names_to = "ARG",
    values_to = "Value"
  )

# 3) Count positives per ARG per zone (NOT NA = positive)
arg_pos <- arg_long %>%
  group_by(zone, ARG) %>%
  summarise(
    Positive_n = sum(!is.na(Value)),
    .groups = "drop"
  )

# 4) Join totals and calculate n (%)
arg_zone_n_pct <- arg_pos %>%
  left_join(total_n_zone, by = "zone") %>%
  mutate(
    Percent = round(Positive_n / Total * 100, 0),
    `n (%)` = paste0(Positive_n, " (", Percent, ")")
  ) %>%
  select(zone, ARG, `n (%)`) %>%
  pivot_wider(
    names_from = ARG,
    values_from = `n (%)`
  )

arg_zone_n_pct

write.xlsx(
  arg_zone_n_pct,
  file = "ARG_zone_n_percent_Filtration.xlsx",
  overwrite = TRUE
)

library(dplyr)
library(tidyr)
library(openxlsx)

# 1) Total samples per zone (Filtration only)
total_n_zone <- dPCR %>%
  filter(Type == "Filtration", !is.na(zone)) %>%
  count(zone, name = "Total")

# 2) Long format for VIRUSES
virus_long <- dPCR %>%
  filter(Type == "Filtration", !is.na(zone)) %>%
  select(zone, all_of(virus_set)) %>%
  pivot_longer(
    cols = all_of(virus_set),
    names_to = "Virus",
    values_to = "Value"
  )

# 3) Count positives per VIRUS per zone (NOT NA = positive)
virus_pos <- virus_long %>%
  group_by(zone, Virus) %>%
  summarise(
    Positive_n = sum(!is.na(Value)),
    .groups = "drop"
  )

# 4) Join totals and calculate n (%)
virus_zone_n_pct <- virus_pos %>%
  left_join(total_n_zone, by = "zone") %>%
  mutate(
    Percent = round(Positive_n / Total * 100, 0),
    `n (%)` = paste0(Positive_n, " (", Percent, ")")
  ) %>%
  select(zone, Virus, `n (%)`) %>%
  pivot_wider(
    names_from = Virus,
    values_from = `n (%)`
  )

# View table
virus_zone_n_pct

# 5) Export to Excel
write.xlsx(
  virus_zone_n_pct,
  file = "Virus_zone_n_percent_Filtration.xlsx",
  overwrite = TRUE
)




### std plot####

stddf <- data.frame(
  x = c(
    1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 1e-1,
    1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 1e-1,
    1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 1e-1,
    1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 1e-1,
    1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 1e-1
  ),
  y1 = c(
    0, 0, 1.75, 2.76, 3.81, 5,
    0, 0, 1.54, 2.50, 3.48, 5,
    0, 1.24, 2.23, 3.20, 3.96, 5,
    0, 1.24, 2.16, 3.20, 5, 5,
    0, 0.68, 1.92, 2.96, 5, 5
  ),
  ARG = factor(
    c(
      rep("mecA", 6),
      rep("VanA", 6),
      rep("ndm", 6),
      rep("ampC", 6),
      rep("mcr", 6)
    ),
    levels = c("ampC", "mecA", "VanA", "mcr", "ndm")
  )
)

stddf

library(ggplot2)

x_levels <- c(1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6)

mecA_endpoints <- stddf %>%
  filter(ARG == "mecA", x %in% c(1e-4, 1e-2)) %>%
  arrange(x) %>%
  summarise(
    x_start = first(x),
    y_start = first(y1),
    x_end   = last(x),
    y_end   = last(y1)
  )

van_endpoints <- stddf %>%
  filter(ARG == "VanA", x %in% c(1e-4, 1e-2)) %>%
  arrange(x) %>%
  summarise(
    x_start = first(x),
    y_start = first(y1),
    x_end   = last(x),
    y_end   = last(y1)
  )

ndm_endpoints <- stddf %>%
  filter(ARG == "ndm", x %in% c(1e-5, 1e-2)) %>%
  arrange(x) %>%
  summarise(
    x_start = first(x),
    y_start = first(y1),
    x_end   = last(x),
    y_end   = last(y1)
  )

ampC_endpoints <- stddf %>%
  filter(ARG == "ampC", x %in% c(1e-5, 1e-3)) %>%
  arrange(x) %>%
  summarise(
    x_start = first(x),
    y_start = first(y1),
    x_end   = last(x),
    y_end   = last(y1)
  )

mcr_endpoints <- stddf %>%
  filter(ARG == "mcr", x %in% c(1e-5, 1e-3)) %>%
  arrange(x) %>%
  summarise(
    x_start = first(x),
    y_start = first(y1),
    x_end   = last(x),
    y_end   = last(y1)
  )


mecAgraph <- ggplot(stddf %>% filter(ARG == "mecA"),
       aes(x = factor(x, levels = c(1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6)),
           y = y1)) +
  geom_point(size = 3) +
  geom_segment(
    data = mecA_endpoints,
    aes(
      x = factor(x_start, levels = x_levels),
      y = y_start,
      xend = factor(x_end, levels = x_levels),
      yend = y_end
    ),
    linewidth = 0.4,
    color = "black",
    inherit.aes = FALSE
  ) +
  scale_x_discrete(
    labels = c(
      expression(10^-1),
      expression(10^-2),
      expression(10^-3),
      expression(10^-4),
      expression(10^-5),
      expression(10^-6)
    )
  ) +
  labs(
    title = expression(italic(mecA)),
    x = "Dilution factor",
    y = expression(Concentration~(log[10]~copies/mu*L))
  ) +
  geom_hline(yintercept = 1.63, linetype = "dashed", color = "red", linewidth = 0.6) +
  geom_hline(yintercept = 0.79,    linetype = "dashed",  color = "black", linewidth = 0.6) +
  geom_hline(yintercept = 5,    linetype = "dashed", color = "blue", linewidth = 0.6) +
  annotate("text", x = Inf, y = 1.63, label = "LOD",  color = "red",
           hjust = 1.1, vjust = -0.5, size = 4, fontface = "bold") +
  annotate("text", x = Inf, y = 0.79,    label = "LOB",  color = "black",
           hjust = 1.1, vjust = -1.2, size = 4, fontface = "bold") +
  annotate("text", x = Inf, y = 5,    label = ">ULOQ",color = "blue",
           hjust = 1.1, vjust = 1.2, size = 4, fontface = "bold") +
  theme_bw(base_size = 18)

mecAgraph
ggsave(file="mecAgraph.jpeg", mecAgraph, width= 100, height = 100, units = "mm", dpi=600)


vanAgraph <- ggplot(stddf %>% filter(ARG == "VanA"),
                    aes(x = factor(x, levels = c(1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6)),
                        y = y1)) +
  geom_point(size = 3) +
  geom_segment(
    data = van_endpoints,
    aes(
      x = factor(x_start, levels = x_levels),
      y = y_start,
      xend = factor(x_end, levels = x_levels),
      yend = y_end
    ),
    linewidth = 0.4,
    color = "black",
    inherit.aes = FALSE
  ) +
  scale_x_discrete(
    labels = c(
      expression(10^-1),
      expression(10^-2),
      expression(10^-3),
      expression(10^-4),
      expression(10^-5),
      expression(10^-6)
    )
  ) +
  labs(
    title = expression(italic(vanA)),
    x = "Dilution factor",
    y = expression(Concentration~(log[10]~copies/mu*L))
  ) +
  geom_hline(yintercept = 1.45, linetype = "dashed", color = "red", linewidth = 0.6) +
  geom_hline(yintercept = 0.86,    linetype = "dashed",  color = "black", linewidth = 0.6) +
  geom_hline(yintercept = 5,    linetype = "dashed", color = "blue", linewidth = 0.6) +
  annotate("text", x = Inf, y = 1.45, label = "LOD",  color = "red",
           hjust = 1.1, vjust = -0.5, size = 4, fontface = "bold") +
  annotate("text", x = Inf, y = 0.86,    label = "LOB",  color = "black",
           hjust = 1.1, vjust = -1.2, size = 4, fontface = "bold") +
  annotate("text", x = Inf, y = 5,    label = ">ULOQ",color = "blue",
           hjust = 1.1, vjust = 1.2, size = 4, fontface = "bold") +
  theme_bw(base_size = 18)

vanAgraph
ggsave(file="vanAgraph.jpeg", vanAgraph, width= 100, height = 100, units = "mm", dpi=600)

ndmgraph <- ggplot(stddf %>% filter(ARG == "ndm"),
                    aes(x = factor(x, levels = c(1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6)),
                        y = y1)) +
  geom_point(size = 3) +
  geom_segment(
    data = ndm_endpoints,
    aes(
      x = factor(x_start, levels = x_levels),
      y = y_start,
      xend = factor(x_end, levels = x_levels),
      yend = y_end
    ),
    linewidth = 0.4,
    color = "black",
    inherit.aes = FALSE
  ) +
  scale_x_discrete(
    labels = c(
      expression(10^-1),
      expression(10^-2),
      expression(10^-3),
      expression(10^-4),
      expression(10^-5),
      expression(10^-6)
    )
  ) +
  labs(
    title = expression(italic(bla)[NDM-1]),
    x = "Dilution factor",
    y = expression(Concentration~(log[10]~copies/mu*L))
  ) +
  geom_hline(yintercept = 0.96, linetype = "dashed", color = "red", linewidth = 0.6) +
  geom_hline(yintercept = 0,    linetype = "dashed",  color = "black", linewidth = 0.6) +
  geom_hline(yintercept = 5,    linetype = "dashed", color = "blue", linewidth = 0.6) +
  annotate("text", x = Inf, y = 0.96, label = "LOD",  color = "red",
           hjust = 1.1, vjust = -0.5, size = 4, fontface = "bold") +
  annotate("text", x = Inf, y = 0,    label = "LOB",  color = "black",
           hjust = 1.1, vjust = -1.2, size = 4, fontface = "bold") +
  annotate("text", x = Inf, y = 5,    label = ">ULOQ",color = "blue",
           hjust = 1.1, vjust = 1.2, size = 4, fontface = "bold") +
  theme_bw(base_size = 18)

ndmgraph
ggsave(file="ndmgraph.jpeg", ndmgraph, width= 100, height = 100, units = "mm", dpi=600)


ampCgraph <- ggplot(stddf %>% filter(ARG == "ampC"),
                    aes(x = factor(x, levels = c(1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6)),
                        y = y1)) +
  geom_point(size = 3) +
  geom_segment(
    data = ampC_endpoints,
    aes(
      x = factor(x_start, levels = x_levels),
      y = y_start,
      xend = factor(x_end, levels = x_levels),
      yend = y_end
    ),
    linewidth = 0.4,
    color = "black",
    inherit.aes = FALSE
  ) +
  scale_x_discrete(
    labels = c(
      expression(10^-1),
      expression(10^-2),
      expression(10^-3),
      expression(10^-4),
      expression(10^-5),
      expression(10^-6)
    )
  ) +
  labs(
    title = expression(italic(ampC)),
    x = "Dilution factor",
    y = expression(Concentration~(log[10]~copies/mu*L))
  ) +
  geom_hline(yintercept = 1.08, linetype = "dashed", color = "red", linewidth = 0.6) +
  geom_hline(yintercept = 0,    linetype = "dashed",  color = "black", linewidth = 0.6) +
  geom_hline(yintercept = 5,    linetype = "dashed", color = "blue", linewidth = 0.6) +
  annotate("text", x = Inf, y = 1.08, label = "LOD",  color = "red",
           hjust = 1.1, vjust = -0.5, size = 4, fontface = "bold") +
  annotate("text", x = Inf, y = 0,    label = "LOB",  color = "black",
           hjust = 1.1, vjust = -1.2, size = 4, fontface = "bold") +
  annotate("text", x = Inf, y = 5,    label = ">ULOQ",color = "blue",
           hjust = 1.1, vjust = 1.2, size = 4, fontface = "bold") +
  theme_bw(base_size = 18)

ampCgraph
ggsave(file="ampCgraph.jpeg", ampCgraph, width= 100, height = 100, units = "mm", dpi=600)

mcrgraph <- ggplot(stddf %>% filter(ARG == "mcr"),
                    aes(x = factor(x, levels = c(1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6)),
                        y = y1)) +
  geom_point(size = 3) +
  geom_segment(
    data = mcr_endpoints,
    aes(
      x = factor(x_start, levels = x_levels),
      y = y_start,
      xend = factor(x_end, levels = x_levels),
      yend = y_end
    ),
    linewidth = 0.4,
    color = "black",
    inherit.aes = FALSE
  ) +
  scale_x_discrete(
    labels = c(
      expression(10^-1),
      expression(10^-2),
      expression(10^-3),
      expression(10^-4),
      expression(10^-5),
      expression(10^-6)
    )
  ) +
  labs(
    title = expression(italic(mcr-1)),
    x = "Dilution factor",
    y = expression(Concentration~(log[10]~copies/mu*L))
  ) +
  geom_hline(yintercept = 0.65, linetype = "dashed", color = "red", linewidth = 0.6) +
  geom_hline(yintercept = 0,    linetype = "dashed",  color = "black", linewidth = 0.6) +
  geom_hline(yintercept = 5,    linetype = "dashed", color = "blue", linewidth = 0.6) +
  annotate("text", x = Inf, y = 0.65, label = "LOD",  color = "red",
           hjust = 1.1, vjust = -0.5, size = 4, fontface = "bold") +
  annotate("text", x = Inf, y = 0,    label = "LOB",  color = "black",
           hjust = 1.1, vjust = -1.2, size = 4, fontface = "bold") +
  annotate("text", x = Inf, y = 5,    label = ">ULOQ",color = "blue",
           hjust = 1.1, vjust = 1.2, size = 4, fontface = "bold") +
  theme_bw(base_size = 18)

mcrgraph
ggsave(file="mcrgraph.jpeg", mcrgraph, width= 100, height = 100, units = "mm", dpi=600)

Figstd <- plot_grid(
  mecAgraph,
  vanAgraph,
  ndmgraph,
  ampCgraph,
  mcrgraph,
  ncol = 2,
  labels = c("A", "B", "C", "D", "E"),
  label_size = 16)

ggsave(file="Figstd.jpeg", Figstd, width= 190, height = 240, units = "mm", dpi=600)

#### correlation ####

df_mnps_ww <- dPCR_clean %>%
  filter(Type == "MNPs", Site == "Wastewater") %>%
  select(all_of(c(water_quality, targets)))

sapply(df_mnps_ww, class)
names(df_mnps_ww)[!sapply(df_mnps_ww, is.numeric)]

df_mnps_ww <- dPCR_clean %>%
  filter(Type == "MNPs", Site == "Wastewater") %>%
  select(all_of(c(water_quality, targets))) %>%
  mutate(across(everything(), ~ suppressWarnings(as.numeric(.x))))
df_mnps_ww


cor_pval <- function(mat) {
  mat <- as.data.frame(mat)
  n <- ncol(mat)
  p.mat <- matrix(NA_real_, n, n)
  colnames(p.mat) <- rownames(p.mat) <- colnames(mat)

  for (i in 1:n) {
    for (j in 1:n) {
      x <- mat[[i]]
      y <- mat[[j]]

      # Must be numeric vectors
      if (!is.numeric(x) || !is.numeric(y)) next

      ok <- complete.cases(x, y)

      # Need enough paired data + not constant
      if (sum(ok) >= 3 && sd(x[ok]) > 0 && sd(y[ok]) > 0) {
        test <- suppressWarnings(cor.test(x[ok], y[ok], method = "spearman", exact = FALSE))
        p.mat[i, j] <- test$p.value
      }
    }
  }
  p.mat
}

pval_matrix <- cor_pval(df_mnps_ww)
warnings()

bad_cols <- sapply(df_mnps_ww, function(x) sum(is.na(x)))
sort(bad_cols, decreasing = TRUE)

df_mnps_ww2 <- df_mnps_ww %>%
  select(where(~ sd(.x, na.rm = TRUE) > 0))
cor_matrix  <- cor(df_mnps_ww2, method = "spearman", use = "pairwise.complete.obs")
pval_matrix <- cor_pval(df_mnps_ww2)

sapply(df_mnps_ww, class)
sort(sapply(df_mnps_ww, function(x) sd(x, na.rm=TRUE)))

cor_long <- as.data.frame(cor_matrix) %>%
  tibble::rownames_to_column("Variable1") %>%
  pivot_longer(-Variable1, names_to = "Variable2", values_to = "Spearman_rho")

pval_long <- as.data.frame(pval_matrix) %>%
  tibble::rownames_to_column("Variable1") %>%
  pivot_longer(-Variable1, names_to = "Variable2", values_to = "p_value")

cor_table <- left_join(cor_long, pval_long,
                       by = c("Variable1", "Variable2"))

write.xlsx(
  cor_table,
  file = "Table_Correlation_MNPs_Wastewater.xlsx",
  overwrite = TRUE
)


library(tidyverse)

cor_df <- as.data.frame(cor_matrix) %>%
  rownames_to_column("Var1") %>%
  pivot_longer(
    -Var1,
    names_to = "Var2",
    values_to = "rho"
  ) %>%
  filter(!is.na(rho))   # remove NA (constant variables)

pval_df <- as.data.frame(pval_matrix) %>%
  rownames_to_column("Var1") %>%
  pivot_longer(-Var1, names_to = "Var2", values_to = "pval")

cor_sig <- left_join(cor_df, pval_df, by = c("Var1", "Var2")) %>%
  filter(pval < 0.05)


cor_plot_df <- cor_df %>%
  left_join(pval_df, by = c("Var1", "Var2")) %>%
  mutate(
    Var1 = factor(Var1, levels = colnames(cor_matrix)),
    Var2 = factor(Var2, levels = colnames(cor_matrix))
  ) %>%
  filter(as.integer(Var1) >= as.integer(Var2))   # ← keeps LOWER triangle

cor_plot_df <- cor_plot_df %>%
  mutate(
    signif_star = ifelse(pval < 0.05, "*", "")
  )

ggplot(cor_plot_df, aes(Var1, Var2, fill = rho)) +
  geom_tile(color = "white", linewidth = 0.4) +

  # rho value
  geom_text(
    aes(label = sprintf("%.2f", rho)),
    size = 3
  ) +

  # significance star
  geom_text(
    aes(label = signif_star),
    vjust = -1.1,
    size = 4,
    color = "black",
    fontface = "bold"
  ) +

  scale_fill_gradient2(
    low = "#4575B4",
    mid = "white",
    high = "#D73027",
    midpoint = 0,
    limits = c(-1, 1),
    name = expression(Spearman~rho)
  ) +

  theme_minimal(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    axis.text.y = element_text(size = 10),
    axis.title = element_blank(),
    panel.grid = element_blank()
  )

### conc plot####

dPCR_clean

scattervirus <- dPCR_clean %>%
  filter(
    Site %in% c("Wastewater", "River"),
    Type %in% c("MNPs", "Filtration")
  ) %>%
  select(Site, Type, SARS, InfA, NoVGI, NoVGII)

head(scattervirus)

scattervirus <- scattervirus %>%
  mutate(Number = row_number())

library(dplyr)
library(tidyr)

# 1) Add Number (1..79)
scattervirus2 <- scattervirus %>%
  mutate(Number = row_number())

# 2) Long format: 79 x 4 = 316 rows
A_long <- scattervirus2 %>%
  pivot_longer(
    cols = c(SARS, InfA, NoVGI, NoVGII),
    names_to = "Target",
    values_to = "Value"
  )

# 3) Transpose Type -> columns (MNPs, Filtration)
A_wide <- A_long %>%
  pivot_wider(
    id_cols = c(Number, Site, Target),
    names_from = Type,
    values_from = Value
  )

# check rows
nrow(A_wide)   # should be 316
head(A_wide)

A_low  <- A_wide %>% filter(Number <= 39)
A_high <- A_wide %>% filter(Number >= 40) %>%
  mutate(Number = Number - 39)   # reindex to 1–39

A_paired <- A_low %>%
  left_join(
    A_high,
    by = c("Number", "Site", "Target"),
    suffix = c("_MNPs", "_Fil")
  ) %>%
  transmute(
    PairID = Number,
    Site,
    Target,
    MNPs = coalesce(MNPs_MNPs, MNPs_Fil),
    Filtration = coalesce(Filtration_MNPs, Filtration_Fil)
  )
colSums(is.na(A_paired))
nrow(A_paired)   # should be 39 × 4 = 156 rows
head(A_paired)


plot_df <- A_paired %>%
  filter(Site %in% c("Wastewater", "River")) %>%
  mutate(
    Site = factor(Site, levels = c("Wastewater", "River")),
    Target = factor(Target, levels = c("SARS", "InfA", "NoVGI", "NoVGII"))
  )



p_scatter <- ggplot(plot_df, aes(x = Filtration, y = MNPs)) +
  facet_wrap(~ Site, nrow = 1) +

  geom_abline(
    intercept = 0, slope = 1,
    linetype = "dashed", color = "grey",
    linewidth = 0.8
  ) +

  geom_hline(
    yintercept = 1.4,
    linetype = "dashed",
    color = "red",
    linewidth = 0.8
  ) +
  geom_vline(
    xintercept = 1.4,
    linetype = "dashed",
    color = "red",
    linewidth = 0.8
  ) +

  annotate(
    "text",
    x = 1.3, y = 6,
    label = "LOQ",
    color = "red",
    size = 3.5,
    angle = 90,
    vjust = -0.4
  ) +
  annotate(
    "text",
    x = 5.5, y = 1.6,
    label = "LOQ",
    color = "red",
    size = 3.5,
    hjust = -0.1
  ) +

  geom_point(aes(shape = Target, color = Target),
             size = 2, alpha = 1, stroke = 1) +

  coord_equal() +

  scale_shape_manual(
    values = c(
      "SARS"   = 4,   # X
      "InfA"   = 3,   # +
      "NoVGI"  = 0,   # square outline (no fill issues)
      "NoVGII" = 2    # triangle outline
    )
  ) +

  scale_x_continuous(
    limits = c(0, 6),
    breaks = seq(0, 6, 2),
    expand = expansion(mult = c(0.02, 0.08))
  ) +
  scale_y_continuous(
    limits = c(0, 6),
    breaks = seq(0, 6, 2),
    expand = expansion(mult = c(0.02, 0.08))
  ) +

  labs(
    title = "Viruses",
    x = expression(Filtration~(log[10]~copies/L)),
    y = expression(MNPs~(log[10]~copies/L))
  ) +

  guides(
    color = guide_legend(title = "Gene targets"),
    shape = guide_legend(title = "Gene targets")
  ) +

  theme_classic(base_size = 14) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", size = 16),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
    legend.position = "top",
    legend.text = element_text(size = 12),
    panel.spacing = unit(1.0, "lines"),
    plot.margin = margin(10, 10, 10, 10)
  )

p_scatter

dPCR_clean

scatterarg <- dPCR_clean %>%
  filter(
    Site %in% c("Wastewater", "River"),
    Type %in% c("MNPs", "Filtration")
  ) %>%
  select(Site, Type, ampC, NDM, mcr, vanA)

head(scatterarg)

scatterarg <- scatterarg %>%
  mutate(Number = row_number())


# 1) Add Number (1..79)
scatterarg2 <- scatterarg %>%
  mutate(Number = row_number())

# 2) Long format: 79 x 4 = 316 rows
A_long1 <- scatterarg2 %>%
  pivot_longer(
    cols = c(ampC, NDM, mcr, vanA),
    names_to = "Target",
    values_to = "Value"
  )

# 3) Transpose Type -> columns (MNPs, Filtration)
A_wide1 <- A_long1 %>%
  pivot_wider(
    id_cols = c(Number, Site, Target),
    names_from = Type,
    values_from = Value
  )

# check rows
nrow(A_wide1)   # should be 316
head(A_wide1)

A_low1  <- A_wide1 %>% filter(Number <= 39)
A_high1 <- A_wide1 %>% filter(Number >= 40) %>%
  mutate(Number = Number - 39)   # reindex to 1–39

A_paired1 <- A_low1 %>%
  left_join(
    A_high1,
    by = c("Number", "Site", "Target"),
    suffix = c("_MNPs", "_Fil")
  ) %>%
  transmute(
    PairID = Number,
    Site,
    Target,
    MNPs = coalesce(MNPs_MNPs, MNPs_Fil),
    Filtration = coalesce(Filtration_MNPs, Filtration_Fil)
  )
colSums(is.na(A_paired1))
nrow(A_paired1)   # should be 39 × 4 = 156 rows
head(A_paired1)


plot_df1 <- A_paired1 %>%
  filter(Site %in% c("Wastewater", "River")) %>%
  mutate(
    Site = factor(Site, levels = c("Wastewater", "River")),
    Target = factor(Target, levels = c("ampC", "NDM", "mcr", "vanA"))
  )



p_scatter1 <- ggplot(plot_df1, aes(x = Filtration, y = MNPs)) +
  facet_wrap(~ Site, nrow = 1) +

  geom_abline(
    intercept = 0, slope = 1,
    linetype = "dashed", color = "grey",
    linewidth = 0.8
  ) +

  geom_hline(
    yintercept = 1.4,
    linetype = "dashed",
    color = "red",
    linewidth = 0.8
  ) +
  geom_vline(
    xintercept = 1.4,
    linetype = "dashed",
    color = "red",
    linewidth = 0.8
  ) +

  annotate(
    "text",
    x = 1.3, y = 6,
    label = "LOQ",
    color = "red",
    size = 3.5,
    angle = 90,
    vjust = -0.4
  ) +
  annotate(
    "text",
    x = 5.5, y = 1.6,
    label = "LOQ",
    color = "red",
    size = 3.5,
    hjust = -0.1
  ) +

  geom_point(aes(shape = Target, color = Target),
             size = 2, alpha = 1, stroke = 1) +

  coord_equal() +

  scale_shape_manual(
    values = c(
      "ampC"   = 4,   # X
      "NDM"   = 3,   # +
      "mcr"  = 0,   # square outline (no fill issues)
      "vanA" = 2    # triangle outline
    )
  ) +

  scale_x_continuous(
    limits = c(0, 6),
    breaks = seq(0, 6, 2),
    expand = expansion(mult = c(0.02, 0.08))
  ) +
  scale_y_continuous(
    limits = c(0, 6),
    breaks = seq(0, 6, 2),
    expand = expansion(mult = c(0.02, 0.08))
  ) +

  labs(
    title = "ARGs",
    x = expression(Filtration~(log[10]~copies/L)),
    y = expression(MNPs~(log[10]~copies/L))
  ) +

  guides(
    color = guide_legend(title = "Gene targets"),
    shape = guide_legend(title = "Gene targets")
  ) +

  theme_classic(base_size = 14) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", size = 16),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
    legend.position = "top",
    legend.text = element_text(size = 12),
    panel.spacing = unit(1.0, "lines"),
    plot.margin = margin(10, 10, 10, 10)
  )

p_scatter1



Fig3 <- plot_grid(
  p_scatter,
  p_scatter1,
  ncol = 1,
  labels = c("A", "B"),
  label_size = 12)

ggsave(file="Fig3.jpeg", Fig3, width= 170, height = 240, units = "mm", dpi=900)


#### zone dPCR virus####
library(dplyr)
library(tidyr)
library(ggplot2)
library(scales)
library(cowplot)

# 0) Filter to Filtration ONLY + create zone
dPCR_filt <- dPCR %>%
  filter(Type == "Filtration") %>%
  mutate(
    zone = case_when(
      Name_letter %in% c("PF", "BB") ~ "Cul",
      Name_letter %in% c("AS", "TL") ~ "Com",
      Name_letter %in% c("LL", "WK") ~ "Sub",
      Name_letter %in% c("DD", "JJ", "NK", "CN") ~ Name_letter,
      TRUE ~ NA_character_
    )
  )
View(dPCR_filt)

# Settings
zone_order <- c("DD", "JJ", "NK", "CN", "Cul", "Com", "Sub")

virus_set <- c("SARS", "NoVGII", "NoVGI", "Env", "InfA")
arg_set   <- c("ampC", "mcr", "NDM", "vanA", "mecA")

# Colors
virus_cols <- setNames(hue_pal()(length(virus_set)), virus_set)
arg_cols   <- setNames(hue_pal()(length(arg_set)),   arg_set)

# p_zone: Viruses (Filtration only)
virus <- dPCR_filt %>%
  filter(!is.na(zone)) %>%
  select(zone, all_of(virus_set)) %>%
  pivot_longer(
    cols = all_of(virus_set),
    names_to = "Target",
    values_to = "Copies_L"
  ) %>%
  mutate(
    zone   = factor(zone, levels = zone_order),
    Target = factor(Target, levels = virus_set)
  )
virus
virus <- virus %>%
  mutate(Copies_L = coalesce(Copies_L, 1.4))
virus

p_zone <- ggplot(virus, aes(x = zone, y = Copies_L, fill = Target, color = Target)) +
  stat_summary(
    fun = mean,
    geom = "point",
    aes(shape = Target),
    size = 4,
    stroke = 1,
    fill = "white",
    position = position_dodge(width = 0.75),
    na.rm = TRUE
  ) +
  stat_summary(
    fun.data = mean_sdl,
    fun.args = list(mult = 1),
    geom = "errorbar",
    width = 0.35,
    linewidth = 0.75,
    position = position_dodge(width = 0.75),
    na.rm = TRUE
  ) +
  stat_summary(
    fun = mean,
    geom = "point",
    shape = 21,
    size = 2.4,
    stroke = 0.8,
    fill = "white",
    position = position_dodge(width = 0.75),
    show.legend = FALSE,
    na.rm = TRUE
  ) +
  scale_y_continuous(
    limits = c(1, 5),
    breaks = seq(0, 8, 1),
    expand = expansion(mult = c(0.01, 0.05))
  ) +
  scale_x_discrete(limits = zone_order) +
  scale_fill_manual(values = virus_cols) +
  scale_color_manual(values = virus_cols) +
  labs(
    title = "Viruses",
    x = "zone",
    y = expression(Concentration~(log[10]~copies/L)),
    fill = NULL,
    color = NULL,
    shape = NULL
  ) +
  geom_hline(yintercept = 1.4, linetype = "dashed", color = "red", linewidth = 0.6) +
  annotate("text", x = 1.0, y = 1.1, label = "<LOD",  color = "red",
           hjust = 1.1, vjust = -0.5, size = 4, fontface = "bold") +
  theme_bw(base_size = 14) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold", hjust = 0.5),
    text = element_text(color = "black"),
    axis.text = element_text(color = "black"),
    axis.title = element_text(color = "black"),
    axis.text.x = element_text(color = "black"),
    legend.text = element_text(color = "black"),
    legend.title = element_text(color = "black")
  )
p_zone

ggsave(
  filename = "p_zonevirus.jpeg",
  plot = p_zone,
  width = 240,
  height = 110,
  units = "mm",
  dpi = 600
)

# p_zone_arg: ARGs (Filtration only)
arg <- dPCR_filt %>%
  filter(!is.na(zone)) %>%
  select(zone, all_of(arg_set)) %>%
  pivot_longer(
    cols = all_of(arg_set),
    names_to = "Target",
    values_to = "Copies_L"
  ) %>%
  mutate(
    zone   = factor(zone, levels = zone_order),
    Target = factor(Target, levels = arg_set)
  )
View(arg)

arg <- arg %>%
  mutate(Copies_L = coalesce(Copies_L, 1.2))
arg

p_zone_arg <- ggplot(arg, aes(x = zone, y = Copies_L, fill = Target, color = Target)) +
  stat_summary(
    fun = mean,
    geom = "point",
    aes(shape = Target),
    size = 4,
    stroke = 1,
    fill = "white",
    position = position_dodge(width = 0.75),
    na.rm = TRUE
  ) +
  stat_summary(
    fun.data = mean_sdl,
    fun.args = list(mult = 1),
    geom = "errorbar",
    width = 0.35,
    linewidth = 0.75,
    position = position_dodge(width = 0.75),
    na.rm = TRUE
  ) +
  stat_summary(
    fun = mean,
    geom = "point",
    shape = 21,
    size = 2.4,
    stroke = 0.8,
    fill = "white",
    position = position_dodge(width = 0.75),
    show.legend = FALSE,
    na.rm = TRUE
  ) +
  scale_y_continuous(
    limits = c(1, 5),
    breaks = seq(0, 8, 1),
    expand = expansion(mult = c(0.01, 0.05))
  ) +
  scale_x_discrete(limits = zone_order) +
  scale_fill_manual(values = arg_cols) +
  scale_color_manual(values = arg_cols) +
  labs(
    title = "ARGs",
    x = "zone",
    y = expression(Concentration~(log[10]~copies/L)),
    fill = NULL,
    color = NULL,
    shape = NULL
  ) +
  geom_hline(yintercept = 1.2, linetype = "dashed", color = "red", linewidth = 0.6) +
  annotate("text", x = 0.9, y = 1.3, label = "<LOD",  color = "red",
           hjust = 1.1, vjust = -0.5, size = 4, fontface = "bold") +
  theme_bw(base_size = 14) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold", hjust = 0.5),
    text = element_text(color = "black"),
    axis.text = element_text(color = "black"),
    axis.title = element_text(color = "black"),
    legend.text = element_text(color = "black"),
    legend.title = element_text(color = "black")
  )
p_zone_arg


ggsave(
  filename = "p_zone_arg.jpeg",
  plot = p_zone_arg,
  width = 240,
  height = 110,
  units = "mm",
  dpi = 600
)


# Combine + export
Figconc <- plot_grid(
  p_zone,
  p_zone_arg,
  ncol = 1,
  labels = c("A", "B"),
  label_size = 14
)

ggsave(
  filename = "Figconc.jpeg",
  plot = Figconc,
  width = 150,
  height = 170,
  units = "mm",
  dpi = 600
)

library(dplyr)

arg_summary <- arg %>%
  group_by(zone, Target) %>%
  summarise(
    n = sum(!is.na(Copies_L)),
    mean = mean(Copies_L, na.rm = TRUE),
    sd = sd(Copies_L, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(Target, zone)

arg_summary

arg_summary_text <- arg_summary %>%
  mutate(`Mean ± SD` = sprintf("%.2f ± %.2f", mean, sd)) %>%
  select(zone, Target, `Mean ± SD`)

arg_summary_text

library(dplyr)

virus_summary <- virus %>%
  group_by(zone, Target) %>%
  summarise(
    n = sum(!is.na(Copies_L)),
    mean = mean(Copies_L, na.rm = TRUE),
    sd = sd(Copies_L, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(Target, zone)

virus_summary

virus_summary_text <- virus_summary %>%
  mutate(`Mean ± SD` = sprintf("%.2f ± %.2f", mean, sd)) %>%
  select(zone, Target, `Mean ± SD`)

virus_summary_text


names(arg)
names(virus)

library(dplyr)
library(rstatix)

run_kw_dunn <- function(df, value_col, group_col = "zone", target_col = "Target",
                        min_groups = 2, min_n_per_group = 1) {

  df2 <- df %>%
    filter(!is.na(.data[[value_col]]), !is.na(.data[[group_col]]), !is.na(.data[[target_col]]))

  eligible <- df2 %>%
    count(.data[[target_col]], .data[[group_col]], name = "n") %>%
    group_by(.data[[target_col]]) %>%
    summarise(n_groups = sum(n >= min_n_per_group), .groups = "drop") %>%
    filter(n_groups >= min_groups) %>%
    pull(.data[[target_col]])

  df_ok <- df2 %>% filter(.data[[target_col]] %in% eligible)

  kw <- df_ok %>%
    group_by(.data[[target_col]]) %>%
    kruskal_test(as.formula(paste(value_col, "~", group_col)))

  dunn <- df_ok %>%
    group_by(.data[[target_col]]) %>%
    dunn_test(as.formula(paste(value_col, "~", group_col)),
              p.adjust.method = "bonferroni")

  excluded <- setdiff(unique(df2[[target_col]]), eligible)

  list(kw = kw, dunn = dunn, eligible_targets = eligible, excluded_targets = excluded)
}

res_arg <- run_kw_dunn(arg, value_col = "Copies_L")
res_arg$kw
res_arg$dunn
res_arg$excluded_targets

res_virus <- run_kw_dunn(virus, value_col = "Copies_L")
res_virus$kw
res_virus$dunn
res_virus$excluded_targets

