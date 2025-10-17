## ===== 0) Packages =====
req <- c("tidyverse", "readxl", "colorspace")
to_install <- setdiff(req, rownames(installed.packages()))
if (length(to_install)) install.packages(to_install)
library(tidyverse)
library(readxl)
library(colorspace)
library(grid)

## ===== 1) Read class-level table =====
# Assumes: first column is 'Taxonomy' (class names). There may be 'Tax_detail'.
cls <- read_excel("class.xlsx") %>%
  rename(Class = any_of("Taxonomy")) %>%
  select(-any_of("Tax_detail"))

sample_cols <- setdiff(names(cls), "Class")
cls[sample_cols] <- lapply(cls[sample_cols], function(x) suppressWarnings(as.numeric(x)))

# Detect % vs proportions; convert to proportions if needed
totals <- colSums(cls[sample_cols], na.rm = TRUE)
is_percent <- median(totals, na.rm = TRUE) > 1.5
if (is_percent) cls[sample_cols] <- cls[sample_cols] / 100

## ===== 2) Long format + build your 5 groups from sample names =====
datC <- cls %>%
  pivot_longer(all_of(sample_cols), names_to = "Sample", values_to = "Abundance") %>%
  mutate(
    Class  = if_else(is.na(Class) | Class == "", "Unclassified eukaryote", Class),
    SAMP_UP = toupper(Sample),
    Site = case_when(
      str_detect(SAMP_UP, "^KNIN") ~ "Knin",
      str_detect(SAMP_UP, "^KUPC") ~ "Kupc",
      str_detect(SAMP_UP, "^VRAB") ~ "VRAB",
      TRUE ~ "Other"
    ),
    Matrix = if_else(str_detect(SAMP_UP, "(SED$)|(_?S$)"), "Sediment", "Water"),
    Rep    = str_extract(SAMP_UP, "\\d+"),
    Sample_short = case_when(
      Site %in% c("Knin","Kupc") & Matrix == "Water"    ~ paste0(Site, "_", Rep),
      Site %in% c("Knin","Kupc") & Matrix == "Sediment" ~ paste0(Site, "_", Rep, "S"),
      Site == "VRAB"                                    ~ paste0("VRAB_", Rep),
      TRUE ~ Sample
    ),
    Group = case_when(
      Site == "Knin" & Matrix == "Water"    ~ "Krka river – water",
      Site == "Kupc" & Matrix == "Water"    ~ "Kupcina river – water",
      Site == "VRAB"                        ~ "Kupcina fish farm – water",
      Site == "Knin" & Matrix == "Sediment" ~ "Krka river – sediment",
      Site == "Kupc" & Matrix == "Sediment" ~ "Kupcina river – sediment",
      TRUE ~ "Other"
    )
  ) %>%
  filter(Group != "Other")

## ===== 3) Collapse rare classes at 1% per group; re-sum =====
threshold <- 0.01  # 1% as a proportion
datC <- datC %>%
  group_by(Group, Class) %>%
  mutate(median_abund = median(Abundance, na.rm = TRUE)) %>%
  ungroup() %>%
  mutate(Class = if_else(median_abund > threshold, Class, "< 1%"))

datC_sum <- datC %>%
  group_by(Sample_short, Group, Class) %>%
  summarise(Abundance = sum(Abundance, na.rm = TRUE), .groups = "drop")

## ===== 4) Order facets and x-axis =====
datC_sum <- datC_sum %>%
  mutate(
    Group = factor(Group, levels = c("Krka river – water",
                                     "Kupcina river – water",
                                     "Kupcina fish farm – water",
                                     "Krka river – sediment",
                                     "Kupcina river – sediment")),
    Sample_short = factor(Sample_short, levels = c(
      "Knin_1","Knin_2","Knin_3",
      "Kupc_1","Kupc_2","Kupc_3",
      "VRAB_1","VRAB_2","VRAB_3",
      "Knin_1S","Knin_2S","Knin_3S",
      "Kupc_1S","Kupc_2S","Kupc_3S"
    ))
  )

# Class order by typical abundance
datC_sum$Class <- factor(
  datC_sum$Class,
  levels = datC_sum %>% group_by(Class) %>%
    summarise(med = median(Abundance, na.rm = TRUE), .groups = "drop") %>%
    arrange(desc(med)) %>% pull(Class)
)

## ===== 5) Palette (distinct + darker/lighter alternation) =====
n_cls <- nlevels(datC_sum$Class)
palC <- qualitative_hcl(n = n_cls, palette = "Dark 3", l = 45, c = 85)
idx <- seq_len(n_cls)
palC[idx %% 2 == 0] <- lighten(palC[idx %% 2 == 0], amount = 0.15)
palC[idx %% 2 == 1] <- darken (palC[idx %% 2 == 1], amount = 0.10)
names(palC) <- levels(datC_sum$Class)

## ===== 6) REPLICATE-LEVEL PLOT (faceted; equal bar width/spacing) =====
group_labs <- c(
  "Krka river – water"        = "Krka\nwater",
  "Kupcina river – water"     = "Kupcina\nwater",
  "Kupcina fish farm – water" = "Fish farm\nwater",
  "Krka river – sediment"     = "Krka\nsediment",
  "Kupcina river – sediment"  = "Kupcina\nsediment"
)

p_equal_class <- ggplot(datC_sum, aes(x = Sample_short, y = Abundance, fill = Class)) +
  geom_col(width = 0.9, colour = "white", linewidth = 0.25) +
  labs(x = NULL, y = "% (Eukaryota)") +
  facet_grid(~ Group, scales = "free_x", space = "free_x", drop = FALSE,
             labeller = labeller(Group = group_labs)) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                     expand = expansion(mult = c(0, 0.02))) +
  scale_fill_manual(values = palC,
                    labels = function(x) stringr::str_wrap(x, width = 22)) +
  theme_classic(base_size = 12) +
  theme(
    strip.text.x = element_text(size = 9.5, face = "bold"),
    strip.background = element_blank(),
    panel.spacing.x = unit(0.9, "lines"),
    axis.text.x = element_text(angle = 60, vjust = 1, hjust = 1, size = 8),
    legend.position = "right",
    legend.title = element_text(size = 9),
    legend.text  = element_text(size = 8),
    legend.key.height = unit(0.35, "cm"),
    legend.key.width  = unit(0.5, "cm")
  ) +
  guides(fill = guide_legend(ncol = 1, byrow = TRUE))

print(p_equal_class)

## ===== 7) FIVE-BAR GROUP SUMMARY (median across 3 reps) =====
datC_grp_med <- datC %>%
  group_by(Group, Class) %>%
  summarise(Abundance = median(Abundance, na.rm = TRUE), .groups = "drop") %>%
  mutate(Class = factor(Class, levels = levels(datC_sum$Class)),
         Group = factor(Group, levels = levels(datC_sum$Group)))

p5_class <- ggplot(datC_grp_med, aes(x = Group, y = Abundance, fill = Class)) +
  geom_col(width = 0.85, colour = "white", linewidth = 0.3) +
  scale_x_discrete(labels = c(
    "Krka river – water"        = "Krka - water",
    "Kupcina river – water"     = "Kupcina - water",
    "Kupcina fish farm – water" = "Fish farm - water",
    "Krka river – sediment"     = "Krka - sediment",
    "Kupcina river – sediment"  = "Kupcina - sediment"
  )) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                     expand = expansion(mult = c(0, 0.02))) +
  scale_fill_manual(values = palC) +
  labs(x = NULL, y = "% (Eukaryota)") +
  theme_classic(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 10),
    legend.position = "right",
    legend.title = element_text(size = 9),
    legend.text  = element_text(size = 8),
    legend.key.height = unit(0.35, "cm"),
    legend.key.width  = unit(0.5, "cm")
  ) +
  guides(fill = guide_legend(ncol = 1, byrow = TRUE))

print(p5_class)

## ===== 8) Save figures =====
dir.create("figures", showWarnings = FALSE)
ggsave("figures/Fig_class_composition_replicates.png",
       p_equal_class, width = 240, height = 120, units = "mm", dpi = 600)
ggsave("figures/Fig_class_composition_replicates.tiff",
       p_equal_class, width = 240, height = 120, units = "mm", dpi = 600, compression = "lzw")
ggsave("figures/Fig_class_composition_replicates.pdf",
       p_equal_class, width = 240/25.4, height = 120/25.4)

ggsave("figures/Fig_class_composition_GROUPS_only.png",
       p5_class, width = 120, height = 110, units = "mm", dpi = 600)
ggsave("figures/Fig_class_composition_GROUPS_only.tiff",
       p5_class, width = 120, height = 110, units = "mm", dpi = 600, compression = "lzw")
ggsave("figures/Fig_class_composition_GROUPS_only.pdf",
       p5_class, width = 120/25.4, height = 110/25.4)
# apply to the 5-bar plot
p5_class_fixed <- p5_class +
  guides(fill = guide_legend(ncol = 2, byrow = TRUE)) +   # split legend into 2 columns
  coord_cartesian(clip = "off") +                          # allow elements to extend into margin
  theme(
    legend.position   = "right",
    legend.box        = "vertical",
    legend.title      = element_text(size = 9),
    legend.text       = element_text(size = 8),
    legend.key.height = unit(0.35, "cm"),
    legend.key.width  = unit(0.6,  "cm"),
    legend.margin     = margin(2, 2, 2, 2),
    legend.box.margin = margin(0, 10, 0, 0),               # spacing between plot and legend
    plot.margin       = margin(5.5, 35, 5.5, 5.5)          # extra right margin
  )

print(p5_class_fixed)

# wider export to leave room for the legend
ggsave("figures/Fig_class_composition_GROUPS_only.png",
       p5_class_fixed, width = 160, height = 120, units = "mm", dpi = 600)
ggsave("figures/Fig_class_composition_GROUPS_only.tiff",
       p5_class_fixed, width = 160, height = 120, units = "mm", dpi = 600, compression = "lzw")
ggsave("figures/Fig_class_composition_GROUPS_only.pdf",
       p5_class_fixed, width = 160/25.4, height = 120/25.4)

