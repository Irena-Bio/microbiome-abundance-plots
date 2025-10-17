## ===== 0) Packages =====
req <- c("tidyverse", "readxl", "colorspace")
to_install <- setdiff(req, rownames(installed.packages()))
if (length(to_install)) install.packages(to_install)
library(tidyverse); library(readxl); library(colorspace); library(grid)

## ===== 1) Read family-level table =====
stopifnot(file.exists("family.xlsx"))
fam <- read_excel("family.xlsx")

# Rename: prefer 'Taxonomy' -> 'Family'; else if no 'Family', use first column
if ("Taxonomy" %in% names(fam)) fam <- fam %>% rename(Family = Taxonomy)
if (!"Family" %in% names(fam))  names(fam)[1] <- "Family"

# Drop optional detail column if present
fam <- fam %>% select(-any_of("Tax_detail"))

sample_cols <- setdiff(names(fam), "Family")
fam[sample_cols] <- lapply(fam[sample_cols], function(x) suppressWarnings(as.numeric(x)))

# Detect % vs proportions; convert to proportions if needed
totals <- colSums(fam[sample_cols], na.rm = TRUE)
is_percent <- median(totals, na.rm = TRUE) > 1.5
if (is_percent) fam[sample_cols] <- fam[sample_cols] / 100

## ===== 2) Long format + build your 5 groups from sample names =====
datF <- fam %>%
  pivot_longer(all_of(sample_cols), names_to = "Sample", values_to = "Abundance") %>%
  mutate(
    Family  = if_else(is.na(Family) | Family == "", "Unclassified eukaryote", Family),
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

## ===== 3) Collapse rare families at 1% per group; re-sum =====
threshold <- 0.01  # 1% as a proportion
datF <- datF %>%
  group_by(Group, Family) %>%
  mutate(median_abund = median(Abundance, na.rm = TRUE)) %>%
  ungroup() %>%
  mutate(Family = if_else(median_abund > threshold, Family, "< 1%"))

datF_sum <- datF %>%
  group_by(Sample_short, Group, Family) %>%
  summarise(Abundance = sum(Abundance, na.rm = TRUE), .groups = "drop")

## ===== 4) Order facets and x-axis =====
datF_sum <- datF_sum %>%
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

# Family order by typical abundance
datF_sum$Family <- factor(
  datF_sum$Family,
  levels = datF_sum %>% group_by(Family) %>%
    summarise(med = median(Abundance, na.rm = TRUE), .groups = "drop") %>%
    arrange(desc(med)) %>% pull(Family)
)

## ===== 5) Palette (distinct + darker/lighter alternation) =====
n_fam <- nlevels(datF_sum$Family)
palF <- qualitative_hcl(n = n_fam, palette = "Dark 3", l = 45, c = 85)
idx <- seq_len(n_fam)
palF[idx %% 2 == 0] <- lighten(palF[idx %% 2 == 0], amount = 0.15)
palF[idx %% 2 == 1] <- darken (palF[idx %% 2 == 1], amount = 0.10)
names(palF) <- levels(datF_sum$Family)

## ===== 6) REPLICATE-LEVEL PLOT (faceted; equal bar width/spacing) =====
group_labs <- c(
  "Krka river – water"        = "Krka\nwater",
  "Kupcina river – water"     = "Kupcina\nwater",
  "Kupcina fish farm – water" = "Fish farm\nwater",
  "Krka river – sediment"     = "Krka\nsediment",
  "Kupcina river – sediment"  = "Kupcina\nsediment"
)

p_equal_family <- ggplot(datF_sum, aes(x = Sample_short, y = Abundance, fill = Family)) +
  geom_col(width = 0.9, colour = "white", linewidth = 0.25) +
  labs(x = NULL, y = "% (Eukaryota)") +
  facet_grid(~ Group, scales = "free_x", space = "free_x", drop = FALSE,
             labeller = labeller(Group = group_labs)) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                     expand = expansion(mult = c(0, 0.02))) +
  scale_fill_manual(values = palF,
                    labels = function(x) stringr::str_wrap(x, width = 22)) +
  theme_classic(base_size = 12) +
  theme(
    strip.text.x = element_text(size = 9.5, face = "bold"),
    strip.background = element_blank(),
    panel.spacing.x = unit(0.9, "lines"),
    axis.text.x = element_text(angle = 60, vjust = 1, hjust = 1, size = 8),
    legend.position = "right",
    legend.title  = element_text(size = 9),
    legend.text   = element_text(size = 8),
    legend.key.height = unit(0.35, "cm"),
    legend.key.width  = unit(0.6, "cm"),
    plot.margin   = margin(5.5, 35, 5.5, 5.5)
  ) +
  guides(fill = guide_legend(ncol = 2, byrow = TRUE)) +
  coord_cartesian(clip = "off")

print(p_equal_family)

## ===== 7) FIVE-BAR GROUP SUMMARY (median across 3 reps) =====
datF_grp_med <- datF %>%
  group_by(Group, Family) %>%
  summarise(Abundance = median(Abundance, na.rm = TRUE), .groups = "drop") %>%
  mutate(Family = factor(Family, levels = levels(datF_sum$Family)),
         Group  = factor(Group,  levels = levels(datF_sum$Group)))

p5_family <- ggplot(datF_grp_med, aes(x = Group, y = Abundance, fill = Family)) +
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
  scale_fill_manual(values = palF) +
  labs(x = NULL, y = "% (Eukaryota)") +
  theme_classic(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 10),
    legend.position = "right",
    legend.title  = element_text(size = 9),
    legend.text   = element_text(size = 8),
    legend.key.height = unit(0.35, "cm"),
    legend.key.width  = unit(0.6, "cm"),
    plot.margin   = margin(5.5, 35, 5.5, 5.5)
  ) +
  guides(fill = guide_legend(ncol = 2, byrow = TRUE)) +
  coord_cartesian(clip = "off")

print(p5_family)

## ===== 8) Save figures =====
dir.create("figures", showWarnings = FALSE)
ggsave("figures/Fig_family_composition_replicates.png",
       p_equal_family, width = 260, height = 120, units = "mm", dpi = 600)
ggsave("figures/Fig_family_composition_replicates.tiff",
       p_equal_family, width = 260, height = 120, units = "mm", dpi = 600, compression = "lzw")
ggsave("figures/Fig_family_composition_replicates.pdf",
       p_equal_family, width = 260/25.4, height = 120/25.4)

ggsave("figures/Fig_family_composition_GROUPS_only.png",
       p5_family, width = 170, height = 120, units = "mm", dpi = 600)
ggsave("figures/Fig_family_composition_GROUPS_only.tiff",
       p5_family, width = 170, height = 120, units = "mm", dpi = 600, compression = "lzw")
ggsave("figures/Fig_family_composition_GROUPS_only.pdf",
       p5_family, width = 170/25.4, height = 120/25.4)
