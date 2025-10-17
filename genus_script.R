## ===== 0) Packages =====
req <- c("tidyverse", "readxl", "colorspace")
to_install <- setdiff(req, rownames(installed.packages()))
if (length(to_install)) install.packages(to_install)
library(tidyverse); library(readxl); library(colorspace); library(grid)

## ===== 1) Read genus-level table =====
stopifnot(file.exists("genus.xlsx"))
gen <- read_excel("genus.xlsx")

# Prefer 'Taxonomy' -> 'Genus'; else if no 'Genus', use first column
if ("Taxonomy" %in% names(gen)) gen <- gen %>% rename(Genus = Taxonomy)
if (!"Genus" %in% names(gen))  names(gen)[1] <- "Genus"

# Drop optional detail column if present
gen <- gen %>% select(-any_of("Tax_detail"))

sample_cols <- setdiff(names(gen), "Genus")
gen[sample_cols] <- lapply(gen[sample_cols], function(x) suppressWarnings(as.numeric(x)))

# Detect % vs proportions; convert to proportions if needed
totals <- colSums(gen[sample_cols], na.rm = TRUE)
is_percent <- median(totals, na.rm = TRUE) > 1.5
if (is_percent) gen[sample_cols] <- gen[sample_cols] / 100

## ===== 2) Long format + build your 5 groups from sample names =====
datG <- gen %>%
  pivot_longer(all_of(sample_cols), names_to = "Sample", values_to = "Abundance") %>%
  mutate(
    Genus   = if_else(is.na(Genus) | Genus == "", "Unclassified eukaryote", Genus),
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
  ) %>% filter(Group != "Other")

## ===== 3) Collapse rare genera at 1% per group; re-sum =====
threshold <- 0.01   # set to 0.02 for 2% if legend gets too long
datG <- datG %>%
  group_by(Group, Genus) %>%
  mutate(median_abund = median(Abundance, na.rm = TRUE)) %>%
  ungroup() %>%
  mutate(Genus = if_else(median_abund > threshold, Genus, "< 1%"))

datG_sum <- datG %>%
  group_by(Sample_short, Group, Genus) %>%
  summarise(Abundance = sum(Abundance, na.rm = TRUE), .groups = "drop")

## ===== 4) Order facets and x-axis =====
datG_sum <- datG_sum %>%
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

# Genus order by typical abundance
datG_sum$Genus <- factor(
  datG_sum$Genus,
  levels = datG_sum %>% group_by(Genus) %>%
    summarise(med = median(Abundance, na.rm = TRUE), .groups = "drop") %>%
    arrange(desc(med)) %>% pull(Genus)
)

## ===== 5) Palette (distinct + darker/lighter alternation) =====
n_gen <- nlevels(datG_sum$Genus)
palG <- qualitative_hcl(n = n_gen, palette = "Dark 3", l = 45, c = 85)
idx <- seq_len(n_gen)
palG[idx %% 2 == 0] <- lighten(palG[idx %% 2 == 0], amount = 0.15)
palG[idx %% 2 == 1] <- darken (palG[idx %% 2 == 1], amount = 0.10)
names(palG) <- levels(datG_sum$Genus)

## ===== 6) REPLICATE-LEVEL PLOT (faceted; equal bar width/spacing) =====
group_labs <- c(
  "Krka river – water"        = "Krka\nwater",
  "Kupcina river – water"     = "Kupcina\nwater",
  "Kupcina fish farm – water" = "Fish farm\nwater",
  "Krka river – sediment"     = "Krka\nsediment",
  "Kupcina river – sediment"  = "Kupcina\nsediment"
)

p_equal_genus <- ggplot(datG_sum, aes(x = Sample_short, y = Abundance, fill = Genus)) +
  geom_col(width = 0.9, colour = "white", linewidth = 0.25) +
  labs(x = NULL, y = "% (Eukaryota)") +
  facet_grid(~ Group, scales = "free_x", space = "free_x", drop = FALSE,
             labeller = labeller(Group = group_labs)) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                     expand = expansion(mult = c(0, 0.02))) +
  scale_fill_manual(values = palG,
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

print(p_equal_genus)

## ===== 7) FIVE-BAR GROUP SUMMARY (median across 3 reps) =====
datG_grp_med <- datG %>%
  group_by(Group, Genus) %>%
  summarise(Abundance = median(Abundance, na.rm = TRUE), .groups = "drop") %>%
  mutate(Genus = factor(Genus, levels = levels(datG_sum$Genus)),
         Group = factor(Group, levels = levels(datG_sum$Group)))

p5_genus <- ggplot(datG_grp_med, aes(x = Group, y = Abundance, fill = Genus)) +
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
  scale_fill_manual(values = palG) +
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

print(p5_genus)

## ===== 8) Save figures =====
dir.create("figures", showWarnings = FALSE)
ggsave("figures/Fig_genus_composition_replicates.png",
       p_equal_genus, width = 260, height = 120, units = "mm", dpi = 600)
ggsave("figures/Fig_genus_composition_replicates.tiff",
       p_equal_genus, width = 260, height = 120, units = "mm", dpi = 600, compression = "lzw")
ggsave("figures/Fig_genus_composition_replicates.pdf",
       p_equal_genus, width = 260/25.4, height = 120/25.4)

ggsave("figures/Fig_genus_composition_GROUPS_only.png",
       p5_genus, width = 170, height = 120, units = "mm", dpi = 600)
ggsave("figures/Fig_genus_composition_GROUPS_only.tiff",
       p5_genus, width = 170, height = 120, units = "mm", dpi = 600, compression = "lzw")
ggsave("figures/Fig_genus_composition_GROUPS_only.pdf",
       p5_genus, width = 170/25.4, height = 120/25.4)
