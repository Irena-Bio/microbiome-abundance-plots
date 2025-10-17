## ===== 0) Packages =====
req <- c("tidyverse", "readxl", "colorspace")
to_install <- setdiff(req, rownames(installed.packages()))
if (length(to_install)) install.packages(to_install)
library(tidyverse); library(readxl); library(colorspace); library(grid)

## ===== 1) Read species-level table =====
stopifnot(file.exists("species.xlsx"))
sp <- read_excel("species.xlsx")

# Prefer 'Taxonomy' -> 'Species'; else if no 'Species', use first column
if ("Taxonomy" %in% names(sp)) sp <- sp %>% rename(Species = Taxonomy)
if (!"Species" %in% names(sp)) names(sp)[1] <- "Species"

# Drop optional detail column if present
sp <- sp %>% select(-any_of("Tax_detail"))

sample_cols <- setdiff(names(sp), "Species")
sp[sample_cols] <- lapply(sp[sample_cols], function(x) suppressWarnings(as.numeric(x)))

# Detect % vs proportions; convert to proportions if needed
totals <- colSums(sp[sample_cols], na.rm = TRUE)
is_percent <- median(totals, na.rm = TRUE) > 1.5
if (is_percent) sp[sample_cols] <- sp[sample_cols] / 100

## ===== 2) Long format + build your 5 groups from sample names =====
datS <- sp %>%
  pivot_longer(all_of(sample_cols), names_to = "Sample", values_to = "Abundance") %>%
  mutate(
    Species = if_else(is.na(Species) | Species == "", "Unclassified eukaryote", Species),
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

## ===== 3) Collapse rare species at 1% per group; re-sum =====
# Species often have long tails; if the legend is too long, try 0.02 (2%) or 0.05 (5%)
threshold <- 0.01
datS <- datS %>%
  group_by(Group, Species) %>%
  mutate(median_abund = median(Abundance, na.rm = TRUE)) %>%
  ungroup() %>%
  mutate(Species = if_else(median_abund > threshold, Species, "< 1%"))

datS_sum <- datS %>%
  group_by(Sample_short, Group, Species) %>%
  summarise(Abundance = sum(Abundance, na.rm = TRUE), .groups = "drop")

## ===== 4) Order facets and x-axis =====
datS_sum <- datS_sum %>%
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

# Species order by typical abundance
datS_sum$Species <- factor(
  datS_sum$Species,
  levels = datS_sum %>% group_by(Species) %>%
    summarise(med = median(Abundance, na.rm = TRUE), .groups = "drop") %>%
    arrange(desc(med)) %>% pull(Species)
)

## ===== 5) Palette (distinct + darker/lighter alternation) =====
n_sp <- nlevels(datS_sum$Species)
palS <- qualitative_hcl(n = n_sp, palette = "Dark 3", l = 45, c = 85)
idx <- seq_len(n_sp)
palS[idx %% 2 == 0] <- lighten(palS[idx %% 2 == 0], amount = 0.15)
palS[idx %% 2 == 1] <- darken (palS[idx %% 2 == 1], amount = 0.10)
names(palS) <- levels(datS_sum$Species)

## ===== 6) REPLICATE-LEVEL PLOT (faceted; equal bar width/spacing) =====
group_labs <- c(
  "Krka river – water"        = "Krka\nwater",
  "Kupcina river – water"     = "Kupcina\nwater",
  "Kupcina fish farm – water" = "Fish farm\nwater",
  "Krka river – sediment"     = "Krka\nsediment",
  "Kupcina river – sediment"  = "Kupcina\nsediment"
)

p_equal_species <- ggplot(datS_sum, aes(x = Sample_short, y = Abundance, fill = Species)) +
  geom_col(width = 0.9, colour = "white", linewidth = 0.25) +
  labs(x = NULL, y = "% (Eukaryota)") +
  facet_grid(~ Group, scales = "free_x", space = "free_x", drop = FALSE,
             labeller = labeller(Group = group_labs)) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                     expand = expansion(mult = c(0, 0.02))) +
  scale_fill_manual(values = palS,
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

print(p_equal_species)

## ===== 7) FIVE-BAR GROUP SUMMARY (median across 3 reps) =====
datS_grp_med <- datS %>%
  group_by(Group, Species) %>%
  summarise(Abundance = median(Abundance, na.rm = TRUE), .groups = "drop") %>%
  mutate(Species = factor(Species, levels = levels(datS_sum$Species)),
         Group   = factor(Group,   levels = levels(datS_sum$Group)))

p5_species <- ggplot(datS_grp_med, aes(x = Group, y = Abundance, fill = Species)) +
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
  scale_fill_manual(values = palS) +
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

print(p5_species)

## ===== 8) Save figures =====
dir.create("figures", showWarnings = FALSE)
ggsave("figures/Fig_species_composition_replicates.png",
       p_equal_species, width = 260, height = 120, units = "mm", dpi = 600)
ggsave("figures/Fig_species_composition_replicates.tiff",
       p_equal_species, width = 260, height = 120, units = "mm", dpi = 600, compression = "lzw")
ggsave("figures/Fig_species_composition_replicates.pdf",
       p_equal_species, width = 260/25.4, height = 120/25.4)

ggsave("figures/Fig_species_composition_GROUPS_only.png",
       p5_species, width = 170, height = 120, units = "mm", dpi = 600)
ggsave("figures/Fig_species_composition_GROUPS_only.tiff",
       p5_species, width = 170, height = 120, units = "mm", dpi = 600, compression = "lzw")
ggsave("figures/Fig_species_composition_GROUPS_only.pdf",
       p5_species, width = 170/25.4, height = 120/25.4)
