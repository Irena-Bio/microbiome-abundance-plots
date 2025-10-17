## ===== Top 20 Species — replicate-level + 5-bar summary =====
## Put this in species_top20_script.R and Source it

## 0) Packages
req <- c("tidyverse", "readxl", "colorspace")
to_install <- setdiff(req, rownames(installed.packages()))
if (length(to_install)) install.packages(to_install)
library(tidyverse); library(readxl); library(colorspace); library(grid)

## 1) Read species table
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

## 2) Long format + build your 5 groups from sample names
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

## 3) Pick Top-20 species (exclude pre-lumped categories), lump the rest
N_TOP <- 20
lumped_names <- c("other","others","unassigned","unclassified","unknown")

# rank by overall mean abundance, excluding pre-lumped rows
rank_tbl <- datS %>%
  filter(!(stringr::str_to_lower(Species) %in% lumped_names)) %>%
  group_by(Species) %>%
  summarise(mean_abund = mean(Abundance, na.rm = TRUE), .groups = "drop") %>%
  arrange(desc(mean_abund))

top_species <- head(rank_tbl$Species, N_TOP)

datS_top <- datS %>%
  mutate(
    Species_top = case_when(
      Species %in% top_species ~ Species,
      stringr::str_to_lower(Species) %in% lumped_names ~ "Other (not Top 20)",
      TRUE ~ "Other (not Top 20)"
    )
  )

# Sum within Sample/Group after lumping
datS_sum <- datS_top %>%
  group_by(Sample_short, Group, Species_top) %>%
  summarise(Abundance = sum(Abundance, na.rm = TRUE), .groups = "drop")

# Order legend: top species first, remainder last
lev_sp <- c(intersect(top_species, unique(datS_sum$Species_top)), "Other (not Top 20)")
datS_sum$Species_top <- factor(datS_sum$Species_top, levels = lev_sp)


# Sum within Sample/Group after lumping
datS_sum <- datS_top %>%
  group_by(Sample_short, Group, Species_top) %>%
  summarise(Abundance = sum(Abundance, na.rm = TRUE), .groups = "drop")

# Factor orders (facets and x-axis)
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

# Species order in legend: top species (by mean) first, then "Other" last
lev_sp <- c(intersect(top_species, unique(datS_sum$Species_top)), "Other")
datS_sum$Species_top <- factor(datS_sum$Species_top, levels = lev_sp)

## 4) Palette (distinct for top 20; "Other" in grey)
n_levels <- nlevels(datS_sum$Species_top)
n_colors <- n_levels - as.integer("Other" %in% levels(datS_sum$Species_top))
pal <- qualitative_hcl(n = n_colors, palette = "Dark 3", l = 45, c = 85)
# alternate light/dark for separation
idx <- seq_len(length(pal))
pal[idx %% 2 == 0] <- lighten(pal[idx %% 2 == 0], amount = 0.15)
pal[idx %% 2 == 1] <- darken (pal[idx %% 2 == 1], amount = 0.10)

pal_named <- pal
names(pal_named) <- levels(datS_sum$Species_top)[levels(datS_sum$Species_top) != "Other"]
if ("Other" %in% levels(datS_sum$Species_top)) pal_named <- c(pal_named, "Other" = "grey70")

## 5) Replicate-level plot (faceted; equal bar width/spacing)
group_labs <- c(
  "Krka river – water"        = "Krka\nwater",
  "Kupcina river – water"     = "Kupcina\nwater",
  "Kupcina fish farm – water" = "Fish farm\nwater",
  "Krka river – sediment"     = "Krka\nsediment",
  "Kupcina river – sediment"  = "Kupcina\nsediment"
)

p_equal_top20 <- ggplot(datS_sum, aes(x = Sample_short, y = Abundance, fill = Species_top)) +
  geom_col(width = 0.9, colour = "white", linewidth = 0.25) +
  labs(x = NULL, y = "% (Eukaryota)") +
  facet_grid(~ Group, scales = "free_x", space = "free_x", drop = FALSE,
             labeller = labeller(Group = group_labs)) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                     expand = expansion(mult = c(0, 0.02))) +
  scale_fill_manual(values = pal_named,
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

print(p_equal_top20)

## 6) Five-bar group summary (median across replicates), still Top 20 + Other
datS_grp_med <- datS_top %>%
  group_by(Group, Species_top) %>%
  summarise(Abundance = median(Abundance, na.rm = TRUE), .groups = "drop") %>%
  mutate(
    Species_top = factor(Species_top, levels = levels(datS_sum$Species_top)),
    Group = factor(Group, levels = levels(datS_sum$Group))
  )

p5_top20 <- ggplot(datS_grp_med, aes(x = Group, y = Abundance, fill = Species_top)) +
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
  scale_fill_manual(values = pal_named) +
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

print(p5_top20)

## 7) Save figures (600 dpi + vector PDF)
dir.create("figures", showWarnings = FALSE)
ggsave("figures/Fig_species_TOP20_replicates.png",
       p_equal_top20, width = 260, height = 120, units = "mm", dpi = 600)
ggsave("figures/Fig_species_TOP20_replicates.tiff",
       p_equal_top20, width = 260, height = 120, units = "mm", dpi = 600, compression = "lzw")
ggsave("figures/Fig_species_TOP20_replicates.pdf",
       p_equal_top20, width = 260/25.4, height = 120/25.4)

ggsave("figures/Fig_species_TOP20_GROUPS_only.png",
       p5_top20, width = 170, height = 120, units = "mm", dpi = 600)
ggsave("figures/Fig_species_TOP20_GROUPS_only.tiff",
       p5_top20, width = 170, height = 120, units = "mm", dpi = 600, compression = "lzw")
ggsave("figures/Fig_species_TOP20_GROUPS_only.pdf",
       p5_top20, width = 170/25.4, height = 120/25.4)

## ===== (Optional) Want Top 20 *within each group* instead of overall?
## Replace block 3 with this:
# N_TOP <- 20
# datS_top <- datS %>%
#   group_by(Group, Species) %>%
#   summarise(mean_abund = mean(Abundance, na.rm = TRUE), .groups = "drop") %>%
#   group_by(Group) %>%
#   slice_max(mean_abund, n = N_TOP, with_ties = FALSE) %>%
#   ungroup() %>%
#   select(Group, Species) %>%
#   right_join(datS, by = c("Group","Species")) %>%
#   mutate(Species_top = if_else(!is.na(Group), Species, "Other")) %>%
#   select(-Group)  # (you’ll rebuild Group later as in the code above)
