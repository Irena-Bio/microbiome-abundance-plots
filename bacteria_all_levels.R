## ===== bacteria_all_levels.R =====
## Builds replicate-level and 5-group barplots for:
## Phylum, Class, Order, Family, Genus, Species (bacteria)

## Packages
req <- c("tidyverse", "readxl", "colorspace", "rlang", "grid")
to_install <- setdiff(req, rownames(installed.packages()))
if (length(to_install)) install.packages(to_install)
library(tidyverse); library(readxl); library(colorspace); library(rlang); library(grid)

## Helper: find a file regardless of capitalization / small name variants
find_file <- function(primary, alt = character()) {
  cands <- unique(c(primary, alt))
  # try exact first
  for (f in cands) if (file.exists(f)) return(f)
  # then case-insensitive search
  rx <- paste0("^", gsub("\\.", "\\\\.", cands), "$", collapse = "|")
  hits <- list.files(pattern = rx, ignore.case = TRUE)
  if (length(hits)) return(hits[1])
  return(NA_character_)
}

## Helper: build sample groups (same rules you used before)
.build_groups <- function(df_long) {
  df_long %>%
    mutate(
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
}

## Main worker: read a level table and make both plots
run_bacteria_level <- function(file, level_name,
                               y_label = "% (Bacteria)",
                               rare_threshold = 0.01,
                               out_prefix = NULL) {
  f <- find_file(file)
  if (is.na(f)) stop("File not found: ", file, call. = FALSE)
  if (is.null(out_prefix)) out_prefix <- tools::file_path_sans_ext(basename(f))
  
  tab <- read_excel(f)
  
  ## Make sure taxonomy column is named as requested (level_name)
  if ("Taxonomy" %in% names(tab)) names(tab)[names(tab) == "Taxonomy"] <- level_name
  if (!(level_name %in% names(tab))) names(tab)[1] <- level_name
  
  tab <- tab %>% select(-any_of("Tax_detail")) # optional column
  
  sample_cols <- setdiff(names(tab), level_name)
  tab[sample_cols] <- lapply(tab[sample_cols], function(x) suppressWarnings(as.numeric(x)))
  
  ## Detect 0–100 vs 0–1 and scale to proportions if needed
  totals <- colSums(tab[sample_cols], na.rm = TRUE)
  is_percent <- median(totals, na.rm = TRUE) > 1.5
  if (is_percent) tab[sample_cols] <- tab[sample_cols] / 100
  # If you ever pass raw counts, convert here instead:
  # tab[sample_cols] <- sweep(tab[sample_cols], 2, colSums(tab[sample_cols], na.rm = TRUE), "/")
  
  ## Long + groups
  dat <- tab %>%
    pivot_longer(all_of(sample_cols), names_to = "Sample", values_to = "Abundance") %>%
    mutate(!!level_name := if_else(is.na(.data[[level_name]]) | .data[[level_name]] == "",
                                   "Unclassified prokaryote", .data[[level_name]])) %>%
    .build_groups()
  
  ## Lump rare taxa within each group (by median abundance)
  dat <- dat %>%
    group_by(Group, !!sym(level_name)) %>%
    mutate(median_abund = median(Abundance, na.rm = TRUE)) %>%
    ungroup() %>%
    mutate(!!level_name := if_else(median_abund > rare_threshold,
                                   .data[[level_name]], "< 1%"))
  
  ## Sum within sample
  dat_sum <- dat %>%
    group_by(Sample_short, Group, !!sym(level_name)) %>%
    summarise(Abundance = sum(Abundance, na.rm = TRUE), .groups = "drop") %>%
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
  
  ## Legend order by typical abundance
  lev_tax <- dat_sum %>%
    group_by(!!sym(level_name)) %>%
    summarise(med = median(Abundance, na.rm = TRUE), .groups = "drop") %>%
    arrange(desc(med)) %>% pull(!!sym(level_name))
  dat_sum[[level_name]] <- factor(dat_sum[[level_name]], levels = lev_tax)
  
  ## Palette (valid colorspace palettes: "Pastel 1","Dark 2","Dark 3","Set 2","Set 3","Warm","Cold","Harmonic","Dynamic")
  pal <- tryCatch(
    qualitative_hcl(n = nlevels(dat_sum[[level_name]]), palette = "Dark 3", l = 45, c = 85),
    error = function(e) qualitative_hcl(n = nlevels(dat_sum[[level_name]]), palette = "Set 3", l = 55, c = 80)
  )
  idx <- seq_along(pal)
  pal[idx %% 2 == 0] <- lighten(pal[idx %% 2 == 0], amount = 0.15)
  pal[idx %% 2 == 1] <- darken (pal[idx %% 2 == 1], amount = 0.10)
  names(pal) <- levels(dat_sum[[level_name]])
  
  ## Facet labels
  group_labs <- c(
    "Krka river – water"        = "Krka\nwater",
    "Kupcina river – water"     = "Kupcina\nwater",
    "Kupcina fish farm – water" = "Fish farm\nwater",
    "Krka river – sediment"     = "Krka\nsediment",
    "Kupcina river – sediment"  = "Kupcina\nsediment"
  )
  
  ## Replicate-level plot
  p_reps <- ggplot(dat_sum, aes(x = Sample_short, y = Abundance, fill = !!sym(level_name))) +
    geom_col(width = 0.9, colour = "white", linewidth = 0.25) +
    labs(x = NULL, y = y_label) +
    facet_grid(~ Group, scales = "free_x", space = "free_x", drop = FALSE,
               labeller = labeller(Group = group_labs)) +
    scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                       expand = expansion(mult = c(0, 0.02))) +
    scale_fill_manual(values = pal, labels = function(x) stringr::str_wrap(x, width = 22)) +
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
  
  ## 5-bar group summary (median over replicates)
  dat_grp_med <- dat %>%
    group_by(Group, !!sym(level_name)) %>%
    summarise(Abundance = median(Abundance, na.rm = TRUE), .groups = "drop") %>%
    mutate(
      !!level_name := factor(.data[[level_name]], levels = levels(dat_sum[[level_name]])),
      Group = factor(Group, levels = levels(dat_sum$Group))
    )
  
  p_5 <- ggplot(dat_grp_med, aes(x = Group, y = Abundance, fill = !!sym(level_name))) +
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
    scale_fill_manual(values = pal) +
    labs(x = NULL, y = y_label) +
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
  
  ## Save
  dir.create("figures", showWarnings = FALSE)
  ggsave(file.path("figures", paste0("Fig_", out_prefix, "_replicates.png")),
         p_reps, width = 260, height = 120, units = "mm", dpi = 600)
  ggsave(file.path("figures", paste0("Fig_", out_prefix, "_replicates.tiff")),
         p_reps, width = 260, height = 120, units = "mm", dpi = 600, compression = "lzw")
  ggsave(file.path("figures", paste0("Fig_", out_prefix, "_replicates.pdf")),
         p_reps, width = 260/25.4, height = 120/25.4)
  
  ggsave(file.path("figures", paste0("Fig_", out_prefix, "_GROUPS_only.png")),
         p_5, width = 170, height = 120, units = "mm", dpi = 600)
  ggsave(file.path("figures", paste0("Fig_", out_prefix, "_GROUPS_only.tiff")),
         p_5, width = 170, height = 120, units = "mm", dpi = 600, compression = "lzw")
  ggsave(file.path("figures", paste0("Fig_", out_prefix, "_GROUPS_only.pdf")),
         p_5, width = 170/25.4, height = 120/25.4)
  
  invisible(list(p_reps = p_reps, p_5 = p_5, dat_sum = dat_sum, dat_grp_med = dat_grp_med))
}

## ===== Run all available levels (Genus INCLUDED) =====
# Each call will auto-find the file with case-insensitive names.
safe_run <- function(primary, level, prefix) {
  f <- find_file(primary, alt = c(
    gsub("_bacteria", "", primary),
    paste0(level, "_bacteria.xlsx"),
    paste0(tolower(level), "_bacteria.xlsx")
  ))
  if (is.na(f)) { message("Skipping: file not found for ", level); return(NULL) }
  message("Running: ", level, "  (", f, ")")
  tryCatch(
    run_bacteria_level(f, level_name = level, y_label = "% (Bacteria)", out_prefix = prefix),
    error = function(e) { message("  Error in ", level, ": ", conditionMessage(e)); NULL }
  )
}

res_phylum  <- safe_run("phylum_bacteria.xlsx",  "Phylum",  "bact_phylum")
res_class   <- safe_run("class_bacteria.xlsx",   "Class",   "bact_class")
res_order   <- safe_run("order_bacteria.xlsx",   "Order",   "bact_order")
res_family  <- safe_run("family_bacteria.xlsx",  "Family",  "bact_family")
res_genus   <- safe_run("genus_bacteria.xlsx",   "Genus",   "bact_genus")   # <-- GENUS INCLUDED
res_species <- safe_run("Species_bacteria.xlsx", "Species", "bact_species")
