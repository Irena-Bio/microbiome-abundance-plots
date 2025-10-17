# --- five-group labels on one line (good for 45° tilt) ---
group_labs <- c(
  "Krka river – water"        = "Krka - water",
  "Kupcina river – water"     = "Kupcina - water",
  "Kupcina fish farm – water" = "Fish farm - water",
  "Krka river – sediment"     = "Krka - sediment",
  "Kupcina river – sediment"  = "Kupcina - sediment"
)

# --- ensure colorspace is available & build a distinct palette (no "Alphabet") ---
if (!requireNamespace("colorspace", quietly = TRUE)) install.packages("colorspace")
library(colorspace)

dat_grp <- dat %>%
  dplyr::filter(Group %in% names(group_labs)) %>%
  dplyr::mutate(Group = factor(Group, levels = names(group_labs)))

dat_grp_med <- dat_grp %>%
  dplyr::group_by(Group, Phylum) %>%
  dplyr::summarise(Abundance = median(Abundance, na.rm = TRUE), .groups = "drop")

dat_grp_med$Phylum <- factor(
  dat_grp_med$Phylum,
  levels = dat_grp_med %>%
    dplyr::group_by(Phylum) %>%
    dplyr::summarise(med = median(Abundance, na.rm = TRUE), .groups = "drop") %>%
    dplyr::arrange(dplyr::desc(med)) %>% dplyr::pull(Phylum)
)

n_phy <- nlevels(dat_grp_med$Phylum)
pal <- colorspace::qualitative_hcl(n = n_phy, palette = "Dark 3", l = 45, c = 85)
# alternate light/dark for extra separation
idx <- seq_len(n_phy)
pal[idx %% 2 == 0] <- colorspace::lighten(pal[idx %% 2 == 0], amount = 0.15)
pal[idx %% 2 == 1] <- colorspace::darken (pal[idx %% 2 == 1], amount = 0.10)
names(pal) <- levels(dat_grp_med$Phylum)

# --- plot: rotate x labels 45° ---
library(ggplot2); library(grid)

p5 <- ggplot(dat_grp_med, aes(x = Group, y = Abundance, fill = Phylum)) +
  geom_col(width = 0.85, colour = "white", linewidth = 0.3) +
  scale_x_discrete(labels = group_labs) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                     expand = expansion(mult = c(0, 0.02))) +
  scale_fill_manual(values = pal) +
  labs(x = NULL, y = "% (Eukaryota)") +
  theme_classic(base_size = 12) +
  theme(
    axis.text.x   = element_text(angle = 45, hjust = 1, vjust = 1, size = 10),
    legend.position = "right",
    legend.title = element_text(size = 9),
    legend.text  = element_text(size = 8),
    legend.key.height = unit(0.35, "cm"),
    legend.key.width  = unit(0.5, "cm"),
    plot.margin   = margin(5.5, 12, 10, 5.5)  # extra bottom margin for angled labels
  ) +
  guides(fill = guide_legend(ncol = 1, byrow = TRUE))

print(p5)

# export
ggsave("Fig_phylum_composition_GROUPS_only.png",
       p5, width = 120, height = 110, units = "mm", dpi = 600)





