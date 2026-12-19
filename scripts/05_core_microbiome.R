# Core microbiome at ASV level (relative abundance >= 0.01%, prevalence >= 70%)
# Output: Figure 4, Table S5, Table S6

source("scripts/00_setup.R")
library(microbiome)

detection  <- 0.0001
prevalence <- 0.7
ps_rel <- microbiome::transform(ps, "compositional")

# ---- Prevalence, mean abundance and core status per fattening type and time point ----
asv_stats <- expand_grid(Fattening_type = types, Time = times) %>%
  mutate(res = map2(Fattening_type, Time, function(ft, tp) {
    ps_t <- prune_samples(metadata$Fattening_type == ft & metadata$Time == tp, ps_rel)
    tibble(ASV  = taxa_names(ps_t),
           prev = microbiome::prevalence(ps_t, detection = detection),
           abundance = rowMeans(as(otu_table(ps_t), "matrix")),
           core = ASV %in% core_members(ps_t, detection = detection, prevalence = prevalence))
  })) %>%
  unnest(res) %>%
  mutate(Genus = as.character(tax_table(ps)[ASV, "Genus"]))

core <- asv_stats %>%
  group_by(Fattening_type, ASV) %>%
  filter(any(core)) %>%
  mutate(T2_T5 = all(core[Time != "T1"]), T1_T5 = all(core)) %>%
  ungroup()

# ---- Table S5: genera with at least one core ASV ----
core %>%
  filter(core, !str_detect(Genus, "Unclassified|Incertae Sedis")) %>%
  group_by(Fattening_type, Time) %>%
  summarise(genera = paste(sort(unique(Genus)), collapse = "; "), .groups = "drop") %>%
  pivot_wider(names_from = Time, values_from = genera) %>%
  write_csv("results/TableS5_core_genera.csv")

# ---- Table S6: ASVs that are core at every time point from T2 to T5 ----
persistent <- filter(core, T2_T5)
persistent %>%
  group_by(Fattening_type, ASV, Genus, T1_T5) %>%
  mutate(mean_RA_T2_T5 = 100 * mean(abundance[Time != "T1"])) %>%
  ungroup() %>%
  mutate(prev = round(100 * prev, 1)) %>%
  select(Fattening_type, ASV, Genus, T1_T5, mean_RA_T2_T5, Time, prev) %>%
  pivot_wider(names_from = Time, values_from = prev) %>%
  arrange(Fattening_type, desc(T1_T5), desc(mean_RA_T2_T5)) %>%
  write_csv("results/TableS6_persistent_ASVs.csv")

persistent %>%
  group_by(Fattening_type, Time) %>%
  summarise(n_ASVs = n(), share_percent = 100 * sum(abundance), .groups = "drop") %>%
  write_csv("results/persistent_core_share.csv")

# ---- Figure 4: UpSet plots ----
upset <- core %>%
  filter(core) %>%
  group_by(Fattening_type, ASV, Genus) %>%
  summarise(set = paste(Time, collapse = "&"), .groups = "drop") %>%
  mutate(Genus = ifelse(str_detect(Genus, "Unclassified|Incertae Sedis"),
                        "Unclassified / Incertae Sedis", Genus))

genera  <- setdiff(sort(unique(upset$Genus)), "Unclassified / Incertae Sedis")
colours <- unique(unlist(Map(RColorBrewer::brewer.pal, c(12, 8, 9, 12), c("Set3", "Dark2", "Set1", "Paired"))))
genus_cols <- c(setNames(colours[seq_along(genera)], genera), "Unclassified / Incertae Sedis" = "grey70")

plot_upset <- function(ft) {
  d     <- filter(upset, Fattening_type == ft)
  total <- count(d, set, sort = TRUE)
  d$set <- factor(d$set, levels = total$set)
  total$set <- factor(total$set, levels = total$set)
  blank_x <- theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())

  bars <- ggplot(count(d, set, Genus), aes(set, n)) +
    geom_col(aes(fill = Genus), color = "gray30", linewidth = 0.2) +
    geom_text(data = total, aes(label = n), vjust = -0.3, size = 3.5) +
    scale_fill_manual(values = genus_cols) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
    labs(x = NULL, y = "Number of Core ASVs", title = type_labels[[ft]]) +
    guides(fill = guide_legend(ncol = 1)) +
    theme_bw(base_size = 11) + blank_x +
    theme(plot.title = element_text(face = "bold", hjust = 0.5),
          legend.text = element_text(face = "italic"), legend.key.size = unit(0.4, "cm"))

  dots <- expand_grid(set = total$set, Time = times) %>%
    mutate(active = str_detect(as.character(set), Time), Time = factor(Time, levels = rev(times)))
  matrix <- ggplot(dots, aes(set, Time)) +
    geom_point(aes(color = active), size = 3.5) +
    geom_line(data = filter(dots, active), aes(group = set), linewidth = 1) +
    scale_color_manual(values = c("TRUE" = "black", "FALSE" = "grey85"), guide = "none") +
    labs(x = NULL, y = NULL) +
    theme_bw(base_size = 11) + blank_x +
    theme(panel.grid = element_blank(), panel.border = element_blank())

  sets <- core %>%
    filter(core, Fattening_type == ft) %>%
    count(Time = factor(Time, levels = rev(times))) %>%
    ggplot(aes(n, Time)) +
    geom_col(fill = "grey30") +
    scale_x_reverse() +
    labs(x = "Core ASVs per Time", y = NULL) +
    theme_bw(base_size = 11)

  wrap_elements(full = plot_spacer() + bars + sets + matrix +
                  plot_layout(ncol = 2, widths = c(1, 2), heights = c(3, 2), guides = "collect"))
}
fig4 <- wrap_plots(lapply(types, plot_upset), ncol = 1) + plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 20, face = "bold"))
ggsave("figures/Figure4.tiff", fig4, width = 10, height = 14, dpi = 300, compression = "lzw")
