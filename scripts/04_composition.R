# Relative abundance of phyla and genera by fattening type and time point
# Output: Figure 3

source("scripts/00_setup.R")
library(ggalluvial)

# Mean relative abundance (%) per group; taxa below 1% on average are pooled
composition <- function(rank) {
  ps_r <- tax_glom(ps, rank, NArm = FALSE)
  as(otu_table(ps_r), "matrix") %>%
    as.data.frame() %>%
    mutate(taxon = as.character(tax_table(ps_r)[, rank])) %>%
    pivot_longer(-taxon, names_to = "sample", values_to = "count") %>%
    left_join(meta, by = "sample") %>%
    group_by(Fattening_type, Time, taxon) %>%
    summarise(count = sum(count), .groups = "drop_last") %>%
    mutate(abundance = 100 * count / sum(count)) %>%
    group_by(taxon) %>%
    mutate(taxon = if (mean(abundance) < 1) "Others (<1%)" else first(taxon)) %>%
    group_by(Fattening_type, Time, taxon) %>%
    summarise(abundance = sum(abundance), .groups = "drop") %>%
    mutate(taxon = fct_relevel(fct_reorder(taxon, abundance, sum, .desc = TRUE), "Others (<1%)", after = Inf),
           panel = factor(type_labels[Fattening_type], levels = type_labels))
}

genus_cols <- function(x) {
  n <- nlevels(x) - 1
  base <- c(RColorBrewer::brewer.pal(12, "Set3"), RColorBrewer::brewer.pal(8, "Set2"))
  cols <- if (n <= 20) base[seq_len(n)] else
    c(base, colorRampPalette(c("#d99787", "#FF7F00", "#1F78B4", "#33A02C"))(n - 20))
  setNames(c(cols, "grey60"), levels(x))
}

phylum_cols <- function(x) {
  cols <- colorRampPalette(RColorBrewer::brewer.pal(12, "Set3"))(nlevels(x))
  setNames(c(head(cols, -1), "grey60"), levels(x))
}

phylum <- composition("Phylum")
genus  <- composition("Genus")
write_csv(phylum, "results/composition_phylum.csv")
write_csv(genus,  "results/composition_genus.csv")

style <- list(
  facet_wrap(~ panel),
  guides(fill = guide_legend(ncol = 1)),
  theme(strip.background = element_rect(fill = "white", colour = "black", linewidth = 1),
        legend.title = element_text(size = 16), legend.text = element_text(size = 14))
)
p_phylum <- ggplot(phylum, aes(Time, abundance, alluvium = taxon, stratum = taxon, fill = taxon)) +
  geom_alluvium(alpha = 0.4, decreasing = FALSE) +
  geom_stratum(decreasing = FALSE, width = 0.5, color = "gray20", linewidth = 0.3) +
  scale_fill_manual(values = phylum_cols(phylum$taxon)) +
  labs(x = NULL, y = "Relative Abundance (%)", fill = "Phylum") + style
p_genus <- ggplot(genus, aes(Time, abundance, fill = taxon)) +
  geom_col(color = "gray20", linewidth = 0.3) +
  scale_fill_manual(values = genus_cols(genus$taxon)) +
  labs(x = NULL, y = "Relative Abundance (%)", fill = "Genus") + style

fig3 <- p_phylum / p_genus + plot_layout(heights = c(1, 1.3)) + plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 24, face = "bold"))
ggsave("figures/Figure3.tiff", fig3, width = 15, height = 12, dpi = 300, compression = "lzw")
