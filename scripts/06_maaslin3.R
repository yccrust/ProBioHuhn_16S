# Differential abundance of genera: late/outdoor (T4-T5) vs early/indoor (T2-T3) phase
# Output: Figure 5, results/maaslin3_*

source("scripts/00_setup.R")
library(maaslin3)
library(ggnewscale)

# ---- MaAsLin3 per fattening type ----
run_maaslin <- function(ft) {
  ps_g <- prune_samples(metadata$Fattening_type == ft & metadata$Source == "Cloaca_swab", ps)
  ps_g <- tax_glom(prune_taxa(taxa_sums(ps_g) > 0, ps_g), "Genus")
  taxa_names(ps_g) <- make.unique(as.character(tax_table(ps_g)[, "Genus"]))

  md <- data.frame(sample_data(ps_g)) %>%
    transmute(Phase = factor(ifelse(Time %in% c("T2", "T3"), "Indoor", "Outdoor")),
              Farm, Farm_Cycle = Flock)
  set.seed(123)
  maaslin3(input_data = as.data.frame(t(as(otu_table(ps_g), "matrix"))),
           input_metadata = md,
           output = file.path("results", paste0("maaslin3_", make.names(ft))),
           formula = "~ Phase + (1|Farm) + (1|Farm_Cycle)",
           normalization = "TSS", transform = "LOG",
           augment = TRUE, standardize = TRUE, cores = 5)
}
invisible(lapply(types, run_maaslin))

# ---- Figure 5: top 15 genera per fattening type by joint q-value ----
res <- map_dfr(types, function(ft) {
  read.delim(file.path("results", paste0("maaslin3_", make.names(ft)), "significant_results.tsv")) %>%
    mutate(Fattening_type = ft, null_hypothesis = as.numeric(null_hypothesis))
})
top <- res %>%
  filter(!str_detect(feature, "Incertae Sedis|Unclassified")) %>%
  group_by(Fattening_type, feature) %>%
  summarise(q = min(qval_joint), .groups = "drop_last") %>%
  slice_min(q, n = 15)
plot_data <- res %>%
  semi_join(top, by = c("Fattening_type", "feature")) %>%
  filter(abs(coef) <= 8) %>%                     # omit extreme estimates
  group_by(Fattening_type, feature) %>%
  mutate(order = mean(coef[model == if (any(model == "abundance")) "abundance" else "prevalence"])) %>%
  ungroup()

layer <- function(data, label, shape, colour) {
  list(geom_errorbar(data = data, aes(xmin = coef - 1.96 * stderr, xmax = coef + 1.96 * stderr),
                     orientation = "y", width = 0.15, linewidth = 0.4),
       geom_point(data = data, aes(fill = qval_individual, shape = label), size = 5, stroke = 0.3),
       scale_fill_gradient(low = colour, high = "white", trans = "log10", limits = c(1e-23, 1),
                           name = paste(label, "q")))
}
plot_maaslin <- function(ft) {
  d  <- filter(plot_data, Fattening_type == ft) %>% mutate(feature = fct_reorder(feature, order))
  ab <- filter(d, model == "abundance")
  ggplot(d, aes(coef, feature)) +
    scale_y_discrete(limits = levels(d$feature)) +
    layer(filter(d, model == "prevalence"), "Prevalence", 24, "#006D6F") +
    new_scale_fill() +
    layer(ab, "Abundance", 21, "purple4") +
    scale_shape_manual(values = c(Prevalence = 24, Abundance = 21), name = "Association") +
    geom_vline(aes(xintercept = 0, linetype = "Prevalence"), color = "grey50") +
    geom_vline(aes(xintercept = ab$null_hypothesis[1], linetype = "Abundance"), color = "grey50") +
    scale_linetype_manual(values = c(Prevalence = "dashed", Abundance = "solid"), name = "Null hypothesis") +
    coord_cartesian(xlim = c(-5, 10)) +
    labs(x = "β coefficient", y = NULL, title = type_labels[[ft]]) +
    theme(axis.text = element_text(size = 14), axis.title = element_text(size = 14),
          plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
          panel.grid.major = element_line(color = "gray90", linewidth = 0.3),
          legend.position = if (ft == last(types)) "right" else "none")
}
fig5 <- wrap_plots(lapply(types, plot_maaslin), ncol = 3)
ggsave("figures/Figure5.tiff", fig5, width = 18, height = 8, dpi = 300, compression = "lzw")
