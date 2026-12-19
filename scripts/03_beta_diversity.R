# Beta diversity: PERMANOVA, PERMDISP, sensitivity analyses and differences among farms
# Output: Figure 2, Table S2, Table S4

source("scripts/00_setup.R")
div       <- readRDS("results/diversity.rds")
dist_list <- div$dist_list
grid      <- expand_grid(Fattening_type = types, Distance = names(dist_list))
set.seed(123)

# PERMANOVA over all time points and for consecutive time points
permanova_set <- function(d, data) {
  bind_rows(
    run_permanova(d, data) %>% mutate(comparison = "overall"),
    map_dfr(consecutive, function(pr) {
      if (!all(pr %in% data$Time)) return(NULL)
      run_permanova(d, filter(data, Time %in% pr)) %>% mutate(comparison = paste(pr, collapse = " vs "))
    })
  )
}

# ---- Main and sensitivity analyses ----
datasets <- list(
  main                 = meta,
  without_T1           = filter(meta, Time != "T1"),
  without_treated      = filter(meta, Fattening_type == "Broiler", !Flock %in% treated_flocks),
  without_contaminated = filter(meta, !sample %in% contaminated_T1)
)
permanova <- expand_grid(dataset = names(datasets), grid) %>%
  filter(dataset != "without_treated" | Fattening_type == "Broiler") %>%
  mutate(res = pmap(list(dataset, Fattening_type, Distance), function(d, ft, dm) {
    permanova_set(dist_list[[dm]], filter(datasets[[d]], Fattening_type == ft))
  })) %>%
  unnest(res)

# Counts summed per flock and time point, one sample per flock and time point
aggregate_flock <- function(dm, ft) {
  ps_m  <- prune_samples(metadata$Fattening_type == ft, rarefy_ps(div$medoid[[dm]]))
  md    <- data.frame(sample_data(ps_m))
  group <- paste(md$Flock, md$Time, sep = "_")
  otu   <- t(rowsum(t(as(otu_table(ps_m), "matrix")), group))
  otu   <- otu[rowSums(otu) > 0, ]
  ps_a  <- phyloseq(otu_table(otu, taxa_are_rows = TRUE),
                    phy_tree(prune_taxa(rownames(otu), phy_tree(ps_m))))
  list(d    = as.matrix(phyloseq::distance(ps_a, dm)),
       data = md %>% mutate(sample = group) %>% distinct(sample, Farm, Flock, Time) %>% remove_rownames())
}
flock_level <- grid %>%
  mutate(dataset = "flock_level", res = map2(Distance, Fattening_type, function(dm, ft) {
    a <- aggregate_flock(dm, ft)
    permanova_set(a$d, a$data)
  })) %>%
  unnest(res) %>%
  group_by(Distance, pairwise = comparison != "overall") %>%
  mutate(q = if (first(pairwise)) p.adjust(p, "BH") else NA) %>%
  ungroup() %>% select(-pairwise)
write_csv(bind_rows(permanova, flock_level), "results/permanova_time.csv")

# ---- Table S2: consecutive time points, PERMANOVA and PERMDISP ----
permdisp <- grid %>%
  mutate(res = map2(Fattening_type, Distance, function(ft, dm) {
    data <- filter(meta, Fattening_type == ft)
    perm <- how(within = Within(type = "free"),
                plots  = Plots(strata = factor(data$Flock), type = "none"),
                blocks = factor(data$Farm), nperm = 999)
    fit <- betadisper(as.dist(dist_list[[dm]][data$sample, data$sample]), data$Time, type = "centroid")
    p   <- permutest(fit, pairwise = TRUE, permutations = perm)$pairwise$permuted
    tibble(comparison = map_chr(consecutive, paste, collapse = " vs "),
           permdisp_q = p.adjust(p[map_chr(consecutive, paste, collapse = "-")], "BH"))
  })) %>%
  unnest(res)

permanova %>%
  filter(dataset == "main", comparison != "overall") %>%
  group_by(Fattening_type, Distance) %>%
  mutate(permanova_q = p.adjust(p, "BH")) %>%
  ungroup() %>%
  left_join(permdisp, by = c("Fattening_type", "Distance", "comparison")) %>%
  select(Fattening_type, Distance, comparison, R2, permanova_q, permdisp_q) %>%
  write_csv("results/TableS2_consecutive.csv")

# ---- Figure 2 ----
plot_pcoa <- function(ft, dm) {
  data <- filter(meta, Fattening_type == ft)
  pcoa <- ape::pcoa(as.dist(dist_list[[dm]][data$sample, data$sample]))
  var  <- pcoa$values$Relative_eig[1:2] * 100
  stat <- filter(permanova, dataset == "main", comparison == "overall", Fattening_type == ft, Distance == dm)
  data %>%
    mutate(PC1 = pcoa$vectors[, 1], PC2 = pcoa$vectors[, 2], panel = type_labels[ft]) %>%
    ggplot(aes(PC1, PC2, color = Time)) +
    geom_point(size = 2, alpha = 0.7) +
    facet_wrap(~ panel) +
    scale_color_manual(values = time_cols, name = NULL) +
    annotate("text", x = Inf, y = -Inf, hjust = 1.1, vjust = -0.3, size = 5,
             label = sprintf("R² = %.3f\np = %.3f", stat$R2, stat$p)) +
    labs(x = sprintf("PC1 (%.1f%%)", var[1]), y = sprintf("PC2 (%.1f%%)", var[2])) +
    theme(legend.position = if (ft == last(types)) "right" else "none")
}
panels <- arrange(grid, Distance) %>% pmap(function(Fattening_type, Distance) plot_pcoa(Fattening_type, Distance))
fig2 <- wrap_plots(panels, ncol = 3) + plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 24, face = "bold"))
ggsave("figures/Figure2.tiff", fig2, width = 15, height = 9, dpi = 300, compression = "lzw")

# ---- Table S4: differences among farms within fattening type ----
expand_grid(Distance = names(dist_list), Fattening_type = types, Time = times) %>%
  mutate(res = pmap(list(Distance, Fattening_type, Time), function(dm, ft, tp) {
    data <- filter(meta, Fattening_type == ft, Time == tp)
    d    <- as.dist(dist_list[[dm]][data$sample, data$sample])
    perm <- adonis2(d ~ Farm, data = data, permutations = 999, by = "term")
    disp <- permutest(betadisper(d, data$Farm), permutations = 999)
    tibble(R2 = perm$R2[1], permanova_p = perm$`Pr(>F)`[1], permdisp_p = disp$tab$`Pr(>F)`[1])
  })) %>%
  unnest(res) %>%
  group_by(Distance) %>%
  mutate(permanova_q = p.adjust(permanova_p, "fdr"), permdisp_q = p.adjust(permdisp_p, "fdr")) %>%
  ungroup() %>%
  write_csv("results/TableS4_farm_beta.csv")
