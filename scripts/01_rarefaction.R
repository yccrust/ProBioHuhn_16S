# Sample overview, rarefaction curves, and alpha/beta diversity from 100 rarefied tables
# Output: Table 1, Table S1, Figure S1, results/diversity.rds

source("scripts/00_setup.R")
library(doParallel)

# ---- Table 1 and Table S1 ----
meta %>%
  group_by(Fattening_type, Time) %>%
  summarise(n = n(), mean_age = mean(Age), sd_age = sd(Age), .groups = "drop") %>%
  write_csv("results/Table1_S1_age_and_sample_number.csv")

# ---- Figure S1: rarefaction curves ----
curves <- rarecurve(t(counts), step = 1000, tidy = TRUE) %>%
  left_join(meta, by = c("Site" = "sample")) %>%
  mutate(panel = factor(type_labels[Fattening_type], levels = type_labels))

fig_s1 <- ggplot(curves, aes(Sample, Species, group = Site, color = Time)) +
  geom_line(alpha = 0.5, linewidth = 0.8) +
  coord_cartesian(xlim = c(0, 30000), ylim = c(0, 2500)) +
  facet_wrap(~ panel) +
  scale_color_manual(values = time_cols, name = NULL) +
  labs(x = "Sequencing Depth", y = "Observed ASVs")
ggsave("figures/FigureS1.tiff", fig_s1, width = 14, height = 5, dpi = 300, compression = "lzw")

# ---- 100 rarefactions to the minimum library size ----
cl <- makeCluster(6)
registerDoParallel(cl)
runs <- foreach(i = 1:100, .packages = "phyloseq") %dopar% {
  ps_i  <- rarefy_ps(i)
  otu_i <- t(as(otu_table(ps_i), "matrix"))
  list(shannon = vegan::diversity(otu_i),
       faithpd = setNames(picante::pd(otu_i, phy_tree(ps_i), include.root = TRUE)$PD, rownames(otu_i)),
       bray    = as.matrix(phyloseq::distance(ps_i, "bray")),
       unifrac = as.matrix(phyloseq::distance(ps_i, "unifrac")))
}
stopCluster(cl)

# Alpha diversity: mean of the 100 tables
alpha <- meta %>%
  mutate(Shannon = rowMeans(sapply(runs, `[[`, "shannon"))[sample],
         FaithPD = rowMeans(sapply(runs, `[[`, "faithpd"))[sample])

# Beta diversity: the matrix closest to the element-wise mean (medoid)
medoid <- sapply(names(dist_labels), function(m) {
  mats <- lapply(runs, `[[`, m)
  mean_mat <- Reduce(`+`, mats) / length(mats)
  which.min(sapply(mats, function(x) sum((x - mean_mat)^2)))
})
dist_list <- lapply(setNames(nm = names(dist_labels)), function(m) runs[[medoid[m]]][[m]])

saveRDS(list(alpha = alpha, dist_list = dist_list, medoid = medoid), "results/diversity.rds")
