# Alpha diversity: main GLMMs, sensitivity analyses and differences among farms
# Output: Figure 1, Table S3

source("scripts/00_setup.R")
alpha   <- readRDS("results/diversity.rds")$alpha
metrics <- c(Shannon = "Shannon Diversity Index", FaithPD = "Faith's PD")

# ---- Main and sensitivity models ----
flock_means <- alpha %>%
  group_by(Fattening_type, Farm, Cycle, Flock, Time) %>%
  summarise(across(all_of(names(metrics)), mean), .groups = "drop")

datasets <- list(
  main                 = alpha,
  without_T1           = filter(alpha, Time != "T1"),
  flock_means          = flock_means,
  without_treated      = filter(alpha, Fattening_type == "Broiler", !Flock %in% treated_flocks),
  without_contaminated = filter(alpha, !sample %in% contaminated_T1)
)

models <- expand_grid(dataset = names(datasets), Fattening_type = types, Metric = names(metrics)) %>%
  filter(dataset != "without_treated" | Fattening_type == "Broiler") %>%
  mutate(fit = pmap(list(dataset, Fattening_type, Metric), function(d, ft, m) {
    fit_glmm(droplevels(filter(datasets[[d]], Fattening_type == ft)), m)
  }))

overall <- models %>%
  mutate(test = map(fit, ~ as.data.frame(car::Anova(.x, type = "II")))) %>%
  select(-fit) %>% unnest(test)
contrasts <- models %>%
  mutate(test = map(fit, ~ as.data.frame(contrast(emmeans(.x, ~ Time), "consec", adjust = "fdr")))) %>%
  select(-fit) %>% unnest(test)
write_csv(overall,   "results/alpha_time_effect.csv")
write_csv(contrasts, "results/alpha_consecutive_contrasts.csv")

# Residual diagnostics of the main models
pdf("results/alpha_DHARMa.pdf", width = 10, height = 5)
for (i in which(models$dataset == "main")) {
  plot(DHARMa::simulateResiduals(models$fit[[i]], n = 1000),
       title = paste(models$Fattening_type[i], models$Metric[i]))
}
dev.off()

# ---- Figure 1 ----
plot_alpha <- function(metric, type) {
  rng  <- range(alpha[[metric]]) * c(1, 1.25)
  data <- filter(alpha, Fattening_type == type) %>% mutate(panel = type_labels[type])
  stars <- contrasts %>%
    filter(dataset == "main", Fattening_type == type, Metric == metric, p.value < 0.05) %>%
    separate(contrast, c("end", "start"), sep = " - ") %>%
    mutate(y = rng[2] * 0.8 + (rng[2] * 0.8 - rng[1]) * 0.07 * row_number())

  ggplot(data, aes(Time, .data[[metric]], fill = Time)) +
    geom_boxplot(staplewidth = 0.5, color = "gray10", alpha = 0.8, width = 0.6,
                 linewidth = 0.8, outlier.shape = NA) +
    geom_jitter(aes(color = Time), width = 0.15, height = 0, size = 2, alpha = 0.3) +
    ggsignif::geom_signif(xmin = match(stars$start, times), xmax = match(stars$end, times),
                          annotations = sig_stars(stars$p.value), y_position = stars$y,
                          tip_length = 0.02, textsize = 6, vjust = -0.1) +
    facet_wrap(~ panel) +
    scale_fill_manual(values = time_cols) +
    scale_color_manual(values = time_cols) +
    scale_y_continuous(limits = rng, expand = expansion(mult = c(0.05, 0.20))) +
    labs(x = NULL, y = metrics[[metric]]) +
    theme(legend.position = "none")
}

set.seed(123)
panels <- unlist(lapply(names(metrics), function(m) lapply(types, plot_alpha, metric = m)), recursive = FALSE)
fig1 <- wrap_plots(panels, ncol = 3) + plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 24, face = "bold"))
ggsave("figures/Figure1.tiff", fig1, width = 15, height = 10, dpi = 300, compression = "lzw")

# ---- Table S3: differences among farms within fattening type ----
farm_tests <- map_dfr(names(metrics), function(m) {
  fit <- glmmTMB(reformulate(c("Time * Farm", "(1 | Farm:Cycle)"), m),
                 dispformula = ~ Time + Farm, data = alpha, family = Gamma(link = "log"))
  map_dfr(types, function(ft) {
    farms <- unique(alpha$Farm[alpha$Fattening_type == ft])
    emm <- emmeans(fit, ~ Farm | Time, at = list(Farm = farms))
    as.data.frame(joint_tests(emm, by = "Time")) %>% mutate(Fattening_type = ft, Metric = m)
  })
}) %>%
  group_by(Metric) %>%
  mutate(q = p.adjust(p.value, "fdr")) %>%
  ungroup()
write_csv(farm_tests, "results/TableS3_farm_alpha.csv")
