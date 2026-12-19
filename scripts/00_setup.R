# Shared settings, data import and helper functions (sourced by all scripts)

suppressPackageStartupMessages({
  library(phyloseq)
  library(vegan)
  library(permute)
  library(glmmTMB)
  library(emmeans)
  library(tidyverse)
  library(patchwork)
})

dir.create("results", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)

# ---- Labels and plot style ----
times   <- paste0("T", 1:5)
types   <- c("Broiler", "Dual-purpose", "Laying type")
type_labels <- c("Broiler"      = "Slower-growing broilers",
                 "Dual-purpose" = "Dual-purpose cockerels",
                 "Laying type"  = "Male layer hybrids")
dist_labels <- c(bray = "Bray-Curtis", unifrac = "Unweighted UniFrac")
consecutive <- list(c("T1", "T2"), c("T2", "T3"), c("T3", "T4"), c("T4", "T5"))
time_cols <- c(T1 = "#ffb119", T2 = "#98cbdb", T3 = "#3480b8", T4 = "#9bbf8a", T5 = "#269657")

theme_set(
  theme_bw(base_size = 18) +
    theme(panel.border = element_rect(colour = "black", fill = NA, linewidth = 1),
          panel.grid = element_blank(),
          strip.text = element_text(size = 18, face = "bold", margin = margin(5, 0, 5, 0)),
          strip.background = element_rect(colour = "black", fill = "gray90", linewidth = 1),
          axis.text = element_text(size = 16),
          axis.title = element_text(size = 16))
)

# ---- Samples excluded in the sensitivity analyses ----
treated_flocks  <- c("F10_C2", "F10_C3")                # antimicrobial treatment
contaminated_T1 <- c("M46", "M64", "M68", "M86", "M92") # putative reagent contaminants > 1% of reads

# ---- Import ----
# Fill empty ranks with "Unclassified <parent>" and mark Incertae Sedis with the parent taxon
clean_taxonomy <- function(tax) {
  tax <- as.matrix(tax)
  tax <- gsub("_", " ", sub("^[a-z]__", "", tax))
  tax[is.na(tax) | trimws(tax) == ""] <- ""
  for (i in seq_len(nrow(tax))) {
    first_empty <- which(tax[i, ] == "")[1]
    if (is.na(first_empty)) {
      tax[i, 7] <- paste(tax[i, 6], tax[i, 7])
    } else {
      tax[i, first_empty:7] <- paste("Unclassified", tax[i, first_empty - 1])
    }
    sedis <- grep("Incertae Sedis", tax[i, 2:7], ignore.case = TRUE)[1] + 1
    if (!is.na(sedis)) tax[i, sedis:7] <- paste(tax[i, sedis - 1], "(Incertae Sedis)")
  }
  tax
}

metadata <- read.delim("data/metadata.tsv", row.names = 1) %>%
  mutate(Time = factor(Time, levels = times), Flock = paste(Farm, Cycle, sep = "_"))
counts   <- as.matrix(read.delim("data/feature-table.tsv", row.names = 1, check.names = FALSE))
taxonomy <- clean_taxonomy(qiime2R::parse_taxonomy(read.delim("data/taxonomy.tsv")))

ps <- phyloseq(otu_table(counts, taxa_are_rows = TRUE),
               tax_table(taxonomy),
               phy_tree(ape::read.tree("data/tree.nwk")),
               sample_data(metadata))
meta <- rownames_to_column(metadata, "sample")

# ---- Helpers ----
sig_stars <- function(p) {
  as.character(cut(p, c(-Inf, 0.001, 0.01, 0.05, Inf), c("***", "**", "*", "ns"), right = FALSE))
}

# Rarefied table i of 100 (reproducible from its seed)
rarefy_ps <- function(i) {
  rarefy_even_depth(ps, sample.size = min(sample_sums(ps)), rngseed = i,
                    replace = TRUE, verbose = FALSE)
}

# Gamma GLMM with flock as random intercept and time-specific dispersion
fit_glmm <- function(data, metric, disp = ~ Time) {
  glmmTMB(reformulate(c("Time", "(1 | Farm:Cycle)"), metric),
          dispformula = disp, data = data, family = Gamma(link = "log"))
}

# PERMANOVA for sampling time; permutations within flocks, blocked by farm
run_permanova <- function(d, data) {
  data <- droplevels(data)
  perm <- how(within = Within(type = "free"),
              plots  = Plots(strata = factor(data$Flock), type = "none"),
              blocks = factor(data$Farm), nperm = 999)
  res <- adonis2(as.dist(d[data$sample, data$sample]) ~ Time, data = data,
                 permutations = perm, by = "term")
  tibble(n = nrow(data), R2 = res$R2[1], F = res$F[1], p = res$`Pr(>F)`[1])
}
