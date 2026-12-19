# ProBioHuhn-16S

Data and R code for:

> Cheng et al. A persistent core microbiota underlies gut microbial succession in organic chicken production. *Poultry Science* (under revision).

Raw 16S rRNA gene (V1–V2) sequences: European Nucleotide Archive, accession **PRJEB123297**.

## Data

| File | Content |
|---|---|
| `data/metadata.tsv` | Metadata of the 777 analysed samples |
| `data/feature-table.tsv` | ASV counts (not rarefied) |
| `data/taxonomy.tsv` | ASV taxonomy |
| `data/rep-seqs.fasta` | ASV sequences |
| `data/tree.nwk` | Rooted phylogenetic tree |

Metadata columns: `Farm` and `Cycle` (codes; flock = farm × cycle), `Time` (T1–T5), `Fattening_type` (`Broiler` = slower-growing broilers, `Dual-purpose` = dual-purpose cockerels, `Laying type` = male layer hybrids), `Source` (`Meconium` = transport box samples, `Cloaca_swab`), `Genetic` (genotype) and `Age` (days).

## Scripts

| Script | Output |
|---|---|
| `00_setup.R` | Data import and shared functions (sourced by the other scripts) |
| `01_rarefaction.R` | Tables 1 and S1, Figure S1, alpha and beta diversity from 100 rarefactions |
| `02_alpha_diversity.R` | Figure 1, Table S3, sensitivity analyses |
| `03_beta_diversity.R` | Figure 2, Tables S2 and S4, sensitivity analyses |
| `04_composition.R` | Figure 3 |
| `05_core_microbiome.R` | Figure 4, Tables S5 and S6 |
| `06_maaslin3.R` | Figure 5 |

Run the scripts from the repository root, e.g. `Rscript scripts/01_rarefaction.R`. Scripts 02 and 03 need the output of 01, which takes several hours. Results are written to `results/` and `figures/`. The analyses were run in R 4.5.1. Permutation-based p-values may differ slightly from the published tables.

## Licence

Code: MIT (see `LICENSE`). Data: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
