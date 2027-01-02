#!/usr/bin/env Rscript
# Base-R reproducible statistical audit of the Actinidia chinensis mapping population
# published in Nieuwenhuizen et al., Plant Physiology (2012), PMC3252086 (Tables I & II).

args <- commandArgs(trailingOnly = TRUE)
out_path <- if (length(args) >= 1) args[1] else "data/processed/pmc3252086_population_stats.tsv"

# 1. Table I (n = 272 total progeny): 1:1:1:1 Mendelian segregation test for Ke801 genotypes
# Genotypes A (356/355) = 71, B (355/M0) = 70, C (356/D0) = 70, D (D0/M0) = 61
mendelian_counts <- c(A = 71, B = 70, C = 70, D = 61)
mendelian_chi <- chisq.test(mendelian_counts, p = rep(0.25, 4))

# 2. Table II (n = 133 female progeny): Ke801 D0 marker vs. CP activity (log10 > 3.7 = High)
# Pre-sequencing: D0+ (C + D) = 57 High, 3 Low (mp210, mp218, mp266); D0- (A + B) = 0 High, 73 Low
pre_mat <- matrix(c(57, 3, 0, 73), nrow = 2, byrow = TRUE,
                  dimnames = list(Marker = c("D0_pos", "D0_neg"),
                                  Activity = c("High_CP", "Low_CP")))
pre_fisher <- fisher.test(pre_mat)
pre_conc <- binom.test(57 + 73, 133)

# 3. Post-sequencing resolution of discordant plants mp210 (a-4/a-8), mp218 (a-5/a-8), mp266 (a-3/a-5)
# None carried functional ACT1A-2 -> reclassified to ACT1A-2 negative: 57 High / 0 Low vs 0 High / 76 Low
post_mat <- matrix(c(57, 0, 0, 76), nrow = 2, byrow = TRUE,
                   dimnames = list(Allele = c("ACT1A2_pos", "ACT1A2_neg"),
                                   Activity = c("High_CP", "Low_CP")))
post_fisher <- fisher.test(post_mat)
post_conc <- binom.test(57 + 76, 133)

results <- data.frame(
  analysis_id = c(
    "mendelian_segregation_table1",
    "ke801_D0_pre_sequencing_table2",
    "functional_ACT1A2_post_sequencing_table2"
  ),
  description = c(
    "Ke801 1:1:1:1 Mendelian segregation (Table I, A:71 B:70 C:70 D:61)",
    "Ke801 D0 marker vs High/Low CP activity before sequencing mp210/mp218/mp266",
    "Functional ACT1A-2 allele vs High/Low CP activity after sequencing mp210/mp218/mp266"
  ),
  n_plants = c(sum(mendelian_counts), sum(pre_mat), sum(post_mat)),
  test_method = c("chi_square_gof", "fishers_exact_2x2", "fishers_exact_2x2"),
  p_value = c(
    signif(mendelian_chi$p.value, 4),
    signif(pre_fisher$p.value, 4),
    signif(post_fisher$p.value, 4)
  ),
  concordant_n = c(NA, 130, 133),
  concordance_pct = c(NA, round(130 / 133 * 100, 2), round(133 / 133 * 100, 2)),
  concordance_ci95_low_pct = c(
    NA,
    round(pre_conc$conf.int[1] * 100, 2),
    round(post_conc$conf.int[1] * 100, 2)
  ),
  concordance_ci95_high_pct = c(
    NA,
    round(pre_conc$conf.int[2] * 100, 2),
    round(post_conc$conf.int[2] * 100, 2)
  ),
  sensitivity_pct = c(NA, round(57 / 57 * 100, 2), round(57 / 57 * 100, 2)),
  specificity_pct = c(NA, round(73 / 76 * 100, 2), round(76 / 76 * 100, 2)),
  ppv_pct = c(NA, round(57 / 60 * 100, 2), round(57 / 57 * 100, 2)),
  npv_pct = c(NA, round(73 / 73 * 100, 2), round(76 / 76 * 100, 2)),
  stringsAsFactors = FALSE
)

dir.create(dirname(out_path), recursive = TRUE, showWarnings = FALSE)
write.table(results, file = out_path, sep = "\t", row.names = FALSE, quote = FALSE, na = "")

cat("=== PMC3252086 (Nieuwenhuizen et al., 2012) POPULATION STATISTICS ===\n")
print(results[, c("analysis_id", "n_plants", "test_method", "p_value", "concordance_pct", "sensitivity_pct", "specificity_pct")], row.names = FALSE)
