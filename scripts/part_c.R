# Part C: which genes stay stable across all six groups at once (age,
# surgery and partner's age), using all 50 animals.
#
# Input:  data/processed/pseudobulk_all_animals.rds (from Part B),
#         results/part_a/part_a.rds (Part A's invariant genes, for comparison),
#         config/config.yaml
# Output: results/part_c/  (tables as .tsv; everything in part_c.rds)
#
# Run from the project folder: pixi run part-c

suppressPackageStartupMessages({
  library(edgeR)
  library(limma)
  library(yaml)
})

cfg <- read_yaml("config/config.yaml")
par <- cfg$analysis
gonzalez_genes <- cfg$genes$gonzalez
GRP <- c("YX", "OX", "YY", "OO", "YO", "OY")

out_dir <- "results/part_c"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Write a table to results/part_c/<name>.tsv; row names become a column
save_tsv <- function(x, name, row_name = NULL) {
  x <- as.data.frame(x)
  if (!is.null(row_name))
    x <- cbind(setNames(data.frame(rownames(x)), row_name), x)
  write.table(x, file.path(out_dir, paste0(name, ".tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)
}

# One value per González gene and cell type, as a gene x cell type table
gonzalez_table <- function(lst, f) {
  m <- sapply(lst, f)
  rownames(m) <- gonzalez_genes
  m
}

# Equivalence test (TOST): is the change in column `col` shown to lie
# within +/- bound on the log2 scale?
tost_from_fit <- function(fit, col, bound = par$lfc_bound) {
  est <- fit$coefficients[, col]
  se  <- fit$stdev.unscaled[, col] * sqrt(fit$s2.post)
  df  <- fit$df.total
  pmax(pt((est + bound) / se, df, lower.tail = FALSE),
       pt((est - bound) / se, df, lower.tail = TRUE))
}

# Design with one column per group (no batch: batch only adds variation,
# which makes a gene harder, not easier, to call stable)
design_for <- function(x) {
  d <- model.matrix(~ 0 + animal_type, data = x$dge$samples)
  colnames(d) <- GRP
  d
}

# Every group compared with young unpaired animals (YX)
con_vs_yx <- makeContrasts(OX_vs_YX = OX - YX, YY_vs_YX = YY - YX,
                           OO_vs_YX = OO - YX, YO_vs_YX = YO - YX,
                           OY_vs_YX = OY - YX, levels = GRP)


## 1. Load data ---------------------------------------------------------

message("Part C: loading data")
pbp_list <- readRDS("data/processed/pseudobulk_all_animals.rds")
part_a   <- readRDS("results/part_a/part_a.rds")
stopifnot(!is.null(part_a$permissive_all_u), !is.null(part_a$reference_all_u))
keep_p   <- names(pbp_list)

# Genes that pass the expression filter in every kept cell type
common_p <- Reduce(intersect, lapply(pbp_list, function(x) rownames(x$dge)))


## 2. Variability across all 50 animals ---------------------------------

# SD of logCPM across all animals and all six groups, for every gene and
# cell type. Higher than in Part A: more animals, more conditions.
sd_g <- lapply(pbp_list, function(x) apply(x$logcpm, 1, sd))

save_tsv(gonzalez_table(sd_g, function(s)
           sapply(gonzalez_genes, function(g)
             if (g %in% names(s)) mean(s < s[g]) * 100 else NA)),
         "gonzalez_sd_percentile", "gene")


## 3. Does any group differ? --------------------------------------------

message("Part C: testing for any group difference")

# One joint edgeR test per gene: does at least one group differ from the
# others? (one test instead of five separate contrasts)
any_change <- lapply(pbp_list, function(x) {
  d <- design_for(x)
  fit <- glmQLFit(estimateDisp(x$dge, d), d)
  topTags(glmQLFTest(fit, contrast = con_vs_yx), n = Inf, sort.by = "none")$table
})
save_tsv(data.frame(cell_type = keep_p,
                    n_tested  = sapply(pbp_list, function(x) nrow(x$dge)),
                    any_group_differs = sapply(any_change, function(d) sum(d$FDR < par$fdr_cut))),
         "any_change_counts")

# All genes where at least one group differs, every cell type
any_tab <- do.call(rbind, lapply(keep_p, function(ct) {
  d <- any_change[[ct]]
  d <- d[d$FDR < par$fdr_cut, , drop = FALSE]
  data.frame(cell_type = rep(ct, nrow(d)), gene = rownames(d), FDR = d$FDR,
             row.names = NULL)
}))
save_tsv(any_tab[order(any_tab$cell_type, any_tab$FDR), ], "any_change_genes")


## 4. Equivalence against every group -----------------------------------

# limma-voom fit with every group compared with YX
vfit_g <- lapply(pbp_list, function(x) {
  d <- design_for(x)
  eBayes(contrasts.fit(lmFit(voom(x$dge, d), d), con_vs_yx))
})

# TOST p-values for each of the five comparisons, BH-adjusted over all
# tested genes in each cell type and comparison
tost_q <- function(fit, bound) {
  q <- sapply(seq_len(ncol(con_vs_yx)), function(j)
    p.adjust(tost_from_fit(fit, j, bound), "BH"))
  dimnames(q) <- list(rownames(fit$coefficients), colnames(con_vs_yx))
  q
}
tost_g <- lapply(vfit_g, tost_q, bound = par$lfc_bound)


## 5. Invariant gene sets -----------------------------------------------

# Permissive set. FILTERS: low variability across all animals (SD below
# the sd_quantile quantile) AND no group difference detected (joint test
# FDR above fdr_cut).
invariant_g <- lapply(keep_p, function(ct) {
  s <- sd_g[[ct]]; d <- any_change[[ct]]
  g <- intersect(names(s), common_p)
  g[s[g] < quantile(s, par$sd_quantile, na.rm = TRUE) & d[g, "FDR"] > par$fdr_cut]
})
names(invariant_g) <- keep_p
permissive_all_g <- Reduce(intersect, invariant_g)

# Strict set. FILTERS: in the permissive set AND shown to be equivalent to
# YX for all five other groups. Passing all five keeps every group within
# the bound of YX, so no two groups differ by more than twice the bound.
strict_set <- function(q_list) {
  s <- lapply(keep_p, function(ct) {
    g <- invariant_g[[ct]]
    g[apply(q_list[[ct]][g, , drop = FALSE] < par$fdr_cut, 1, all)]
  })
  names(s) <- keep_p
  s
}
strict_g     <- strict_set(tost_g)
strict_all_g <- Reduce(intersect, strict_g)

# Strict in all but one cell type
n_strict <- sapply(common_p, function(g) sum(sapply(strict_g, function(s) g %in% s)))
strict_all_but_one_g <- names(which(n_strict >= length(keep_p) - 1))

save_tsv(data.frame(cell_type  = keep_p,
                    permissive = lengths(invariant_g),
                    strict     = lengths(strict_g)),
         "invariant_counts")
save_tsv(data.frame(gene = permissive_all_g), "permissive_all_cell_types")

# FILTER (expression, González et al. filter 4): a gene is well expressed
# if its mean logCPM is above the mean of all tested genes in that cell type.
# Not part of the invariant sets; used to pick reference-gene candidates.
mean_g <- lapply(pbp_list, function(x) rowMeans(x$logcpm))
well_g <- lapply(mean_g, function(m) names(m)[m > mean(m)])

# One row per gene and cell type: the values behind each filter, and
# whether the gene is in the permissive and strict sets
gene_tab <- do.call(rbind, lapply(keep_p, function(ct) {
  g <- intersect(names(sd_g[[ct]]), common_p)
  data.frame(cell_type      = rep(ct, length(g)),
             gene           = g,
             mean_logcpm    = mean_g[[ct]][g],
             well_expressed = g %in% well_g[[ct]],
             sd             = sd_g[[ct]][g],
             any_change_fdr = any_change[[ct]][g, "FDR"],
             max_equiv_q    = apply(tost_g[[ct]][g, , drop = FALSE], 1, max),
             permissive     = g %in% invariant_g[[ct]],
             strict         = g %in% strict_g[[ct]],
             row.names = NULL)
}))
save_tsv(gene_tab, "invariant_genes")

# Reference-gene candidates: invariant with permissive filters AND well
# expressed, in every cell type
reference_all_g <- intersect(permissive_all_g, Reduce(intersect, well_g))
save_tsv(data.frame(gene = reference_all_g), "reference_candidates")

# The González genes in each set
save_tsv(data.frame(gene               = gonzalez_genes,
                    permissive_all     = gonzalez_genes %in% permissive_all_g,
                    strict_all         = gonzalez_genes %in% strict_all_g,
                    strict_all_but_one = gonzalez_genes %in% strict_all_but_one_g),
         "gonzalez_in_sets")

# Genes invariant with age (Part A) and/or across all six groups (Part C),
# with TRUE/FALSE for each part. Genes in both come first. The two parts use
# different animals and filters, so a gene can only be in both if it was
# tested in both.
stable_both <- intersect(part_a$permissive_all_u, permissive_all_g)
compare_tab <- data.frame(gene = union(part_a$permissive_all_u, permissive_all_g))
compare_tab$in_part_a <- compare_tab$gene %in% part_a$permissive_all_u
compare_tab$in_part_c <- compare_tab$gene %in% permissive_all_g
compare_tab$reference_candidate <- compare_tab$gene %in%
  intersect(part_a$reference_all_u, reference_all_g)
both_first <- order(!(compare_tab$in_part_a & compare_tab$in_part_c), compare_tab$gene)
save_tsv(compare_tab[both_first, ], "part_a_vs_part_c")


## 6. Sensitivity: equivalence bound ------------------------------------

# How many genes pass the strict set in every cell type at each bound
sens_bound <- data.frame(bound = unlist(par$bounds_test))
sens_bound$all_cell_types <- sapply(sens_bound$bound, function(b)
  length(Reduce(intersect, strict_set(lapply(vfit_g, tost_q, bound = b)))))
save_tsv(sens_bound, "sensitivity_bound")


## 7. Save results ------------------------------------------------------

saveRDS(list(keep_p = keep_p, common_p = common_p, sd_g = sd_g,
             any_change = any_change, tost_g = tost_g,
             invariant_g = invariant_g, strict_g = strict_g,
             permissive_all_g = permissive_all_g, strict_all_g = strict_all_g,
             strict_all_but_one_g = strict_all_but_one_g,
             stable_both = stable_both, sens_bound = sens_bound),
        file.path(out_dir, "part_c.rds"))

message("Part C done: ",
        length(permissive_all_g), " genes invariant with permissive filters, ",
        length(strict_all_g), " with stricter filters, ",
        length(reference_all_g), " reference-gene candidates (in all cell types); ",
        length(stable_both), " genes invariant in both Part A and Part C, ",
        sum(compare_tab$reference_candidate), " of them reference-gene candidates in both")
