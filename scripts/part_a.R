# Part A: age effect in the unpaired animals (8 young YX, 8 old OX).
#
# Input:  data/raw/parabiosis_sce.rds, config/config.yaml
# Output: data/processed/pseudobulk_unpaired.rds
#         results/part_a/  (tables as .tsv; everything in part_a.rds)
# Run from the project folder: pixi run part-a

suppressPackageStartupMessages({
  library(SingleCellExperiment)
  library(scuttle)
  library(edgeR)
  library(limma)
  library(yaml)
})

cfg <- read_yaml("config/config.yaml")
par <- cfg$analysis
gonzalez_genes <- cfg$genes$gonzalez
control_genes  <- cfg$genes$controls

out_dir <- "results/part_a"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Write a table to results/part_a/<name>.tsv; row names become a column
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


## 1. Load data and keep the unpaired animals ---------------------------

message("Part A: loading data")
sce <- readRDS(cfg$data$raw_file)

# Young animals are in batches 1-2 and old in 3-4 (see metadata/samples.tsv),
# so batch cannot be separated from age and is left out of every model here.
sce_u <- sce[, sce$animal_type %in% c("YX", "OX")]
sce_u$animal_type <- factor(as.character(sce_u$animal_type), levels = c("YX", "OX"))
sce_u$animal      <- droplevels(sce_u$animal)
sce_u$cell_type   <- droplevels(sce_u$cell_type)
n_u <- nlevels(sce_u$animal)
rm(sce)

stopifnot(!anyDuplicated(rownames(sce_u)),
          all(gonzalez_genes %in% rownames(sce_u)),
          all(control_genes %in% rownames(sce_u)))


## 2. Cell types --------------------------------------------------------

# FILTER (cell types): keep a cell type only if every animal contributes
# at least min_cells cells to it.
tab_u <- table(sce_u$cell_type, sce_u$animal)
animals_ok <- apply(tab_u, 1, function(x) sum(x >= par$min_cells))
keep_u <- names(which(animals_ok == n_u))

ct_u <- data.frame(cell_type   = rownames(tab_u),
                   total_cells = as.integer(rowSums(tab_u)),
                   min_animal  = apply(tab_u, 1, min),
                   animals_ok  = animals_ok,
                   kept        = rownames(tab_u) %in% keep_u)
save_tsv(ct_u[order(-ct_u$total_cells), ], "cell_types")
message("Part A: ", length(keep_u), " cell types kept: ", paste(keep_u, collapse = " "))


## 3. Pseudobulk and normalization --------------------------------------

# Sum counts per animal and cell type. The replicate is the animal, not
# the cell: cells from one mouse are not independent.
sce_u_sub <- sce_u[, sce_u$cell_type %in% keep_u]
pb_u <- aggregateAcrossCells(sce_u_sub,
                             ids = colData(sce_u_sub)[, c("cell_type", "animal")])
rm(sce_u_sub)

# FILTER (genes): filterByExpr keeps genes with enough counts in enough
# animals, separately for each cell type.
pbu_list <- lapply(keep_u, function(ct) {
  cols <- pb_u$cell_type == ct
  y <- DGEList(counts  = counts(pb_u)[, cols],
               samples = as.data.frame(colData(pb_u)[cols, ]))
  y$samples$animal_type <- relevel(factor(y$samples$animal_type), ref = "YX")
  colnames(y) <- as.character(y$samples$animal)
  keep <- filterByExpr(y, group = y$samples$animal_type)
  y <- normLibSizes(y[keep, , keep.lib.sizes = FALSE])
  list(dge = y, logcpm = cpm(y, log = TRUE))
})
names(pbu_list) <- keep_u

# Genes that pass the expression filter in every kept cell type
common_u <- Reduce(intersect, lapply(pbu_list, function(x) rownames(x$dge)))

# Save the pseudobulk objects for later use
saveRDS(pbu_list, "data/processed/pseudobulk_unpaired.rds")

## 4. Variability between animals ---------------------------------------

# SD of logCPM across the 16 animals, for every gene and cell type
sd_u <- lapply(pbu_list, function(x) apply(x$logcpm, 1, sd))

# Where the González genes rank: percent of genes in that cell type with a
# lower SD (lower = more stable than other genes)
save_tsv(gonzalez_table(sd_u, function(s)
           sapply(gonzalez_genes, function(g)
             if (g %in% names(s)) mean(s < s[g]) * 100 else NA)),
         "gonzalez_sd_percentile", "gene")


## 5. Differential expression with age ----------------------------------

message("Part A: differential expression")

# edgeR quasi-likelihood F-test, old vs young. These are the main DE
# results, used for the invariant sets below.
qlf_u <- lapply(pbu_list, function(x) {
  design <- model.matrix(~ animal_type, data = x$dge$samples)
  topTags(glmQLFTest(glmQLFit(estimateDisp(x$dge, design), design), coef = 2),
          n = Inf, sort.by = "none")$table
})

# All significant age genes, every cell type, strongest first
age_tab <- do.call(rbind, lapply(keep_u, function(ct) {
  d <- qlf_u[[ct]]
  d <- d[d$FDR < par$fdr_cut, c("logFC", "FDR")]
  data.frame(cell_type = rep(ct, nrow(d)), gene = rownames(d), d, row.names = NULL)
}))
save_tsv(age_tab[order(age_tab$cell_type, age_tab$FDR), ], "age_genes")

# Check: known age genes (Shavlakadze et al.) on unfiltered pseudobulk, so
# a flat result cannot be blamed on the expression filter
ctrl_tab <- do.call(rbind, lapply(keep_u, function(ct) {
  cols <- pb_u$cell_type == ct
  lc <- cpm(normLibSizes(DGEList(counts = counts(pb_u)[, cols])), log = TRUE)
  g  <- pb_u$animal_type[cols]
  do.call(rbind, lapply(control_genes, function(gg)
    data.frame(cell_type = ct, gene = gg,
               young = mean(lc[gg, g == "YX"]), old = mean(lc[gg, g == "OX"]))))
}))
ctrl_tab$diff <- ctrl_tab$old - ctrl_tab$young
save_tsv(ctrl_tab, "control_genes")

# The González genes: change with age and its FDR
save_tsv(gonzalez_table(qlf_u, function(d) d[gonzalez_genes, "logFC"]), "gonzalez_logfc", "gene")
save_tsv(gonzalez_table(qlf_u, function(d) d[gonzalez_genes, "FDR"]),   "gonzalez_fdr",   "gene")


## 6. Equivalence tests -------------------------------------------------

# limma-voom fit, needed for the equivalence test (it uses limma's
# standard errors)
vfit_u <- lapply(pbu_list, function(x) {
  design <- model.matrix(~ animal_type, data = x$dge$samples)
  eBayes(lmFit(voom(x$dge, design), design))
})

# Check: limma-voom and edgeR should find mostly the same age genes
de_limma <- lapply(vfit_u, topTable, coef = 2, number = Inf, sort.by = "none")
agree <- t(sapply(keep_u, function(ct) {
  l <- rownames(de_limma[[ct]])[de_limma[[ct]]$adj.P.Val < par$fdr_cut]
  e <- rownames(qlf_u[[ct]])[qlf_u[[ct]]$FDR < par$fdr_cut]
  c(limma = length(l), edgeR = length(e), shared = length(intersect(l, e)))
}))
save_tsv(agree, "de_counts", "cell_type")

# TOST p-values, BH-adjusted over all tested genes in each cell type
tost_u <- lapply(vfit_u, function(f) {
  p <- tost_from_fit(f, 2)
  data.frame(logFC   = f$coefficients[, 2],
             p_equiv = p,
             q_equiv = p.adjust(p, "BH"),
             row.names = rownames(f$coefficients))
})
save_tsv(gonzalez_table(tost_u, function(t) t[gonzalez_genes, "q_equiv"]),
         "gonzalez_equiv_q", "gene")


## 7. Invariant gene sets -----------------------------------------------

# Permissive set. FILTERS: low variability (SD below the sd_quantile
# quantile) AND no age effect detected (edgeR FDR above fdr_cut).
# "No effect detected" is weak where a cell type has almost no DE genes.
invariant_u <- lapply(keep_u, function(ct) {
  s <- sd_u[[ct]]; d <- qlf_u[[ct]]
  g <- intersect(names(s), common_u)
  g[s[g] < quantile(s, par$sd_quantile, na.rm = TRUE) & d[g, "FDR"] > par$fdr_cut]
})
names(invariant_u) <- keep_u
permissive_all_u <- Reduce(intersect, invariant_u)

# Strict set. FILTERS: in the permissive set AND shown to be equivalent
# between ages (TOST, BH-adjusted p below fdr_cut).
invariant_tost_u <- lapply(keep_u, function(ct) {
  t <- tost_u[[ct]]
  g <- invariant_u[[ct]]
  g[t[g, "q_equiv"] < par$fdr_cut]
})
names(invariant_tost_u) <- keep_u
strict_all_u <- Reduce(intersect, invariant_tost_u)

# Genes that change with age in at least one cell type
var_u <- unique(age_tab$gene)

save_tsv(data.frame(cell_type  = keep_u,
                    n_tested   = sapply(pbu_list, function(x) nrow(x$dge)),
                    permissive = lengths(invariant_u),
                    strict     = lengths(invariant_tost_u)),
         "invariant_counts")
save_tsv(data.frame(gene = permissive_all_u), "permissive_all_cell_types")
save_tsv(gonzalez_table(invariant_u, function(x) gonzalez_genes %in% x),
         "gonzalez_in_permissive", "gene")

# FILTER (expression, González et al. filter 4): a gene is well expressed
# if its mean logCPM is above the mean of all tested genes in that cell type.
# Not part of the invariant sets; used to pick reference-gene candidates.
mean_u <- lapply(pbu_list, function(x) rowMeans(x$logcpm))
well_u <- lapply(mean_u, function(m) names(m)[m > mean(m)])

# One row per gene and cell type: the values behind each filter, and
# whether the gene is in the permissive and strict sets
gene_tab <- do.call(rbind, lapply(keep_u, function(ct) {
  g <- intersect(names(sd_u[[ct]]), common_u)
  data.frame(cell_type      = rep(ct, length(g)),
             gene           = g,
             mean_logcpm    = mean_u[[ct]][g],
             well_expressed = g %in% well_u[[ct]],
             sd             = sd_u[[ct]][g],
             age_fdr        = qlf_u[[ct]][g, "FDR"],
             equiv_q        = tost_u[[ct]][g, "q_equiv"],
             permissive     = g %in% invariant_u[[ct]],
             strict         = g %in% invariant_tost_u[[ct]],
             row.names = NULL)
}))
save_tsv(gene_tab, "invariant_genes")

# Reference-gene candidates: invariant with permissive filters AND well
# expressed, in every cell type
reference_all_u <- intersect(permissive_all_u, Reduce(intersect, well_u))
save_tsv(data.frame(gene = reference_all_u), "reference_candidates")

## 8. Sensitivity: equivalence bound ------------------------------------

# How many genes pass the strict set in every cell type at each bound
sens_bound <- data.frame(bound = unlist(par$bounds_test))
sens_bound$all_cell_types <- sapply(sens_bound$bound, function(b) {
  s <- lapply(keep_u, function(ct) {
    f <- vfit_u[[ct]]
    q <- p.adjust(tost_from_fit(f, 2, b), "BH")
    names(q) <- rownames(f$coefficients)
    g <- invariant_u[[ct]]
    g[q[g] < par$fdr_cut]
  })
  length(Reduce(intersect, s))
})
save_tsv(sens_bound, "sensitivity_bound")


## 9. Save results ------------------------------------------------------

# Everything Part C and the report need
saveRDS(list(keep_u = keep_u, common_u = common_u,
             qlf_u = qlf_u, tost_u = tost_u, sd_u = sd_u,
             invariant_u = invariant_u, invariant_tost_u = invariant_tost_u,
             permissive_all_u = permissive_all_u, strict_all_u = strict_all_u,
             reference_all_u = reference_all_u,
             var_u = var_u, sens_bound = sens_bound),
        file.path(out_dir, "part_a.rds"))

message("Part A done: ",
        length(var_u), " genes changing with age (in at least one cell type), ",
        length(permissive_all_u), " genes invariant with permissive filters, ",
        length(strict_all_u), " genes invariant with stricter filters, ",
        length(reference_all_u), " reference-gene candidates (in all cell types)")
