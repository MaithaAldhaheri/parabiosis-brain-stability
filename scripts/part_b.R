# Part B: what parabiosis changes, using all 50 animals in six groups.
#
# Input:  data/raw/parabiosis_sce.rds, config/config.yaml,
#         results/part_a/part_a.rds (age genes, for the batch check)
# Output: data/processed/pseudobulk_all_animals.rds (used by Part C)
#         results/part_b/  (tables as .tsv; everything in part_b.rds)
#
# Group codes: first letter = the animal's age, second = its partner's age,
# X = not paired (see metadata/README.md). Animals in a pair are treated as
# independent; this is a stated limitation (see docs/decisions.md).
#
# Run from the project folder: pixi run part-b

suppressPackageStartupMessages({
  library(SingleCellExperiment)
  library(scuttle)
  library(edgeR)
  library(limma)
  library(yaml)
})

cfg <- read_yaml("config/config.yaml")
par <- cfg$analysis
GRP <- c("YX", "OX", "YY", "OO", "YO", "OY")

out_dir <- "results/part_b"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)

# Write a table to results/part_b/<name>.tsv; row names become a column
save_tsv <- function(x, name, row_name = NULL) {
  x <- as.data.frame(x)
  if (!is.null(row_name))
    x <- cbind(setNames(data.frame(rownames(x)), row_name), x)
  write.table(x, file.path(out_dir, paste0(name, ".tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)
}

# The contrasts tested, for any design whose first six columns are the groups
contrasts_for <- function(design) makeContrasts(
  age           = OX - YX,                # batch-confounded; Part A is the main age result
  surgery_young = YY - YX,                # surgery in young animals (share batches 1-2)
  surgery_old   = OO - OX,                # surgery in old animals (no shared batch)
  young_partner = OY - OO,                # young partner's effect on old animals, surgery matched
  old_partner   = YO - YY,                # old partner's effect on young animals, surgery matched
  RJV           = (OY - OX) - (OO - YX),  # the paper's rejuvenation contrast, for comparison
  AGA           = (YO - YX) - (YY - OX),  # the paper's aging-acceleration contrast, for comparison
  levels = design)

# edgeR quasi-likelihood F-test for every contrast in one fitted model
test_contrasts <- function(fit, cons) {
  res <- lapply(colnames(cons), function(cn)
    topTags(glmQLFTest(fit, contrast = cons[, cn]), n = Inf, sort.by = "none")$table)
  names(res) <- colnames(cons)
  res
}

# Number of significant genes per cell type (rows) and contrast (columns)
count_de <- function(res)
  t(sapply(res, function(r) sapply(r, function(d) sum(d$FDR < par$fdr_cut))))

# Genes significant for one contrast in at least one cell type
genes_in <- function(res, cn)
  unique(unlist(lapply(res, function(r) rownames(r[[cn]])[r[[cn]]$FDR < par$fdr_cut])))


## 1. Load data ---------------------------------------------------------

message("Part B: loading data")
sce <- readRDS(cfg$data$raw_file)
sce$animal    <- droplevels(sce$animal)
sce$cell_type <- droplevels(sce$cell_type)
n_p <- nlevels(sce$animal)


## 2. Cell types and batches --------------------------------------------

# FILTER (cell types): keep a cell type only if every animal contributes
# at least min_cells cells to it.
tab_p <- table(sce$cell_type, sce$animal)
animals_ok <- apply(tab_p, 1, function(x) sum(x >= par$min_cells))
keep_p <- names(which(animals_ok == n_p))

ct_p <- data.frame(cell_type   = rownames(tab_p),
                   total_cells = as.integer(rowSums(tab_p)),
                   min_animal  = apply(tab_p, 1, min),
                   animals_ok  = animals_ok,
                   kept        = rownames(tab_p) %in% keep_p)
save_tsv(ct_p[order(-ct_p$total_cells), ], "cell_types")
message("Part B: ", length(keep_p), " cell types kept: ", paste(keep_p, collapse = " "))

# Which batches the two groups of each comparison share. No shared batch
# means that comparison cannot be separated from batch.
grp <- unique(as.data.frame(colData(sce))[, c("animal", "animal_type", "batch")])
pairs <- list(c("YY", "YX"), c("OO", "OX"), c("OY", "OO"), c("YO", "YY"), c("OX", "YX"))
shared <- data.frame(
  comparison     = sapply(pairs, paste, collapse = " vs "),
  shared_batches = sapply(pairs, function(p)
    paste(sort(intersect(as.character(grp$batch[grp$animal_type == p[1]]),
                         as.character(grp$batch[grp$animal_type == p[2]]))),
          collapse = ", ")))
save_tsv(shared, "shared_batches")


## 3. Pseudobulk and normalisation --------------------------------------

# Sum counts per animal and cell type. The replicate is the animal.
sce_sub <- sce[, sce$cell_type %in% keep_p]
pbp <- aggregateAcrossCells(sce_sub, ids = colData(sce_sub)[, c("cell_type", "animal")])
rm(sce, sce_sub)

# FILTER (genes): filterByExpr keeps genes with enough counts in enough
# animals, separately for each cell type.
pbp_list <- lapply(keep_p, function(ct) {
  cols <- pbp$cell_type == ct
  y <- DGEList(counts  = counts(pbp)[, cols],
               samples = as.data.frame(colData(pbp)[cols, ]))
  y$samples$animal_type <- factor(y$samples$animal_type, levels = GRP)
  y$samples$batch       <- droplevels(factor(y$samples$batch))
  colnames(y) <- as.character(y$samples$animal)
  keep <- filterByExpr(y, group = y$samples$animal_type)
  y <- normLibSizes(y[keep, , keep.lib.sizes = FALSE])
  list(dge = y, logcpm = cpm(y, log = TRUE))
})
names(pbp_list) <- keep_p
saveRDS(pbp_list, "data/processed/pseudobulk_all_animals.rds")

# Genes that pass the expression filter in every kept cell type
common_p <- Reduce(intersect, lapply(pbp_list, function(x) rownames(x$dge)))


## 4. Parabiosis contrasts ----------------------------------------------

message("Part B: differential expression")

# One model per cell type with all six groups, so every contrast shares
# the same normalisation and dispersion. Batch is not in this model.
qlf_p <- lapply(pbp_list, function(x) {
  design <- model.matrix(~ 0 + animal_type, data = x$dge$samples)
  colnames(design) <- GRP
  fit <- glmQLFit(estimateDisp(x$dge, design), design)
  test_contrasts(fit, contrasts_for(design))
})
contrast_names <- names(qlf_p[[1]])

de_counts <- count_de(qlf_p)
save_tsv(de_counts, "de_counts", "cell_type")

# All significant genes (FDR below fdr_cut), every contrast and cell type
de_genes <- do.call(rbind, lapply(keep_p, function(ct)
  do.call(rbind, lapply(contrast_names, function(cn) {
    d <- qlf_p[[ct]][[cn]]
    d <- d[d$FDR < par$fdr_cut, c("logFC", "FDR")]
    data.frame(contrast = rep(cn, nrow(d)), cell_type = rep(ct, nrow(d)),
               gene = rownames(d), d, row.names = NULL)
  }))))
save_tsv(de_genes[order(de_genes$contrast, de_genes$cell_type, de_genes$FDR), ], "de_genes")


## 5. Check: the same contrasts with batch in the model -----------------

# OY and YO animals were processed across the batches, which links every
# batch to every group, so batch can be estimated even though YX and OX
# never share a batch. This assumes batch shifts every group equally.
# A contrast that loses most of its genes here was mostly batch.
qlf_pb <- lapply(pbp_list, function(x) {
  design <- model.matrix(~ 0 + animal_type + batch, data = x$dge$samples)
  colnames(design)[seq_along(GRP)] <- GRP
  stopifnot(qr(design)$rank == ncol(design))
  fit <- glmQLFit(estimateDisp(x$dge, design), design)
  test_contrasts(fit, contrasts_for(design))
})

de_counts_b <- count_de(qlf_pb)
save_tsv(de_counts_b, "de_counts_batch", "cell_type")

# For each contrast: genes found without batch, with batch, and in both.
# Low overlap means the gene list depends on the model.
overlap <- t(sapply(contrast_names, function(cn) {
  a <- genes_in(qlf_p, cn); b <- genes_in(qlf_pb, cn)
  c(no_batch = length(a), with_batch = length(b), both = length(intersect(a, b)))
}))
save_tsv(overlap, "batch_overlap", "contrast")

# Part A age genes (16 animals, batch confounded) that are still age genes
# once batch is adjusted for, using all 50 animals
part_a <- readRDS("results/part_a/part_a.rds")
age_b  <- genes_in(qlf_pb, "age")
save_tsv(data.frame(part_a         = length(part_a$var_u),
                    batch_adjusted = length(age_b),
                    both           = length(intersect(part_a$var_u, age_b))),
         "age_genes_vs_part_a")


## 6. Save results ------------------------------------------------------

saveRDS(list(keep_p = keep_p, common_p = common_p,
             qlf_p = qlf_p, qlf_pb = qlf_pb,
             de_counts = de_counts, de_counts_b = de_counts_b,
             overlap = overlap),
        file.path(out_dir, "part_b.rds"))

message("Part B done: ",
        length(genes_in(qlf_p, "young_partner")), " genes changed by a young partner, ",
        length(genes_in(qlf_p, "old_partner")), " by an old partner, ",
        length(genes_in(qlf_p, "surgery_young")), " by surgery in young animals ",
        "(in at least one cell type, without batch adjustment)")
