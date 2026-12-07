# results

Made by the analysis scripts and rebuilt by `pixi run reproduce`;
`pixi run clean` deletes them. Tables are
tab-separated (`.tsv`). Each part also saves all its results in one `.rds`
file, which the report reads.

## part_a/ (age, unpaired animals)

| File | Contents |
|------|----------|
| `cell_types.tsv` | Cells per cell type and whether the cell type was kept |
| `age_genes.tsv` | Differentially expressed genes with age, per cell type |
| `de_counts.tsv` | Number of age genes per cell type found by limma-voom, by edgeR, and by both |
| `control_genes.tsv` | Expression of Gpnmb and Asxl3 in young and old animals, per cell type |
| `invariant_counts.tsv` | Genes tested and permissive and strict invariant genes, per cell type |
| `invariant_genes.tsv` | One row per gene and cell type: expression, SD, FDR, equivalence p-value, and invariant-set membership |
| `permissive_all_cell_types.tsv` | Genes invariant with permissive filters in every cell type |
| `reference_candidates.tsv` | Genes invariant with permissive filters and well expressed in every cell type |
| `gonzalez_sd_percentile.tsv` | SD rank of the nine González et al. genes, per cell type |
| `gonzalez_logfc.tsv` | Change with age (log2) of the nine González et al. genes, per cell type |
| `gonzalez_fdr.tsv` | FDR of the age change of the nine González et al. genes, per cell type |
| `gonzalez_equiv_q.tsv` | Adjusted equivalence p-value of the nine González et al. genes, per cell type |
| `gonzalez_in_permissive.tsv` | Permissive-set membership of the nine González et al. genes, per cell type |
| `sensitivity_bound.tsv` | Strict invariant genes in every cell type at each equivalence bound |
| `part_a.rds` | All Part A results |

## part_b/ (parabiosis, all animals)

| File | Contents |
|------|----------|
| `cell_types.tsv` | Cells per cell type and whether the cell type was kept |
| `shared_batches.tsv` | Batches shared by the two groups of each comparison |
| `de_counts.tsv` | Significant genes per cell type and comparison, without batch in the model |
| `de_genes.tsv` | All significant genes, per comparison and cell type |
| `de_counts_batch.tsv` | Significant genes per cell type and comparison, with batch in the model |
| `batch_overlap.tsv` | Significant genes per comparison without batch, with batch, and in both models |
| `age_genes_vs_part_a.tsv` | Number of Part A age genes that are still age genes after batch adjustment |
| `part_b.rds` | All Part B results |

## part_c/ (stability across all six groups)

| File | Contents |
|------|----------|
| `any_change_counts.tsv` | Number of genes where at least one group differs, per cell type |
| `any_change_genes.tsv` | Genes where at least one group differs, per cell type |
| `invariant_counts.tsv` | Permissive and strict invariant genes, per cell type |
| `invariant_genes.tsv` | One row per gene and cell type: expression, SD, FDR, worst equivalence p-value, and invariant-set membership |
| `permissive_all_cell_types.tsv` | Genes invariant with permissive filters in every cell type |
| `reference_candidates.tsv` | Genes invariant with permissive filters and well expressed in every cell type |
| `part_a_vs_part_c.tsv` | Invariant genes from Part A and/or Part C, marked by part and by reference-candidate status in both |
| `gonzalez_sd_percentile.tsv` | SD rank of the nine González et al. genes, per cell type |
| `gonzalez_in_sets.tsv` | Invariant-set membership (permissive, strict, strict in all but one) of the nine González et al. genes in all cell types |
| `sensitivity_bound.tsv` | Strict invariant genes in every cell type at each equivalence bound |
| `part_c.rds` | All Part C results |
