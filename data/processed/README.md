# data/processed

Data derived from the raw data by the scripts. Rebuilt by `pixi run reproduce`,
so it is not committed to Git.

| File | Made by | What it is |
|------|---------|------------|
| `pseudobulk_unpaired.rds` | `scripts/part_a.R` | Pseudobulk counts per animal and cell type for the 16 unpaired animals, after the cell-type and gene filters (a list of edgeR `DGEList`s with logCPM) |
| `pseudobulk_all_animals.rds` | `scripts/part_b.R` | Pseudobulk counts per animal and cell type for all 50 animals, after the cell-type and gene filters (a list of edgeR `DGEList`s with logCPM); also used by Part C |
