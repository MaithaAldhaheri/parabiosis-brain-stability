# scripts

Analysis code (R). Each script is run by a rule in `workflow/Snakefile`; run
it through its Pixi task from the project folder, which calls Snakemake in the
project's `pipeline` environment:

| Script | Task | What it does |
|--------|------|--------------|
| `download_data.R` | `pixi run download` | Downloads the raw data, checks its SHA-256, makes it read-only |
| `part_a.R` | `pixi run part-a` | Part A: age effect in the unpaired animals → `data/processed/pseudobulk_unpaired.rds`, `results/part_a/` |
| `part_b.R` | `pixi run part-b` | Part B: what parabiosis changes, with a batch-adjusted check → `data/processed/pseudobulk_all_animals.rds`, `results/part_b/` |
| `part_c.R` | `pixi run part-c` | Part C: genes stable across all six groups, compared with Part A → `results/part_c/` |

`pixi run reproduce` runs all steps in order. Settings come from
`config/config.yaml`.
