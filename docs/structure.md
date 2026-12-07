# Project structure

| Folder | Contents | Source |
|--------|----------|--------|
| `data/raw/` | The raw data file (read-only) | Downloaded by `pixi run download` |
| `data/processed/` | Pseudobulk data | Made by the analysis scripts |
| `metadata/` | Data source, checksum, sample table, data dictionary | Written by hand |
| `scripts/` | Analysis code (R) | Written by hand |
| `config/` | Analysis settings (`config.yaml`) | Written by hand |
| `workflow/` | Snakemake pipeline | Written by hand |
| `reports/` | Quarto report and its references | Written by hand; the HTML is made by `pixi run report` |
| `results/` | Result tables and saved results | Made by the analysis scripts |
| `docs/` | Decision log, project structure, software versions, rule graph | Written by hand; software versions and rule graph made by `pixi run versions` and `pixi run rulegraph` |
| `containers/` | Dockerfile and Apptainer recipe | Written by hand |
| `envs/` | Conda environment exports | Exported from `pixi.toml` |
| `notebooks/` | Not used | — |

Each folder has its own `README.md` with more detail. Downloaded and generated
files are not stored in the repository; `pixi run reproduce` recreates them.
