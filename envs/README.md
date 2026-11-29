# envs

Conda environment file for people who do not use Pixi.

- `environment.yml`: the `pipeline` environment (R, Bioconductor packages,
  Snakemake, Quarto), exported from `pixi.toml` with
  `pixi workspace export conda-environment -e pipeline envs/environment.yml`.
  It lists the packages but not the exact builds, so `pixi.lock` stays the
  source of truth for exact versions.
