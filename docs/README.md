# docs

Documentation that does not fit in the main README.

- `decisions.md`: the choices made in this project (environment, data,
  analysis) and why they were made.
- `structure.md`: the folder layout of the repository.
- `software-versions.txt`: every package in the environment with its exact
  version, exported from `pixi.lock` with `pixi list -e pipeline --explicit`.
- `rulegraph.svg` (and `rulegraph.dot`): the Snakemake rule graph, made with
  `pixi run -e pipeline snakemake --rulegraph`.
