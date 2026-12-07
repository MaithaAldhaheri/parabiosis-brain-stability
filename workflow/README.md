# workflow

`Snakefile`: the whole analysis as a Snakemake workflow (download → Part A →
Part B → Part C → report). Each rule runs one script from `scripts/`, or
renders the report. Snakemake reruns a step only when its script,
`config/config.yaml` or its input data has changed.

Run through Pixi from the project folder: `pixi run reproduce` for everything,
or a single step with `pixi run part-a` and so on. The rule graph is drawn into `docs/rulegraph.svg` by `pixi run rulegraph`,
which `pixi run reproduce` runs first.
