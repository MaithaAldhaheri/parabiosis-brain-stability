# reports

The Quarto report that turns the results into a document.

| File | What it is |
|------|------------|
| `parabiosis-report.qmd` | The report. Every number, table and figure is computed from `results/` when it renders |
| `references.bib` | References cited in the report |

Render with `pixi run report`, which first runs any analysis step whose
output is missing and rebuilds `parabiosis-report.html`. The workflow graph
at the end of the report appears once `pixi run rulegraph` has been run, as
`pixi run reproduce` does.
