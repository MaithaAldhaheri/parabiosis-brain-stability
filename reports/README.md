# reports

The Quarto report that turns the results into a document.

| File | What it is |
|------|------------|
| `parabiosis-report.qmd` | The report. Every number, table and figure is computed from `results/` when it renders |
| `references.bib` | References cited in the report |

Render with `pixi run report` (after the analysis) or `pixi run reproduce`
(everything from the raw data). The rendered `parabiosis-report.html` is rebuilt from the pixi tasks.
