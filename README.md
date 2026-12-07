# Gene Stability in the Aging and Parabiosed Mouse Brain
Pseudobulk analysis of mouse brain scRNA-seq (Ximerakis et al. 2023) testing which genes stay stable across age, surgery, and parabiosis partner age.
Author: Maitha Aldhaheri ([ORCID 0009-0002-4798-7482](https://orcid.org/0009-0002-4798-7482))

[![Reproduce](https://github.com/MaithaAldhaheri/parabiosis-brain-stability/actions/workflows/reproduce.yml/badge.svg)](https://github.com/MaithaAldhaheri/parabiosis-brain-stability/actions/workflows/reproduce.yml) [![DOI](https://sandbox.zenodo.org/badge/DOI/10.5072/zenodo.651552.svg)](https://sandbox.zenodo.org/records/651552)

## Overview

Studies of the aging transcriptome usually look for genes that change with
age. Genes that do not change are also useful as they are candidate reference
genes for normalizing gene expression in aging studies. This report asks which 
genes keep stable expression in the mouse brain across age. It additionally asks 
whether they stay stable under parabiosis, a surgery that joins two mice so they
share blood.

The analysis uses pseudobulk single-cell RNA-seq from 50 mice in six groups
(young and old, unpaired or joined to a young or old partner) and has three
parts:

- **Part A, age:** young vs old unpaired animals.
- **Part B, parabiosis:** what surgery and a young or old partner change.
- **Part C, stability:** which genes stay stable across all six groups.

## Key Findings

- **Age.** 1084 genes changed with age in at least one of eight brain cell
  types. 131 genes showed no change and low variability in every cell type,
  and 124 of them are also well expressed, which makes them candidate
  reference genes.
- **Small changes cannot be ruled out.** A stricter test asked whether a
  gene's expression stayed within 19% between young and old animals. No
  gene passed it in every cell type. With only 8 animals per group, the data
  are not precise enough to rule out small changes, so "stable" here means
  no change was detected, not that the gene is proven unchanged.
- **Parabiosis.** A young partner changed 161 genes in old animals, and an
  old partner changed none in young animals. Most of these effects shrank
  once batch was added to the model, so which genes respond depends on how
  batch is handled.
- **Stable across all six groups.** 79 genes were stable in both the age
  comparison and across all six groups, and 75 of them were candidate
  reference genes in both.
- **Published age-invariant genes.** None of the nine genes from González et
  al. (2025) is among the final candidates.

Full results, tables and figures are in the report.

## Related Publications

This project has no publication of its own. The data come from
Ximerakis & Holton et al. (2023), *Nature Aging* 3:327–345,
doi:[10.1038/s43587-023-00373-6](https://doi.org/10.1038/s43587-023-00373-6).
The filters for invariant genes are adapted from González et al. (2025),
*Aging* 17(1), doi:[10.18632/aging.206192](https://doi.org/10.18632/aging.206192).
The results are written up in the Quarto report (`reports/parabiosis-report.qmd`).

## Repository Contents

- `scripts/`: the R scripts for the download and Parts A, B and C
- `workflow/Snakefile`: the Snakemake workflow that runs every step
- `containers/`: Dockerfile and Apptainer recipe
- `envs/environment.yml`: conda export of the environment
- `config/config.yaml`: all analysis settings and gene lists
- `metadata/`: data source, checksum, sample table and data dictionary
- `reports/`: the Quarto report and its references
- `docs/decisions.md`: every analysis choice and why it was made
- `pixi.toml` and `pixi.lock`: the exact software environment

See [`docs/structure.md`](docs/structure.md) for the full folder layout.

## Hardware Requirements

- Linux or macOS (Intel or Apple silicon) to run the analysis. The base
  environment (R and Quarto) also installs on Windows, but the Bioconductor
  packages the analysis needs do not. On Windows, use WSL2 or the container in
  `containers/`.
- About 4 GB of disk: 3.4 GB for the software environments, 370 MB for the
  raw data, and under 100 MB for the outputs.
- At least 8 GB of RAM (peak use is about 5 GB).
- An internet connection for the first run (software and data downloads).

The analysis and report take about 1 minute on a recent laptop, after the
environment is installed and the data downloaded.

## Reproducing the Analysis

Install [Pixi](https://pixi.prefix.dev/latest/) and Git, then:

```bash
git clone https://github.com/MaithaAldhaheri/parabiosis-brain-stability.git
cd parabiosis-brain-stability
pixi install --locked   # builds the exact environment recorded in pixi.lock
pixi run dry-run        # optional: lists the steps that will run
pixi run reproduce      # downloads the data and rebuilds every result and the report
pixi run clean          # optional: deletes all outputs, keeps the raw data
```

When the run finishes, open `reports/parabiosis-report.html` in any browser to read the results.

`pixi run reproduce` runs the Snakemake workflow in `workflow/Snakefile`,
which runs the first five tasks below in order. Each task can also be run on
its own, and Snakemake first runs any earlier step whose output is missing:

| Task | What it does |
|------|--------------|
| `pixi run download` | Downloads the raw data and checks its SHA-256 |
| `pixi run part-a` | Part A: age effect in the unpaired animals |
| `pixi run part-b` | Part B: what parabiosis changes |
| `pixi run part-c` | Part C: genes stable across all six groups |
| `pixi run report` | Renders the Quarto report |
| `pixi run dry-run` | Lists the workflow steps that would run, without running them |
| `pixi run clean` | Deletes all results, the report and the docs files, but keeps the raw data |

`pixi run reproduce` also makes two documentation files in `docs/`: the
workflow drawn as a graph (`pixi run rulegraph`) and the version of every
package (`pixi run versions`). Both tasks can also be run on their own.

A GitHub Action (`.github/workflows/reproduce.yml`) runs `pixi run reproduce`
on a fresh clone on every push.

## Container

A Docker image with the same software, built from `pixi.lock` (the
`pipeline` environment, Linux x86_64). Build it from this folder:

```bash
docker build --platform linux/amd64 -f containers/Dockerfile -t parabiosis-brain-stability:1.0.2 .
```

or load the saved image attached to the GitHub release:

```bash
docker load -i parabiosis-brain-stability_1.0.2.tar.gz
```

Then draw the workflow graph and run the whole workflow inside it, with this
folder mounted:

```bash
docker run --rm --platform linux/amd64 -v "$PWD":/work -w /work parabiosis-brain-stability:1.0.2 bash -c "snakemake --rulegraph > docs/rulegraph.dot && dot -Tsvg docs/rulegraph.dot -o docs/rulegraph.svg && snakemake --cores 1"
```

On Linux, add `--user "$(id -u):$(id -g)"` so the output files belong to you.
The container gives the same results as the Pixi environment on macOS (about
2 minutes on an Apple silicon laptop, under emulation). It makes everything
`pixi run reproduce` makes except the version list, which needs Pixi. Image
ID: `sha256:b98360f55211d79e109fe3aa66130777937f74e3642768733461f79b17d4b079`.

## Expected Outputs

- `reports/parabiosis-report.html`: the report, with all results, tables and
  figures.
- `results/part_a/`, `results/part_b/`, `results/part_c/`: result tables
  (`.tsv`) and saved results (`.rds`) for each part.
- `data/processed/`: the pseudobulk data used by the analysis.

To check a run, the last line of each step should report:

| Step | Expected |
|------|----------|
| Part A | 1084 genes changing with age, 131 invariant (permissive), 0 (strict), 124 reference-gene candidates |
| Part B | 161 genes changed by a young partner, 0 by an old partner, 2 by surgery in young animals |
| Part C | 293 invariant (permissive), 0 (strict), 290 reference-gene candidates; 79 invariant in both parts, 75 of them candidates in both |

## Data

Processed 10x Genomics single-cell RNA-seq from the mouse brain parabiosis
study of Ximerakis & Holton et al. (2023): 105,329 cells, 20,905 genes,
50 animals in six groups. `pixi run download` fetches it into `data/raw/` and
checks it against the SHA-256 checksum in `metadata/checksums.sha256`.
Sample information and a data dictionary are in `metadata/`.

### Data and code availability

The data are public. The authors deposited the raw data in NCBI GEO under
accession [GSE222510](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE222510);
the study can also be explored on the Broad Single Cell Portal
([SCP2011](https://singlecell.broadinstitute.org/single_cell/study/SCP2011/aging-mouse-brain-parabiosis)).
This project uses the processed object from Bioconductor ExperimentHub
(record `EH9484`, downloaded from
`https://experimenthub.bioconductor.org/fetch/9550`; SHA-256 in
`metadata/checksums.sha256`), distributed by the MouseAgingData package
(Artistic-2.0). GEO data carry no formal license as NCBI places no
restrictions on their use or distribution, but submitters may hold rights in
their data ([GEO disclaimer](https://www.ncbi.nlm.nih.gov/geo/info/disclaimer.html)).
Please cite the original study when reusing them.

The raw data are not stored in this repository. The code is in this
repository, and each submitted version is a tagged GitHub release.

## How to cite

See `CITATION.cff`. GitHub shows a "Cite this repository" button for it.
Each release is archived on the Zenodo sandbox, a test service:
DOI 10.5072/zenodo.651552 (all versions), record at
<https://sandbox.zenodo.org/records/651552>. Sandbox DOIs are not
registered, so use the record link instead of doi.org.

## Contact

Open an issue on this repository, or email Maitha Aldhaheri at
maitha.aldhaheri@mbzuai.ac.ae.

## Contributing

Bug reports and suggestions are welcome as issues. See
[`CONTRIBUTING.md`](CONTRIBUTING.md) for how to contribute,
[`CONTRIBUTORS.md`](CONTRIBUTORS.md) for who has contributed, and
[`CODE_OF_CONDUCT.md`](CODE_OF_CONDUCT.md) for the code of conduct.

## License

Code: MIT, see `LICENSE`. Text (this README and the report): CC-BY-4.0.
Data: see [Data and code availability](#data-and-code-availability).

---
Project layout generated from the Reproducible and Open Science project template
(<https://github.com/khan-lab/cbio7501-f26/tree/main/templates/cookiecutter-repro-project>).
