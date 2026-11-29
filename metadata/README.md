# metadata

Small text files that describe the raw data. They are committed to Git.
Each section below says how its file was made.

## Where the data comes from

Processed 10x Genomics single-cell RNA-seq of the mouse brain from
Ximerakis & Holton et al. (2023), *Nature Aging* 3:327–345,
doi:10.1038/s43587-023-00373-6. Original data: GEO
[GSE222510](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE222510).

The file used here is the processed `SingleCellExperiment` object distributed
through Bioconductor ExperimentHub by the MouseAgingData package
(record `EH9484`, title `Parabiosis10x`, path `MouseAgingData/parabiosis_sce.rds`).
Its direct download address is `https://experimenthub.bioconductor.org/fetch/9550`.

## `sources.tsv`

One row per file to download. Tab-separated.

| Column | Meaning |
|--------|---------|
| `name` | Short name of the source |
| `url` | Direct download address |
| `md5` | Checksum published by the provider; `none` because ExperimentHub does not publish one |
| `unpack` | How to unpack the download; `none` because the file is used as is |
| `dest` | Where the file is saved |

## `checksums.sha256`

SHA-256 checksum of every raw file, in the format `<sha256>  <path>`.
Made with `shasum -a 256 data/raw/parabiosis_sce.rds > metadata/checksums.sha256`.
Check with `shasum -a 256 -c metadata/checksums.sha256` (or `sha256sum -c` on Linux).
ExperimentHub publishes no checksum, so there is no provider value to check
against. The SHA-256 recorded here (from the download on 2026-11-25) is the
value every later download must match.

## `samples.tsv`

One row per animal (50 animals). Tab-separated. Made once from the cell
annotations (`colData`) of the raw file, with:

```bash
pixi run -e pipeline Rscript -e '
suppressMessages(library(SingleCellExperiment))
x  <- readRDS("data/raw/parabiosis_sce.rds")
cd <- as.data.frame(colData(x))
s  <- unique(cd[, c("animal", "animal_type", "batch")])
s$n_cells <- as.integer(table(cd$animal)[as.character(s$animal)])
code <- as.character(s$animal_type)
s$age     <- ifelse(substr(code, 1, 1) == "Y", "young", "old")
s$partner <- c(X = "none", Y = "young", O = "old")[substr(code, 2, 2)]
s <- s[order(s$animal_type, s$animal), c("animal", "animal_type", "age", "partner", "batch", "n_cells")]
names(s)[2] <- "group"
write.table(s, "metadata/samples.tsv", sep = "\t", quote = FALSE, row.names = FALSE)'
```

| Column | Meaning |
|--------|---------|
| `animal` | Animal ID as in the dataset |
| `group` | Experimental group (see codes below) |
| `age` | Age of the animal: `young` or `old` |
| `partner` | Age of the parabiosis partner: `young`, `old`, or `none` (not paired) |
| `batch` | Processing batch |
| `n_cells` | Number of cells from this animal in the dataset |

Group codes: first letter = the animal's age, second letter = its partner's age,
`X` = not paired.

| Code | Animal | Partner | Meaning |
|------|--------|---------|---------|
| `YX` | young | none | young, unpaired |
| `OX` | old | none | old, unpaired |
| `YY` | young | young | young, isochronic pair |
| `OO` | old | old | old, isochronic pair |
| `YO` | young | old | young, heterochronic pair |
| `OY` | old | young | old, heterochronic pair |
