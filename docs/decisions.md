# Decision log

Choices made in this project, why, and what else was considered.

## Scope

- **The question.** Which genes keep stable expression in the mouse brain
  across age, and do they stay stable under parabiosis? Stable genes are
  candidate reference genes, and the analysis tests a published list of nine
  age-invariant genes (González et al.). The analysis has three parts:
  - Part A, age: young vs old unpaired animals (8 YX, 8 OX). These animals come
    from the lab's earlier aging study (Ximerakis et al. 2019) and were
    processed again with the parabiosis animals.
  - Part B, parabiosis: what surgery, a young partner and an old partner change.
  - Part C, stability: which genes stay stable across all six groups at once.

## Environment

- **R.** The data is a Bioconductor `SingleCellExperiment` and the
  analysis uses edgeR and limma. 

- **Two environments.** The default environment (R,
  Quarto, knitr) installs on Linux, macOS and Windows. The `pipeline`
  environment adds the Bioconductor packages and Snakemake, which have no
  Windows builds, so it is limited to Linux and macOS. Windows users can run
  the analysis through WSL2 or the container.

- **Container built from the lock file.** The Docker image installs the
  `pipeline` environment from `pixi.lock`, so it has exactly the same
  software as the Pixi environment. It is built for Linux x86_64
  (`--platform linux/amd64`), the platform the lock file and GitHub use. The
  saved image is attached to the GitHub release rather than pushed to a
  container registry, so no extra account or token is needed. Running the
  workflow in the container gave the same results as on macOS. The image
  also runs graphviz's setup step (`dot -c`) when it is built, so the
  workflow graph can be drawn inside the container.

## Data

- **Download the single file directly instead of through ExperimentHub's
  cache, without the MouseAgingData package.** `parabiosis10x()` loads one file (`MouseAgingData/parabiosis_sce.rds`).
  Its direct address (`fetch/9550`) was looked up from ExperimentHub's own
  metadata for record `EH9484`. A direct download gives one visible file with
  one checksum, and no hidden cache that can break between package versions.

- **SHA-256 is the reference checksum.** ExperimentHub publishes no
  checksum, so there is no provider value to check against.

## Analysis

- **Thresholds were set before looking at the results.** At least 20 cells per
  animal for a cell type, the lowest quarter of SDs for "low variability", an
  equivalence bound of 0.25 on the log2 scale (about 19%) and FDR 0.05 were
  kept from the original analysis and not tuned to the results. All are in
  `config/config.yaml`, and the bound is also tested at 0.5 and 0.75.

- **edgeR for differential expression, limma-voom for equivalence.** The
  edgeR quasi-likelihood test gives the main DE results, as in Ximerakis et al.
  (2023). The equivalence test needs a standard error for each gene's change,
  which limma-voom provides, so it uses a limma-voom fit of the same data. The
  two methods find largely the same age genes, which is checked in Part A.

- **Variability is measured as the SD of logCPM.** The analysis in this project
  adapts the filters González et al. defined for finding age-invariant genes.
  Initially, this analysis followed their CV filter (SD divided by the mean),
  which they compute on log2 expression, by keeping genes with a logCPM CV
  below 20%. On the pseudobulk data here, 96–100% of genes pass that cutoff in
  every Part A cell type, so it does not select for low variability. A CV on
  log values is also biased as logCPM is already a relative scale (an SD of 0.2
  means about 15% variation between animals at any expression level), and
  dividing by the mean of logCPM penalises low expression a second time. Two
  genes with the same SD of 0.2 but mean logCPM 2 and 10 get CVs of 10% and 2%,
  so the highly expressed gene looks five times more stable when it is not.
  This analysis therefore ranks genes by the SD of logCPM and calls the
  lowest-varying quarter of genes "low variability", instead of using a fixed
  20% cutoff.

- **Equivalence testing.** To find age-invariant genes, non-significance
  (FDR > 0.05) is not enough. Further analysis is needed to confirm that the
  genes are actually age-invariant, and not that a change was too small to
  detect. Two one-sided tests (TOST) were used for this: one checks that the
  change with age is above −19% and the other that it is below +19%, a bound of
  0.25 on the log2 scale (2^0.25 ≈ 1.19). A gene passes only if both are shown. 
  The equivalence p-values are BH-adjusted, like the DE results. With 8
  animals per group almost no gene passes at ±19%, so the data cannot confirm
  stability at that level; bounds of 0.5 (±41%) and 0.75 (±68%) are reported
  as a sensitivity check.

- **Batch is confounded with age.** Batches are separate processing runs, and
  the young and old unpaired animals (YX, OX) were never processed in the same
  batch, so Part A cannot separate age from batch. The main Part B/C model
  ignores batch and a second model that adjusts for it is run as a check. This is
  possible because the parabiosis groups span the batches (OY animals are in
  all five, YO in batches 1–4), so the model can estimate each batch's effect,
  assuming it shifts every group equally. Part C keeps the main model, since
  batch only adds variation, which makes it harder, not easier, for a gene to
  count as stable.

- **The strict set builds on the permissive set.** A gene passes as strictly
  invariant if it has low variability between animals, no detected change with
  age, and is shown by the equivalence test to change by less than the bound.
  Requiring all three fits the aim of finding candidate reference genes, which
  must be both unchanged with age and consistent between animals.

- **Reference-gene candidates use González et al.'s expression filter.** A
  gene is well expressed if its mean logCPM is above the mean of all tested
  genes in that cell type, which is their filter 4. González et al. require
  this so that a reference gene can be measured reliably, for example by
  RT-qPCR. The filter is not part of the invariant sets, which only ask whether
  a gene changes. Instead, it marks which invariant genes could be used as
  reference genes. Their other filters are not used. The requirement that a
  gene is expressed in every sample is replaced by filterByExpr. Outlier
  samples matter less here because cells are summed per animal. Their test for
  correlation with age needs samples across the lifespan, while this dataset
  has only two ages. Their validation in a second dataset is not possible
  because there is no second dataset.

- **Parabiosis contrasts: young-partner and old-partner effects are the main
  result; the paper's RJV/AGA are reported for comparison only.** Part B also
  computes RJV = (OY−OX)−(OO−YX) and AGA = (YO−YX)−(YY−OX) exactly as the paper
  defines them, so the gene counts can be compared with the paper's 442 and
  155. RJV equals (OY−OO)−(OX−YX), the partner effect minus the age effect, so
  it is large for any gene that changes with age.

- **Paired animals are a limitation.** Animal IDs and batches suggest
  which animals were joined (for example `OO1L`/`OO1R`, `YO1X`/`OY1X`), but the paper
  does not define the IDs. Animals in an isochronic pair share blood and sit in
  the same group, so they are not fully independent; the models treat them as
  independent, which may make Part B results look more certain than they are.


## Workflow

- **Snakemake runs the workflow; Pixi tasks call Snakemake.** The steps were
  first chained as Pixi tasks, then moved into `workflow/Snakefile`, which
  reruns a step only when its script, settings or input data change. The task
  names stayed the same, so the README instructions did not change. The
  download rule has no inputs, so it runs only when the raw file is missing.

- **The rule graph and the version list are made by `reproduce`, not
  committed.** Both can be made again from the code, so they are not stored
  in Git. `reproduce` draws the rule graph first, so the report can show it,
  and the report leaves the figure out when the graph has not been drawn.
  The rule graph task runs `dot -c` before drawing, which sets up graphviz's
  image formats inside the environment, because Pixi skips that setup when
  it installs graphviz.
