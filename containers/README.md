# containers

Container recipes for this project's software, built from `pixi.lock`.

- `Dockerfile`: builds a Docker image of the `pipeline` environment (R,
  Bioconductor packages, Snakemake, Quarto) for Linux x86_64. Build and run
  commands are in the main README (Container section).
- `apptainer.def`: builds an Apptainer image from the local Docker image, for
  HPC clusters. Not tested, as Apptainer needs Linux.

The saved image (`parabiosis-brain-stability_1.0.0.tar.gz`) is attached to the
GitHub release; it is not stored in the repository.

Later releases that do not change `pixi.lock` use the same image, so its
version stays 1.0.0.
