# scbench-r plus bixverse and manifoldsR, built from their release tags.
#   docker build -f docker/bixverse-r.Dockerfile -t scbench-bixverse-r .
FROM scbench-r
RUN Rscript -e 'remotes::install_github("bixverse/manifoldsR@v0.9.0", upgrade = "never", Ncpus = 8); stopifnot(packageVersion("manifoldsR") == "0.9.0")'
RUN Rscript -e 'remotes::install_github("bixverse/bixverse@v0.11.0", upgrade = "never", Ncpus = 8); stopifnot(packageVersion("bixverse") == "0.11.0", packageVersion("manifoldsR") == "0.9.0")'
