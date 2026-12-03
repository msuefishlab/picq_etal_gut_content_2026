# Container images

The pipeline runs its tools from three Singularity (Apptainer) images. The `.sif` files are not in the repository:
build or pull each one into `images/`, where `config.env` expects it.

| `config.env` variable | file | used by |
|---|---|---|
| `qiime_image` | `images/qiime2.sif` | steps 01–06 (QIIME 2 amplicon 2024.10) |
| `mkcoinr_image` | `images/mkcoinr.sif` | step 04 (mkCOInr scripts, at `mkcoinr_path` = `/opt/mkCOInr/scripts/`) |
| `rimage` | `images/r4guts.sif` | step 06 (`filterVsearch_nbClassifier.R`) and step 07 |

Building a `.sif` needs root or `--fakeroot`; where neither is available, build it on another machine and copy it
over.

## qiime2.sif

`qiime2_mod.def` starts from the official image `quay.io/qiime2/amplicon:2024.10` and copies QIIME 2's q2cli cache
directory into the image. From the repository root:

```bash
singularity build --fakeroot images/qiime2.sif images/qiime2_mod.def
```

The step scripts bind a writable directory over the q2cli cache (`--bind $TMPDIR:/home/qiime2/q2cli`, or
`$SCRATCH/tmp` in some step 02, 03 and 06 scripts), so QIIME 2 can write its cache while the image stays
read-only.

## r4guts.sif

R 4.4.0 (`rocker/verse:4.4.0`), Bioconductor 3.20 and the exact package versions in `renv.lock`, plus the TeX Live
packages the step-07 Rmds that knit to PDF need. The image is published on Docker Hub as
`jasongallant/r4guts:4.4.0`:

```bash
singularity pull images/r4guts.sif docker://jasongallant/r4guts:4.4.0
```

Or build it from `Dockerfile` + `renv.lock` (and `check_latex.tex`):

```bash
cd images
docker build --platform linux/amd64 -t r4guts:4.4.0 .
singularity build r4guts.sif docker-daemon://r4guts:4.4.0
```

The build restores `renv.lock`, stops if any installed package version differs from the lock file, installs the
LaTeX packages, and compiles `check_latex.tex` with xelatex, so a missing LaTeX package fails the build rather than a
later knit.

`runr4guts.sh` starts RStudio Server from `r4guts.sif` for interactive work: it finds a free port, prints the SSH
tunnel command and a one-time password, and keeps its session files under `images/.rstudio-rocker/`.

## mkcoinr.sif

`mkcoinr.Dockerfile` installs BLAST, VSEARCH, cutadapt and nsdpy in a Miniconda environment and clones mkCOInr
(https://github.com/meglecz/mkCOInr) into `/opt/mkCOInr`:

```bash
cd images
docker build --platform linux/amd64 -f mkcoinr.Dockerfile -t mkcoinr:latest .
singularity build mkcoinr.sif docker-daemon://mkcoinr:latest
```

The Dockerfile clones mkCOInr's default branch at build time (no version pin); the Methods cite mkCOInr v0.2.0
(Meglécz 2022, doi:10.5281/zenodo.6961340).
