# sc-analysis

**sc-analysis** is a modular R workflow for single-cell and single-nucleus RNA-seq analysis. It is built around Seurat and generates R Markdown/HTML reports, figures, and reusable analysis objects. The workflow targets 10x Genomics, Smart-seq/Smart-seq2, and other count-matrix inputs.

> **Development status:** the upstream project describes itself as under development and reports testing on the Medizinische Hochschule Hannover (MHH) RStudio/HPC environment. The local installation instructions and Docker image here are portability aids, not a claim that every optional module has been validated in every environment. Validate workflows and results on representative data before production use.

## Contents

- [Workflow overview](#workflow-overview)
- [Repository layout](#repository-layout)
- [Requirements and dependencies](#requirements-and-dependencies)
- [Installation](#installation)
- [Configure an analysis](#configure-an-analysis)
- [Run the workflow](#run-the-workflow)
- [Inputs and outputs](#inputs-and-outputs)
- [Docker](#docker)
- [Troubleshooting](#troubleshooting)
- [Acknowledgements and citation](#acknowledgements-and-citation)

## Workflow overview

Modules can be run sequentially or independently when their required input objects and parameters are available.

| Module | Purpose |
| --- | --- |
| `qc` | Explore data quality, filtering thresholds, covariates, batch effects, and normalization choices. |
| `pre-processing` | Filter and normalize data, combine samples, reduce dimensions, cluster, and export data. |
| `cluster_analysis` | Assess clusters, identify marker genes, perform functional enrichment, and annotate cell types (including SingleR). |
| `dataset_mapping` | Map annotations from a reference Seurat object onto a query dataset. |
| `cell_annotation_clustifyr` | Annotate clusters with clustifyr and a selected reference. |
| `ccc_analysis` | Infer cell-cell communication using LIANA methods. |
| `contamination_removal` | Estimate/remove ambient RNA from Cell Ranger data with SoupX. |
| Reference/test-data utilities | Download gene annotation or example datasets, and generate annotation references. |
| `inspect_rds` | Inspect an RDS object and generate plots for downstream investigation. |

Compositional, differential-expression, and trajectory analyses are mentioned in the upstream README as TODO or may be incomplete. Check the current scripts and dependencies before relying on them.

## Repository layout

| Path | Description |
| --- | --- |
| `app.R` | Shiny interface for selecting a module and entering parameters. |
| `scripts/run_*.R` | Command-line/RStudio launch scripts for individual analyses. |
| `scripts/` | Module implementations, including R Markdown reports and helper scripts. |
| `R/` | Shared analysis, annotation, BioMart, I/O, plotting, and utility functions. |
| `config/` | Startup, runtime configuration, standard parameters, and parameter collection. |
| `basic_settings.R` | Required project/data/reference settings for scripted runs. |
| `advanced_settings.R` | Optional overrides for filtering, normalization, integration, clustering, annotation, and output. |
| `env/basic/renv.lock` | Detailed R package lockfile (R 4.2.1 / Bioconductor 3.16). |
| `env/basic/requirements.txt` | Pinned Python dependencies used through reticulate. |
| `env/basic/installation_basic_renv.R` | Historical environment setup recipe; paths in it refer to MHH HPC and should not be run unchanged. |
| `output/` | Example output and the default destination for generated results. |
| `docs/` | Style guide and handout scripts for downstream investigation. |

## Requirements and dependencies

### Runtime versions and lockfiles

The checked-in detailed environment metadata records **R 4.2.1**, **Bioconductor 3.16**, and **Python 3.8.10**. These versions are the closest match to the recorded environment. Use `env/basic/renv.lock` for the project R dependencies: the top-level `renv.lock` is only a small/incomplete lockfile. The Python dependency pins are in `env/basic/requirements.txt`.

### R dependencies

R packages are managed with `renv`. The locked package set includes (among many transitive dependencies) Seurat 5, tidyverse, patchwork, biomaRt, glmGamPoi, DoubletFinder, R Markdown/Shiny tooling, SingleR/celldex/scran, clustifyr, LIANA, and optional trajectory/differential-expression packages. Exact package versions and sources (CRAN, Bioconductor, and GitHub) are recorded in `env/basic/renv.lock`; the original install recipe is `env/basic/installation_basic_renv.R`.

### Python dependencies

The pinned Python environment includes `anndata`, `numpy`, `pandas`, `scipy`, `h5py`, `igraph`, and `leidenalg`, along with supporting libraries. Reticulate expects a virtual environment at `env/basic/virtualenvs/r-reticulate` by default. Install the requirements into this environment, not into an unrelated system Python.

### Operating-system dependencies

On Linux, package installation may compile native code. A compiler toolchain and development libraries for curl, SSL, XML, font rendering, graphics, compression, and HDF5 are typical requirements. The Dockerfile provides a baseline; depending on packages and modules used, further system libraries may be required.

## Installation

### 1. Clone the repository

```sh
git clone https://github.com/colindaven/sc-analysis.git
cd sc-analysis
```

Run commands from the repository root because the startup scripts source files using relative paths.

### 2. Install and restore the R environment

Install R 4.2.1 and the OS development libraries needed to compile packages. Install `renv` and restore the dedicated environment:

```sh
Rscript -e 'install.packages("renv", repos = "https://cloud.r-project.org")'
Rscript -e 'renv::restore(project = "env/basic", prompt = FALSE)'
```

The initial restore requires network access to CRAN, Bioconductor, and GitHub sources. If a package fails with a missing header/library, install the operating-system development package named in the error and retry. The full environment can take a long time and use substantial disk space.

### 3. Install Python and reticulate dependencies

Use Python 3.8.10 for the closest match to the recorded environment. Make the expected virtual environment and install the pinned packages. For example, with `python3.8` available:

```sh
python3.8 -m pip install --user virtualenv
python3.8 -m virtualenv env/basic/virtualenvs/r-reticulate
./env/basic/virtualenvs/r-reticulate/bin/python -m pip install --upgrade pip setuptools wheel
./env/basic/virtualenvs/r-reticulate/bin/python -m pip install -r env/basic/requirements.txt
```

The requirements file has historically included a `pkg_resources==0.0.0` placeholder that may not be installable as a standalone distribution. If pip fails specifically on that entry, install the other pinned requirements after omitting that line; `pkg_resources` is supplied by `setuptools` in supported environments.

The project startup selects `env/basic/virtualenvs/r-reticulate`. Verify which interpreter R uses:

```sh
Rscript -e 'reticulate::use_virtualenv("env/basic/virtualenvs/r-reticulate", required = TRUE); reticulate::py_config()'
```

If you choose a different Python path or version, update startup configuration consistently and validate Python-backed modules.

### 4. Configure the repository path

`config/tool_path_configuration.R` uses `SCANALYSIS_PATH` if set, otherwise the current working directory. When running locally, start in the repository root or set an absolute path:

```sh
export SCANALYSIS_PATH="$(pwd)"
```

The default basic and advanced settings paths are resolved relative to the repository. You may set `path_to_basic_settings` and `path_to_advanced_settings` in `config/tool_path_configuration.R` to use alternate settings files. The historical MHH path is no longer required by this fork.

## Configure an analysis

Edit `basic_settings.R` for the required project-specific values. The file is sourced as R code and sets values on the shared `param` list.

| Setting | Meaning |
| --- | --- |
| `param$project_id` | Project label used to name output directories and reports. |
| `param$data` | Path to an existing Seurat/object RDS file; use `NULL` for count matrices or test data. |
| `param$download_test_datasets` | Test dataset identifier; automatic loading is currently intended mainly for 10x data. |
| `param$path_data` | Data frame with `name`, `type`, and `path` for every input sample. Types include `10x` and `Smartseq`. |
| `param$species` | Reference species, typically `human` or `mouse`. |
| `param$sender`, `param$receiver` | Sender and receiver cell-type names for CCC analysis. |
| `param$refdata` | Reference RDS path for dataset mapping. |
| `param$clustifyr_ref`, `param$cluster_col_clustifyr` | clustifyr reference and annotation column. |
| `param$cellranger_samples` | Cell Ranger output directories for contamination removal. |

Example count-matrix configuration:

```r
param$path_data <- data.frame(
  name = c("sample1", "sample2"),
  type = c("10x", "10x"),
  path = c("/data/sample1/filtered_feature_bc_matrix",
           "/data/sample2/filtered_feature_bc_matrix")
)
```

Adjust names, types, and paths to your input layout. For Smart-seq, consult the relevant reader under `scripts/read_data/` for the expected files. Dataset mapping requires both query and reference Seurat objects.

`advanced_settings.R` contains optional overrides for cell/feature filtering, normalization (`RNA` or `SCT`), cell-cycle correction, sample integration, dimensionality reduction, clustering, marker thresholds, enrichment databases, colors, and dataset mapping. Leave values `NULL` to retain standard values where appropriate. Check the selected module's script/report to see which options it consumes.

Gene annotation can be fetched for the selected species/version or supplied with `file_annot` and `file_cc_genes`. The settings comments warn that mouse cell-cycle gene translation is problematic for Ensembl versions greater than 105.

## Run the workflow

### Command line or RStudio

Configure `basic_settings.R` and `advanced_settings.R`, then run a module launcher from the repository root. Examples:

```sh
Rscript --vanilla scripts/run_qc.R
Rscript --vanilla scripts/run_pre-processing.R
```

Other launchers include `run_cluster_analysis.R`, `run_dataset_mapping.R`, `run_ccc_analysis.R`, `run_contamination_removal.R`, `run_generate_reference.R`, `run_inspect_rds.R`, `run_pseudotime_analysis.R`, `run_reference_download.R`, `run_test_dataset_download.R`, and `run_cell_annotation_clustifyr.R`. Verify a launcher and its underlying module exist and are current before use. In RStudio, open the relevant runner and source it with the repository root as the working directory.

The launchers read the shared settings files; they are not generally standalone commands that accept all inputs on the command line.

### Shiny interface

After installing the environments, start the app from the repository root:

```sh
R -e 'shiny::runApp("app.R", host = "0.0.0.0", port = 3838)'
```

Open <http://localhost:3838>, choose an analysis, fill in required data/reference values, optionally expand advanced settings, and click **Run analysis**. The app runs analyses synchronously: wait for completion before closing it. For count matrices, provide a sample name, type, and matrix folder for each sample.

The app lists several example options, including PBMC 10x 1k/5k, HTO, Smart-seq2, and `10x_pbmc_small_split2samples`.

## Inputs and outputs

Input modes include an existing RDS object, count matrices, and supported downloaded test datasets. Individual modules have additional requirements; consult scripts and R Markdown files under `scripts/`.

Outputs are written to `output/<project_id>/` by default, with module-specific directories for report-based analyses. Depending on the module, results may include HTML reports, figures, Seurat/AnnData objects, count matrices, cell metadata, Loupe-compatible exports, tables, and plots. Data and output directories can grow substantially; provision storage and keep backups outside the container.

## Docker

The Dockerfile is an experimental container setup based on the recorded R runtime. It installs native build dependencies, restores `env/basic/renv.lock`, creates the reticulate virtual environment, and starts the Shiny app. Building the image requires network access and can take a long time and considerable disk space. The lockfile records Python 3.8.10, while the Docker base image's system Python may be a different patch/minor version; validate Python-dependent features.

```sh
docker build -t sc-analysis .
docker run --rm -p 3838:3838 \
  -v "$(pwd)/data:/opt/sc-analysis/data" \
  -v "$(pwd)/output:/opt/sc-analysis/output" \
  sc-analysis
```

Open <http://localhost:3838>. Configure the settings before running. Any data paths in settings must resolve inside the container; mount input folders and use their container paths. The Docker image cannot access host paths unless they are mounted. This is a starting point and has not been validated across all optional modules; add system dependencies as needed.

## Troubleshooting

- **Startup cannot find files:** run from the repository root and check `SCANALYSIS_PATH`.
- **R package build fails:** restore `env/basic` and install the missing OS development headers/libraries indicated in the error. Do not restore from the small top-level `renv.lock`.
- **Python package install fails on `pkg_resources`:** omit that placeholder line from the pip install input; install/upgrade setuptools and the other pinned packages.
- **Reticulate selects another Python:** make sure the expected virtualenv exists and inspect `reticulate::py_config()`.
- **Input paths fail in Docker:** use paths visible inside the container and mount host directories to those paths.
- **Slurm/HPC configuration:** `config/configuration.R` attempts to read Slurm node information. On non-Slurm hosts it falls back to local resource defaults; adjust those settings if you need different memory/CPU limits.
- **High memory/disk use:** integration and downstream analysis can be resource-intensive. Start with a smaller test dataset and scale resources as needed.
- **Version differences:** use locked R/Python versions for closest reproducibility; upgrades require validation.

The workflow is under development, and no general test suite is documented. Validate outputs against known data before relying on them.

## Acknowledgements and citation

The workflow builds on the Seurat ecosystem and the `scrnaseq` workflow (Zenodo record 7849063), and incorporates additional R, Bioconductor, and GitHub packages. If you use it, please acknowledge the Research Core Unit Genomics at Hannover Medical School: <https://www.mhh.de/en/genomics>. Consult module reports and package documentation for method-specific citations. The repository is licensed under the MIT License.
