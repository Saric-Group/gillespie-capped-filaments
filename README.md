# Gillespie Solver for Treadmilling Filaments

This repository contains a C++ implementation of a Gillespie solver determining length distributions of capped filaments between (Šarić Lab)[https://andelasaric.com/] and (Loose Lab)[https://looselab.ist.ac.at/].

## Overview

The repository contains:
- `lib` - the C++ Gillespie solver source code which can be built using CMake, creating the binary `cgcfilaments`.
- `src` - a Python library called `capped_filaments` which can be installed using pip.
- `experiments` - the Snakemake workflow (`snakefile.smk`, SLURM profile `snake_profiles.yml`) that runs `cgcfilaments` and the evaluations for an experiment directory.

## Branches

- `main` - solver (`lib`), Python package (`src`) and Snakemake workflow only. All changes to these go here (or to a feature branch off `main`).
- `experiment-analysis/main` - everything needed for the paper figures: notebooks and figure scripts in `notebooks/`, the writers of the paper runs in `experiments/<exp>/`.
- `experiment-analysis/extra` - all other notebooks and experiment writers.

Merges only go from `main` into the `experiment-analysis/*` branches, never back. Do not edit `lib/`, `src/` or the Snakemake files on an analysis branch.
Feature branches may carry temporary test experiments, but these are removed before merging into `main`.

## Installation

Install and activate the conda enviroment called `capped_filaments`
```bash
conda env create -f environment.yml
conda activate capped_filaments
```
Among other things, this contains the (nlohmann\json)[https://github.com/nlohmann/json] C++ JSON library, which is needed for `cgcfilaments`.
Now create the binary `cgcfilaments` using
```bash
mkdir build;cd build
cmake ../lib/cmake
cmake --build .
```

Additional information on `cgcfilaments` can be found in `lib/README.md`.