# Gillespie Solver for Treadmilling Filaments

This repository contains a C++ implementation of a Gillespie solver determining length distributions of capped filaments between (Šarić Lab)[https://andelasaric.com/] and (Loose Lab)[https://looselab.ist.ac.at/].

## Overview

The repository contains:
- `lib` - the C++ Gillespie solver source code which can be built using CMake, creating the binary `cgcfilaments`.
- `src` - a Python library called `capped_filaments` which can be installed using pip.
- `experiments` - input scripts for `cgcfilaments` to run different experiments.
- `notebooks` - analysis notebooks using the `capped_filaments` Python library and outputs within `experiments`.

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