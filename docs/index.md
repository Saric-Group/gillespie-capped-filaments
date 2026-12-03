# capped_filaments documentation

Gillespie simulations of capped, treadmilling filaments (FtsZ with end-binding regulators such as SlmA).
The code has three parts that talk to each other only through files:

| Part | Where | What it does |
|---|---|---|
| Solver `cgcfilaments` | `lib/` (C++14, CMake) | reads `cgc_input.json`, simulates, writes raw binary streams |
| Python package `capped_filaments` | `src/capped_filaments/` | writes `cgc_input.json` from parameter classes, reads the binary output, computes evaluations; CLI `cgc_interface` |
| Workflow | `experiments/snakefile.smk`, `Snakefile` | builds the solver, runs every parameter set of an experiment on SLURM, runs the evaluations |

Installation and a first run: see the Quickstart in `README.md` in the repository root.

## Pages

- [Pipeline](pipeline.md) – how a parameter sweep goes from a Python script to plots, and where each file lives.
- [Interface](interface.md) – every input key and every output file of the solver, with types. This is the contract between C++ and Python.
- [Model](model.md) – the run modes and the reactions with their rates, in the notation of the paper.
- [Workflow](workflow.md) – running experiments with Snakemake on the cluster.

Developer pages (solver internals, how to add a parameter, reaction or output file) will follow after the planned restructuring.

## Status of these pages

These pages describe the `main` branch. Some parts are expected to change soon; they are marked like this:

> **May change:** short description of what is planned.

The planned changes are: input keys checked strictly by the solver (today unknown keys are ignored), one Snakemake workflow in the standard layout, and splitting `cgc_interface.py` into smaller modules.
When you change code that a page describes, update the page in the same commit.

The paper analysis (notebooks, figure scripts, the writers of the paper runs) lives on the `experiment-analysis/main` branch; the branch rules are in `README.md` (Branches).
