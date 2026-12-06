# Python API

Reference of the package `capped_filaments`, generated from the docstrings. For how the pieces fit together see [Pipeline](pipeline.md); for the meaning of every input key and output file see [Interface](interface.md).

Typical use:

- write inputs with a class from [`parameters`](#capped_filaments.parameters);
- read raw output with [`io.read_array`](#capped_filaments.io.read_array) (or the `CGCAnalysis.load_*` readers);
- evaluate runs with `cgc_interface <command> -d <run>` or the [`CGCAnalysis`](#capped_filaments.cgc_interface.CGCAnalysis) methods, and read the results back with [`CGCAnalysisUtilities.load_evaluations`](#capped_filaments.cgc_interface.CGCAnalysisUtilities.load_evaluations).

::: capped_filaments.parameters

::: capped_filaments.io

::: capped_filaments.cgc_interface
    options:
      members: [CGCAnalysis, CGCAnalysisUtilities]

::: capped_filaments.input_keys

::: capped_filaments.optimize

::: capped_filaments.format_check

## Pure-Python prototype

A separate, small Gillespie implementation, used in `unittests/`; not the solver of the paper.

::: capped_filaments.gillespie_solver
    options:
      heading_level: 3

::: capped_filaments.rate_calculators
    options:
      heading_level: 3

::: capped_filaments.reactions
    options:
      heading_level: 3
