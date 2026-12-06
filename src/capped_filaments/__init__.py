"""Python side of the capped-filament Gillespie simulations.

- ``parameters``: input classes, one per run mode, written as ``cgc_input.json``.
- ``input_keys``: the input key definition shared with the solver; validation and the docs tables.
- ``io``: readers for the binary output (output format versions 1 and 2).
- ``cgc_interface``: evaluations of a run and the ``cgc_interface`` command line.
- ``optimize``: parameter optimisation by running the solver in a loop.
- ``format_check``: checks that existing run directories can be read.
- ``gillespie_solver``, ``rate_calculators``, ``reactions``: pure-Python prototype solver.
"""
from . import gillespie_solver, rate_calculators, reactions

__version__ = "1.0.0"  # keep in step with pyproject.toml

# public submodules; `from capped_filaments import *` imports them
__all__ = [
    'parameters', 'io', 'input_keys', 'format_check', 'cgc_interface', 'optimize',
    'gillespie_solver', 'rate_calculators', 'reactions',
]
