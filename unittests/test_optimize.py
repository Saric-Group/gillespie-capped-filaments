"""Tests of capped_filaments.optimize that do not run the solver.

Run from the repository root: python -m unittest discover unittests
"""
import tempfile
import unittest
from pathlib import Path

import numpy as np

from capped_filaments.optimize import MultiTargetOptimizer
from capped_filaments.parameters import MultiFilamentParameters


class TestSolverPath(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.params = MultiFilamentParameters(addition_rate=44.0, dissociation_rate=7.03, hydrolysis_rate=34.3,
                                              poly_mono_fraction=757, monomer_reservoir=1000, sim_time=1.0)

    def make_optimizer(self):
        return MultiTargetOptimizer(initial_params=self.params, target_distribution=np.ones(10),
                                    optimise_params=["addition_rate"], solver_path=Path(self.tmp.name) / "missing",
                                    working_dir=Path(self.tmp.name) / "run")

    def test_construction_needs_no_solver(self):
        # figure scripts that re-use an existing run construct an optimizer without a built solver
        optimizer = self.make_optimizer()
        self.assertTrue(optimizer.working_dir.is_dir())

    def test_run_solver_reports_missing_solver(self):
        with self.assertRaises(FileNotFoundError):
            self.make_optimizer().run_solver(40.0)


if __name__ == "__main__":
    unittest.main()
