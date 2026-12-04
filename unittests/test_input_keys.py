"""Tests of the strict input check: the key definition (input_keys.json), the Python parameter classes, the generated
docs tables and the solver all have to agree.

Run from the repository root: python -m unittest discover unittests
The solver tests need build/cgcfilaments and are skipped without it.
"""
import dataclasses
import json
import subprocess
import tempfile
import unittest
from pathlib import Path

from capped_filaments import input_keys
from capped_filaments.parameters import (EquilibriumFilamentParameters, MultiFilamentParameters,
                                         SingleFilamentParameters)

REPO = Path(__file__).resolve().parents[1]
SOLVER = REPO / "build" / "cgcfilaments"
PARAMETER_CLASSES = {
    "single_filament": SingleFilamentParameters,
    "multi_filament": MultiFilamentParameters,
    "equilibrium_filament": EquilibriumFilamentParameters,
}

GOOD_MF = {"run_mode": "multi_filament", "hydrolysis_rate": 0.4, "addition_rate": 100.0, "dissociation_rate": 6.5,
           "sim_time": 1.0, "monomer_reservoir": 200, "capper_reservoir": 5.0, "capping_rate": 1.0,
           "poly_mono_fraction": 100.0, "fluorescence_limits": [3], "frap_time": 0.5}
CASES = {  # name: (input, number of errors, number of warnings)
    "valid": (GOOD_MF, 0, 0),
    "typo": (dict(GOOD_MF, seed=1), 1, 0),
    "negative count": (dict(GOOD_MF, monomer_reservoir=-1), 1, 0),
    "fractional count": (dict(GOOD_MF, capper_reservoir=2.5), 1, 0),
    "int as bool": (dict(GOOD_MF, monomer_lifetimes=1), 1, 0),
    "string as float": (dict(GOOD_MF, addition_rate="100"), 1, 0),
    "bad choice": (dict(GOOD_MF, print_mode="fancy"), 1, 0),
    "missing required": ({k: v for k, v in GOOD_MF.items() if k != "sim_time"}, 1, 0),
    "unknown run_mode": ({"run_mode": "no_such_mode"}, 1, 0),
    "ignored key": ({"run_mode": "equilibrium_filament", "addition_rate": 1.0, "dissociation_rate": 1.0,
                     "monomer_reservoir": 100, "sim_time": 1.0, "nucleation_rate": 1.0}, 0, 1),
}


class TestKeyDefinition(unittest.TestCase):
    def test_cases(self):
        for name, (config, n_errors, n_warnings) in CASES.items():
            with self.subTest(name):
                errors, warnings = input_keys.validate(config)
                self.assertEqual((len(errors), len(warnings)), (n_errors, n_warnings), errors + warnings)

    def test_parameter_classes_match(self):
        """Every run mode has a parameter class whose fields are exactly the mode's keys plus its ignored keys."""
        self.assertEqual(set(PARAMETER_CLASSES), set(input_keys.run_modes()))
        for run_mode, cls in PARAMETER_CLASSES.items():
            with self.subTest(run_mode):
                fields = {field.name for field in dataclasses.fields(cls)}
                expected = set(input_keys.mode_keys(run_mode)) | set(input_keys.ignored_keys(run_mode))
                self.assertEqual(fields, expected)

    def test_to_dict_checks(self):
        params = MultiFilamentParameters(hydrolysis_rate=1., addition_rate=1., dissociation_rate=1., sim_time=1.,
                                         print_mode="fancy")
        with self.assertRaises(ValueError):
            params.to_dict()
        params.print_mode = "visualise"
        self.assertEqual(input_keys.validate(params.to_dict()), ([], []))

    def test_old_equilibrium_input_loads(self):
        old = dict(CASES["ignored key"][0], fluorescence_limits=[3], denucleation_rate=1.0)
        params = EquilibriumFilamentParameters(**{k: v for k, v in old.items()})
        self.assertFalse(set(params.to_dict()) & set(input_keys.ignored_keys("equilibrium_filament")))

    def test_docs_up_to_date(self):
        text = input_keys.DOCS_PATH.read_text()
        self.assertEqual(input_keys.render_docs(text), text,
                         "docs/interface.md is out of date: python -m capped_filaments.input_keys docs --write")


@unittest.skipUnless(SOLVER.exists(), "build/cgcfilaments not built")
class TestSolverAgrees(unittest.TestCase):
    """The solver refuses exactly the inputs that input_keys.validate refuses."""

    def run_solver(self, config: dict) -> subprocess.CompletedProcess:
        with tempfile.TemporaryDirectory() as tmp:
            (Path(tmp) / "cgc_input.json").write_text(json.dumps(config))
            return subprocess.run([str(SOLVER), "-in", "cgc_input.json"], cwd=tmp, capture_output=True, text=True,
                                  timeout=120)

    def test_cases(self):
        for name, (config, n_errors, n_warnings) in CASES.items():
            with self.subTest(name):
                result = self.run_solver(config)
                self.assertEqual(result.stdout.count("Input error:"), n_errors, result.stdout)
                self.assertEqual(result.stdout.count("Input warning:"), n_warnings, result.stdout)
                self.assertEqual(result.returncode != 0, n_errors > 0, result.stdout)

    def test_invalid_json(self):
        with tempfile.TemporaryDirectory() as tmp:
            (Path(tmp) / "cgc_input.json").write_text('{"run_mode": "multi_filament",')
            result = subprocess.run([str(SOLVER)], cwd=tmp, capture_output=True, text=True)
        self.assertEqual(result.returncode, 1)
        self.assertIn("not valid JSON", result.stdout)


if __name__ == "__main__":
    unittest.main()
