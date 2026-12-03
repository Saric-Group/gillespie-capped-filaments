"""Tests of the binary output format: legacy (version 1) reading, x87 decoding, porting, and a real solver run (version 2).

Run from the repository root: python -m unittest discover unittests
The solver test needs build/cgcfilaments and is skipped without it.
"""
import json
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

import numpy as np

from capped_filaments import io as cgc_io
from capped_filaments.cgc_interface import CGCAnalysis
from capped_filaments.parameters import MultiFilamentParameters

REPO = Path(__file__).resolve().parents[1]
SOLVER = REPO / "build" / "cgcfilaments"


def write_frames(path: Path, frames: list[list[int]]):
    flat = []
    for frame in frames:
        flat += [len(frame)] + list(frame)
    np.asarray(flat, dtype="<u8").tofile(path)


class TestX87(unittest.TestCase):
    def test_round_trip(self):
        values = np.array([0.0, 1.0, 0.1, 2.5e-7, 3000.123456789, 1e300, 5e-324 * 2**60, -42.0])
        decoded = cgc_io.decode_x87(np.frombuffer(cgc_io.encode_x87(values), dtype=np.uint8))
        np.testing.assert_array_equal(decoded, values)

    def test_specials(self):
        raw = np.zeros((2, 16), dtype=np.uint8)
        raw[0, 8:10] = np.frombuffer((0x7FFF).to_bytes(2, "little"), np.uint8)  # +inf: exponent all ones, significand 0
        raw[0, 7] = 0x80  # explicit integer bit
        raw[1, 8:10] = np.frombuffer((0x7FFF).to_bytes(2, "little"), np.uint8)
        raw[1, 7] = 0xC0  # quiet NaN
        decoded = cgc_io.decode_x87(raw.ravel())
        self.assertTrue(np.isposinf(decoded[0]))
        self.assertTrue(np.isnan(decoded[1]))


class TestLegacy(unittest.TestCase):
    """A version-1 run directory as written on the cluster (x87) or on Apple Silicon (8-byte long double)."""

    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.frames = [[2], [3, 2], [4, 2, 2], [5, 3]]  # 4 frames
        self.times = np.array([0.1, 0.2, 0.30000001, 0.4])  # 4 entries: 64 B as x87, 32 B as f8 (both divisible by 16)
        self.frap = np.array([2, 5, 7, 7, 3, 9, 1, 0], dtype="<u4")  # 8 entries
        self.frap_times = np.linspace(0.0, 1.0, 8)

    def tearDown(self):
        shutil.rmtree(self.tmp)

    def write_run(self, long_double: str):
        write_frames(self.tmp / "gillespie_lengths.bin", self.frames)
        write_frames(self.tmp / "gillespie_cappers.bin", [[], [0], [], [1]])
        np.asarray([0.01, 0.02, 0.03], dtype="<f4").tofile(self.tmp / "gillespie_timesteps.bin")
        np.asarray([3, 2, 0], dtype="<u4").tofile(self.tmp / "gillespie_process.bin")
        np.asarray([1.5, 2.25], dtype="<f4").tofile(self.tmp / "gillespie_monomer_lifetimes.bin")
        self.frap.tofile(self.tmp / "gillespie_frap.bin")
        for name, values in (("gillespie_interval_times.bin", self.times), ("gillespie_frap_times.bin", self.frap_times)):
            path = self.tmp / name
            if long_double == cgc_io.X87:
                path.write_bytes(cgc_io.encode_x87(values))
            else:
                values.astype("<f8").tofile(path)

    def check_reads(self, expected_time_dtype: str):
        output_format = cgc_io.OutputFormat.for_run(self.tmp)
        self.assertTrue(output_format.is_legacy)
        self.assertEqual(output_format.dtype("gillespie_interval_times.bin"), expected_time_dtype)
        self.assertEqual(output_format.dtype("gillespie_frap_times.bin"), expected_time_dtype)
        np.testing.assert_array_equal(CGCAnalysis.load_interval_times_file(self.tmp / "gillespie_interval_times.bin"), self.times)
        np.testing.assert_array_equal(cgc_io.read_array(self.tmp / "gillespie_frap_times.bin"), self.frap_times)
        np.testing.assert_array_equal(cgc_io.read_array(self.tmp / "gillespie_frap.bin"), self.frap)
        self.assertEqual(cgc_io.read_array(self.tmp / "gillespie_timesteps.bin").dtype, np.dtype("<f4"))
        self.assertEqual(cgc_io.read_array(self.tmp / "gillespie_monomer_lifetimes.bin").dtype, np.dtype("<f4"))
        self.assertEqual([list(f) for f in CGCAnalysis.load_length_file(self.tmp / "gillespie_lengths.bin")], self.frames)

    def test_cluster_x87(self):
        self.write_run(cgc_io.X87)
        self.check_reads(cgc_io.X87)

    def test_apple_silicon_double(self):
        self.write_run("<f8")
        self.check_reads("<f8")

    def test_read_entries(self):
        self.write_run(cgc_io.X87)
        path = self.tmp / "gillespie_frap_times.bin"
        self.assertEqual(cgc_io.n_entries(path), self.frap_times.size)
        np.testing.assert_array_equal(cgc_io.read_entries(path, 2, 5), self.frap_times[2:5])
        np.testing.assert_array_equal(cgc_io.read_entries(path, -3, None), self.frap_times[-3:])
        np.testing.assert_array_equal(cgc_io.read_entries(self.tmp / "gillespie_frap.bin", 1, 3), self.frap[1:3])

    def test_detection_without_companion(self):
        self.write_run(cgc_io.X87)
        (self.tmp / "gillespie_lengths.bin").unlink()
        self.assertEqual(cgc_io.detect_legacy_time_dtype(self.tmp / "gillespie_interval_times.bin"), cgc_io.X87)

    def test_empty_time_file(self):
        self.write_run(cgc_io.X87)
        (self.tmp / "gillespie_interval_times.bin").write_bytes(b"")
        self.assertEqual(cgc_io.read_array(self.tmp / "gillespie_interval_times.bin").size, 0)

    def test_detection_with_unflushed_tail(self):
        # a killed job: the time file keeps 64 entries more than the frap file (fits both widths by size)
        n = 64 * 4
        frap_times = np.linspace(0.0, 10.0, n + 64)
        np.zeros(n, dtype="<u4").tofile(self.tmp / "gillespie_frap.bin")
        for long_double in (cgc_io.X87, "<f8"):
            path = self.tmp / "gillespie_frap_times.bin"
            path.write_bytes(cgc_io.encode_x87(frap_times) if long_double == cgc_io.X87 else frap_times.astype("<f8").tobytes())
            self.assertEqual(cgc_io.detect_legacy_time_dtype(path), long_double)

    def test_format_check_status(self):
        from capped_filaments import format_check
        self.write_run(cgc_io.X87)
        (self.tmp / "cgc_input.json").write_text(json.dumps({"sim_time": 0.4, "print_interval": 0.1}))
        result = format_check.check_run(self.tmp)
        self.assertEqual(result["status"], "ok", result)
        np.asarray([1.5, -2e-6], dtype="<f4").tofile(self.tmp / "gillespie_monomer_lifetimes.bin")
        self.frap[:-1].tofile(self.tmp / "gillespie_frap.bin")  # one unflushed frap entry
        result = format_check.check_run(self.tmp)
        self.assertEqual(result["status"], "warn", result)
        self.assertEqual(len(result["warnings"]), 2, result)
        np.asarray([1.5, np.nan], dtype="<f4").tofile(self.tmp / "gillespie_monomer_lifetimes.bin")
        self.assertEqual(format_check.check_run(self.tmp)["status"], "FAIL")

    def test_port_writes_format_only(self):
        self.write_run(cgc_io.X87)
        before = {p.name: p.read_bytes() for p in self.tmp.glob("*.bin")}
        content = cgc_io.write_output_format(self.tmp)
        self.assertEqual(content["format_version"], 1)
        self.assertEqual(content["files"]["gillespie_interval_times.bin"], cgc_io.X87)
        self.assertEqual({p.name: p.read_bytes() for p in self.tmp.glob("*.bin")}, before)
        self.check_reads(cgc_io.X87)  # now from output_format.json
        with self.assertRaises(FileExistsError):
            cgc_io.write_output_format(self.tmp)


@unittest.skipUnless(SOLVER.exists(), "build/cgcfilaments not built")
class TestSolverOutput(unittest.TestCase):
    """Format version 2 as written by the current solver: sizes, counts and consistency of all files."""

    @classmethod
    def setUpClass(cls):
        cls.tmp = Path(tempfile.mkdtemp())
        cls.sim_time = 30.0
        params = MultiFilamentParameters(
            addition_rate=44.0, dissociation_rate=7.03, hydrolysis_rate=34.3, poly_mono_fraction=757,
            monomer_reservoir=1000, capper_reservoir=50, capping_rate=2.2, sim_time=cls.sim_time,
            print_interval=0.1, frap_time=10.0, fluorescence_limits=[5], monomer_lifetimes=True, rng_seed=7,
        )
        (cls.tmp / "cgc_input.json").write_text(json.dumps(params.to_dict()))
        subprocess.run([str(SOLVER), "-in", "cgc_input.json"], cwd=cls.tmp, check=True, capture_output=True)
        cls.format = cgc_io.OutputFormat.for_run(cls.tmp)

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp)

    def test_format_file(self):
        self.assertEqual(self.format.version, cgc_io.FORMAT_VERSION)
        for path in self.tmp.glob("*.bin"):
            self.assertIn(path.name, self.format.files, f"{path.name} missing from output_format.json")
            self.assertEqual(path.stat().st_size % np.dtype(self.format.dtype(path.name)).itemsize, 0, path.name)

    def test_dtypes(self):
        expected = {"gillespie_timesteps.bin": "<f8", "gillespie_process.bin": "<u4", "gillespie_interval_times.bin": "<f8",
                    "gillespie_lengths.bin": "<u8", "gillespie_monomer_lifetimes.bin": "<f8", "gillespie_frap.bin": "<u4",
                    "gillespie_frap_times.bin": "<f8", "gillespie_frap_limit5.bin": "<u4"}
        for name, dtype in expected.items():
            self.assertEqual(self.format.dtype(name), dtype, name)

    def test_entry_counts(self):
        size = lambda name: (self.tmp / name).stat().st_size
        n_steps = size("gillespie_process.bin") // 4
        self.assertEqual(size("gillespie_timesteps.bin"), 8 * n_steps)
        n_frames = len(CGCAnalysis.load_length_file(self.tmp / "gillespie_lengths.bin"))
        self.assertEqual(size("gillespie_interval_times.bin"), 8 * n_frames)
        self.assertEqual(len(CGCAnalysis.load_capper_file(self.tmp / "gillespie_cappers.bin")), n_frames)
        n_frap = size("gillespie_frap.bin") // 4
        self.assertEqual(size("gillespie_frap_times.bin"), 8 * n_frap)
        self.assertEqual(size("gillespie_frap_limit5.bin"), 4 * n_frap)

    def test_times(self):
        dts = cgc_io.read_array(self.tmp / "gillespie_timesteps.bin")
        times = cgc_io.read_array(self.tmp / "gillespie_interval_times.bin")
        self.assertTrue(np.all(dts > 0))
        self.assertTrue(np.all(np.diff(times) > 0))
        self.assertGreaterEqual(dts.sum(), self.sim_time)  # the run stops at the first step past sim_time
        self.assertLess(times[-1], self.sim_time + 1.0)
        # interval times are sums of the time steps up to the printed step
        np.testing.assert_allclose(times[-1], np.cumsum(dts)[np.searchsorted(np.cumsum(dts), times[-1] - 1e-12)], rtol=1e-12)
        frap_times = cgc_io.read_array(self.tmp / "gillespie_frap_times.bin")
        self.assertTrue(np.all(np.diff(frap_times) >= 0))
        lifetimes = cgc_io.read_array(self.tmp / "gillespie_monomer_lifetimes.bin")
        self.assertTrue(np.all(lifetimes >= 0) and np.all(lifetimes <= self.sim_time + 1.0))


if __name__ == "__main__":
    unittest.main()
