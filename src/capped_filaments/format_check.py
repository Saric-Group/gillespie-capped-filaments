"""Check that run directories can be read with capped_filaments.io (legacy or current format), without loading big files.

Usage (no installation needed, the checkout's src/ is enough):

    PYTHONPATH=<checkout>/src python -m capped_filaments.format_check <experiments dir> [--sample 2] [--experiment NAME ...]
        [--report report.json] [--port]

For every sampled run directory (one that contains cgc_input.json) it reports the format version, the detected dtype of the
legacy long-double time files, and checks:
  - every binary file's size is a multiple of its item size
  - entry counts agree: process = timesteps (steps), lengths frames = cappers frames = sequestered frames = interval times,
    frap = frap times = each frap limit file
  - the first and last entries of the time files are finite, non-negative and non-decreasing, and the last interval time is
    close to sim_time

Each run gets one status:
  ok    everything checks out
  warn  readable, but the data has defects that are not format problems: counts that differ by a few unflushed entries
        (the run ended without closing its files, e.g. a killed job), a truncated last frame, a run that ended before
        sim_time, a few negative lifetimes (seen in legacy runs, down to -0.5 s), no binary files at all
  FAIL  a file cannot be read with the expected format (unknown file, bad size, undecidable width, values that look
        misread)
--port writes output_format.json (io.write_output_format) into every checked legacy run without FAIL; no data file changes.
"""
from __future__ import annotations

import argparse
import json
import random
import sys
from pathlib import Path

import numpy as np

from capped_filaments import io as cgc_io

N_EDGE = 10_000  # entries read at the start and the end of large files
TAIL_TOLERANCE = 4096  # entries a file may lose at its end when the solver did not close it (8 KiB stream buffers)


def _frames_count(path: Path, output_format: cgc_io.OutputFormat) -> tuple[int, bool]:
    """Number of complete frames, and whether the file ends exactly after the last one."""
    flat = cgc_io.read_array(path, mmap=True, output_format=output_format)
    n_frames, index = 0, 0
    while index < flat.size:
        end = index + 1 + int(flat[index])
        if end > flat.size:
            return n_frames, False
        index = end
        n_frames += 1
    return n_frames, True


def _edge_entries(path: Path, output_format: cgc_io.OutputFormat) -> np.ndarray:
    n = cgc_io.n_entries(path, output_format)
    if n <= 2 * N_EDGE:
        return cgc_io.read_entries(path, 0, n, output_format)
    return np.concatenate([cgc_io.read_entries(path, 0, N_EDGE, output_format),
                           cgc_io.read_entries(path, n - N_EDGE, n, output_format)])


def _times_ok(values: np.ndarray) -> bool:
    return values.size == 0 or bool(np.all(np.isfinite(values)) and np.all(values >= 0))


def check_run(run_directory: Path) -> dict:
    """Check one run directory; returns a dict with 'status', 'ok', 'problems', 'warnings' and what was found."""
    result = {"run": str(run_directory), "problems": [], "warnings": []}
    problems, warnings = result["problems"], result["warnings"]

    def compare(label, n_a, n_b):
        """Count mismatch: a warning if it fits the unflushed tail of an unclosed run, a problem otherwise."""
        if n_a != n_b:
            (warnings if abs(n_a - n_b) <= TAIL_TOLERANCE else problems).append(f"{label}: {n_a} != {n_b}")
    try:
        output_format = cgc_io.OutputFormat.for_run(run_directory)
        result["format_version"] = output_format.version
        params = json.loads((run_directory / "cgc_input.json").read_text())
        result["run_mode"] = params.get("run_mode")
        files = {p.name: p for p in run_directory.glob("*.bin")}
        result["n_bin_files"] = len(files)
        result["bin_bytes"] = sum(p.stat().st_size for p in files.values())
        if not files:
            warnings.append("no binary files")

        dtypes = {}
        for name, path in files.items():
            try:
                dtypes[name] = output_format.dtype(name)
            except (KeyError, ValueError) as error:
                problems.append(f"{name}: {error}")
                continue
            itemsize = 16 if dtypes[name] == cgc_io.X87 else np.dtype(dtypes[name]).itemsize
            if path.stat().st_size % itemsize:
                problems.append(f"{name}: size {path.stat().st_size} not a multiple of {itemsize}")
        result["time_dtypes"] = {n: dtypes[n] for n in ("gillespie_interval_times.bin", "gillespie_frap_times.bin") if n in dtypes}

        def count(name):
            return cgc_io.n_entries(files[name], output_format) if name in dtypes else None

        if "gillespie_process.bin" in dtypes and "gillespie_timesteps.bin" in dtypes:
            result["n_steps"] = count("gillespie_process.bin")
            compare("steps (process != timesteps)", result["n_steps"], count("gillespie_timesteps.bin"))

        if "gillespie_lengths.bin" in dtypes:
            n_frames, complete = _frames_count(files["gillespie_lengths.bin"], output_format)
            result["n_frames"] = n_frames
            if not complete:
                warnings.append("gillespie_lengths.bin: last frame truncated")
            for name in ("gillespie_cappers.bin", "gillespie_sequestrated.bin", "gillespie_blocked.bin"):
                if name in dtypes:
                    n_other, complete = _frames_count(files[name], output_format)
                    if not complete:
                        warnings.append(f"{name}: last frame truncated")
                    compare(f"{name} frames != lengths frames", n_other, n_frames)
            if "gillespie_interval_times.bin" in dtypes:
                compare("interval times != frames", count("gillespie_interval_times.bin"), n_frames)
                times = cgc_io.read_array(files["gillespie_interval_times.bin"], output_format=output_format)
                if not (_times_ok(times) and np.all(np.diff(times) >= 0)):
                    problems.append("interval times not finite / non-negative / non-decreasing")
                elif times.size:
                    result["last_interval_time"] = float(times[-1])
                    sim_time, print_interval = params.get("sim_time"), params.get("print_interval") or 0.0
                    # the last frame follows the step that crossed sim_time, so it can overshoot by that last dt
                    n_dt = count("gillespie_timesteps.bin") or 0
                    last_dt = float(cgc_io.read_entries(files["gillespie_timesteps.bin"], n_dt - 1, n_dt, output_format)[0]) \
                        if n_dt else 0.0
                    if sim_time is not None:
                        if times[-1] > sim_time + last_dt + 1.0:
                            problems.append(f"last interval time {times[-1]:.6g} beyond sim_time {sim_time} + last dt")
                        elif times[-1] < sim_time - max(2 * print_interval, 1e-6 * sim_time) - 1.0:
                            warnings.append(f"ended early: last interval time {times[-1]:.6g} of sim_time {sim_time}")

        if "gillespie_frap.bin" in dtypes:
            n_frap = count("gillespie_frap.bin")
            result["n_frap_entries"] = n_frap
            if "gillespie_frap_times.bin" in dtypes:
                compare("frap times != frap entries", count("gillespie_frap_times.bin"), n_frap)
                edge = _edge_entries(files["gillespie_frap_times.bin"], output_format)
                half = min(N_EDGE, edge.size)
                if not (_times_ok(edge) and np.all(np.diff(edge[:half]) >= 0) and np.all(np.diff(edge[half:]) >= 0)):
                    problems.append("frap times (first/last entries) not finite / non-negative / non-decreasing")
            for name in files:
                if name.startswith("gillespie_frap_limit") and name in dtypes:
                    compare(f"{name} != frap entries", count(name), n_frap)

        if "gillespie_timesteps.bin" in dtypes and not _times_ok(_edge_entries(files["gillespie_timesteps.bin"], output_format)):
            problems.append("gillespie_timesteps.bin: first/last entries not finite / non-negative")
        for name in [n for n in ("gillespie_monomer_lifetimes.bin",) if n in dtypes]:
            edge = _edge_entries(files[name], output_format)
            n_negative = int(np.sum(edge < 0))
            # a misread file (wrong dtype) gives non-finite, huge or about half negative values
            if not (np.all(np.isfinite(edge)) and np.all(np.abs(edge) < 1e12) and (n_negative <= 10 or n_negative <= 0.01 * edge.size)):
                problems.append(f"{name}: first/last entries not finite / implausible (wrong dtype?)")
            elif n_negative:
                warnings.append(f"{name}: {n_negative} negative values in the first/last entries (min {float(edge.min()):.2g})")
    except Exception as error:  # report and continue with the next run
        problems.append(f"{type(error).__name__}: {error}")
    result["ok"] = not problems
    result["status"] = "FAIL" if problems else ("warn" if warnings else "ok")
    return result


def find_runs(experiment: Path) -> list[Path]:
    """Run directories of an experiment: the direct subdirectories that contain ``cgc_input.json``."""
    return sorted(p.parent for p in experiment.glob("*/cgc_input.json"))


def main(argv=None) -> int:
    """Command line (see the module docstring); returns 1 if any checked run has status FAIL."""
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("experiments_dir", type=Path)
    parser.add_argument("--experiment", nargs="*", help="experiment directory names (default: all)")
    parser.add_argument("--sample", type=int, default=2, help="runs checked per experiment (0 = all)")
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--report", type=Path, help="write all results as JSON")
    parser.add_argument("--port", action="store_true", help="write output_format.json into checked legacy runs that passed")
    args = parser.parse_args(argv)

    rng = random.Random(args.seed)
    experiments = [args.experiments_dir / name for name in args.experiment] if args.experiment else sorted(
        p for p in args.experiments_dir.iterdir() if p.is_dir())
    results = []
    for experiment in experiments:
        runs = find_runs(experiment)
        if not runs:
            continue
        sample = runs if args.sample <= 0 or args.sample >= len(runs) else rng.sample(runs, args.sample)
        for run in sample:
            result = check_run(run)
            result["experiment"] = experiment.name
            if args.port and result["ok"] and result.get("format_version") == 1 and not (run / cgc_io.FORMAT_FILE).exists():
                cgc_io.write_output_format(run)
                result["ported"] = True
            results.append(result)
            times = ",".join(f"{k.split('_')[1]}={v}" for k, v in result.get("time_dtypes", {}).items())
            notes = result["problems"] + result["warnings"]
            print(f"{result['status']:4} v{result.get('format_version', '?')} {experiment.name}/{run.name} "
                  f"[{times}] {result.get('bin_bytes', 0) / 1e9:.2f} GB" + (f"  {notes}" if notes else ""), flush=True)

    n_fail = sum(r["status"] == "FAIL" for r in results)
    n_warn = sum(r["status"] == "warn" for r in results)
    dtypes = sorted({d for r in results for d in r.get("time_dtypes", {}).values()})
    print(f"\n{len(results)} runs in {len({r['experiment'] for r in results})} experiments checked, {n_fail} failed, "
          f"{n_warn} with data warnings; legacy time dtypes seen: {dtypes}")
    if args.report:
        args.report.write_text(json.dumps(results, indent=2))
    return 1 if n_fail else 0


if __name__ == "__main__":
    sys.exit(main())
