"""Reading the binary output of ``cgcfilaments``.

Every run directory written by a solver with output format version 2 contains ``output_format.json``, which lists the
NumPy dtype of every binary file (see ``lib/gillespie_solver/output_format.h``). The readers here look the dtype up by file
name, so callers never name a dtype themselves.

Run directories without ``output_format.json`` were written before format version 2 and are read with ``LEGACY_FORMAT``.
Their two time files (``gillespie_interval_times.bin``, ``gillespie_frap_times.bin``) hold a C++ ``long double``, whose size
depends on the machine that ran the solver: 16-byte x87 extended precision on x86-64 Linux (the cluster), 8-byte double on
Apple Silicon. The width is detected per file (see ``detect_legacy_time_dtype``); x87 values are decoded to float64.

``write_output_format`` records the detected legacy dtypes in ``output_format.json``, which ports an old run directory without
rewriting any data.
"""
from __future__ import annotations

import fnmatch
import json
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

FORMAT_FILE = "output_format.json"
FORMAT_VERSION = 2

# Pseudo-dtype for a 16-byte little-endian x87 80-bit extended-precision value (C++ long double on x86-64 Linux).
X87 = "x87"

# Format version 1: everything before output_format.json existed. Keys are file names or fnmatch patterns.
# The time files are "long double": their width is detected per file, see detect_legacy_time_dtype.
LEGACY_LONG_DOUBLE = "long double"
LEGACY_FORMAT: dict[str, str] = {
    "gillespie_timesteps.bin": "<f4",
    "gillespie_process.bin": "<u4",
    "gillespie_interval_times.bin": LEGACY_LONG_DOUBLE,
    "gillespie_lengths.bin": "<u8",
    "gillespie_cappers.bin": "<u8",
    "gillespie_sequestrated.bin": "<u8",
    "gillespie_monomer_lifetimes.bin": "<f4",
    "gillespie_frap.bin": "<u4",
    "gillespie_frap_times.bin": LEGACY_LONG_DOUBLE,
    "gillespie_frap_limit*.bin": "<u4",
}

# File whose entry count must match each legacy time file: (companion file, how to count its entries)
_LEGACY_TIME_COMPANIONS = {
    "gillespie_interval_times.bin": ("gillespie_lengths.bin", "frames"),
    "gillespie_frap_times.bin": ("gillespie_frap.bin", "entries"),
}


@dataclass
class OutputFormat:
    """Dtypes of the binary files of one run directory."""
    version: int
    files: dict[str, str]
    run_directory: Path | None = None
    _resolved: dict[str, str] = field(default_factory=dict, repr=False)

    @classmethod
    def for_run(cls, run_directory: Path | str) -> "OutputFormat":
        """Format of a run directory: from output_format.json, or LEGACY_FORMAT (version 1) if the file is missing."""
        run_directory = Path(run_directory)
        format_path = run_directory / FORMAT_FILE
        if format_path.exists():
            content = json.loads(format_path.read_text())
            if content.get("byte_order", "little") != "little":
                raise ValueError(f"{format_path}: only little-endian output is supported")
            return cls(version=int(content["format_version"]), files=dict(content["files"]), run_directory=run_directory)
        files = dict(LEGACY_FORMAT)
        # a custom lifetime file name is recorded in the run's input
        input_path = run_directory / "cgc_input.json"
        if input_path.exists():
            lifetime_filename = json.loads(input_path.read_text()).get("lifetime_filename")
            if lifetime_filename:
                files[lifetime_filename] = LEGACY_FORMAT["gillespie_monomer_lifetimes.bin"]
        return cls(version=1, files=files, run_directory=run_directory)

    @property
    def is_legacy(self) -> bool:
        """True for format version 1 (no ``output_format.json``, or one written by ``write_output_format``)."""
        return self.version < 2

    def dtype(self, file_name: str) -> str:
        """Dtype string of a file of this run (NumPy dtype or X87); legacy long doubles are resolved on first use."""
        if file_name in self._resolved:
            return self._resolved[file_name]
        dtype = self.files.get(file_name)
        if dtype is None:
            for pattern, pattern_dtype in self.files.items():
                if fnmatch.fnmatchcase(file_name, pattern):
                    dtype = pattern_dtype
                    break
        if dtype is None:
            raise KeyError(f"{file_name} is not a known output file (format version {self.version})")
        if dtype == LEGACY_LONG_DOUBLE:
            if self.run_directory is None:
                raise ValueError("Resolving a legacy long double needs the run directory")
            dtype = detect_legacy_time_dtype(self.run_directory / file_name)
        self._resolved[file_name] = dtype
        return dtype


def _itemsize(dtype: str) -> int:
    return 16 if dtype == X87 else np.dtype(dtype).itemsize


def decode_x87(raw: np.ndarray, chunk_entries: int = 1 << 22) -> np.ndarray:
    """Decode 16-byte little-endian x87 extended-precision values (C++ long double on x86-64) to float64.

    Layout per value: bytes 0-7 significand with explicit integer bit, bytes 8-9 sign (bit 15) and biased exponent
    (bits 0-14, bias 16383), bytes 10-15 padding. Precision beyond float64 (64-bit vs 53-bit significand) is rounded away.
    """
    if raw.size % 16:
        raise ValueError("x87 data must be a multiple of 16 bytes")
    values = raw.reshape(-1, 16)
    if values.shape[0] > chunk_entries:
        # decode in chunks into one float64 array, so a memmapped multi-GB file needs ~8 bytes per entry, not ~40
        out = np.empty(values.shape[0], dtype=np.float64)
        for start in range(0, values.shape[0], chunk_entries):
            out[start:start + chunk_entries] = decode_x87(values[start:start + chunk_entries].ravel(), chunk_entries)
        return out
    values = np.ascontiguousarray(values)
    significand = values[:, :8].copy().view("<u8").ravel()
    sign_exponent = values[:, 8:10].copy().view("<u2").ravel()
    exponent = (sign_exponent & 0x7FFF).astype(np.int64)
    sign = np.where(sign_exponent & 0x8000, -1.0, 1.0)

    # significand / 2^63 in [0, 2): split into high and low 32 bits to keep float64 rounding exact
    high = (significand >> np.uint64(32)).astype(np.float64)
    low = (significand & np.uint64(0xFFFFFFFF)).astype(np.float64)
    fraction = high * 2.0**-31 + low * 2.0**-63
    with np.errstate(over="ignore"):  # the infinity encoding overflows here and is set explicitly below
        result = sign * np.ldexp(fraction, (exponent - 16383).astype(np.int32))
    special = exponent == 0x7FFF
    if np.any(special):
        is_nan = special & ((significand << np.uint64(1)) != 0)
        result[special] = sign[special] * np.inf
        result[is_nan] = np.nan
    return result


def encode_x87(values: np.ndarray) -> bytes:
    """Encode float64 values as 16-byte x87 long doubles (zero padding); used to test the legacy reader."""
    values = np.asarray(values, dtype=np.float64)
    out = np.zeros((values.size, 16), dtype=np.uint8)
    for i, value in enumerate(values):
        if value == 0.0:
            sign_exponent, significand = (0x8000 if np.signbit(value) else 0), 0
        else:
            fraction, exponent = np.frexp(abs(value))  # value = fraction * 2^exponent, fraction in [0.5, 1)
            significand = int(fraction * 2.0**64)  # exact: fraction has 53 bits
            sign_exponent = (exponent - 1 + 16383) | (0x8000 if value < 0 else 0)
        out[i, :8] = np.frombuffer(int(significand).to_bytes(8, "little"), dtype=np.uint8)
        out[i, 8:10] = np.frombuffer(int(sign_exponent).to_bytes(2, "little"), dtype=np.uint8)
    return out.tobytes()


def _count_frames(length_file: Path) -> int:
    flat = np.memmap(length_file, dtype="<u8", mode="r") if length_file.stat().st_size else np.zeros(0, "<u8")
    n_frames, index = 0, 0
    while index < flat.size:
        index += 1 + int(flat[index])
        n_frames += 1
    return n_frames


def _plausible_times(values: np.ndarray) -> bool:
    return values.size == 0 or (
        np.all(np.isfinite(values)) and np.all(values >= 0) and np.all(np.diff(values) >= 0) and values[-1] < 1e12
    )


def detect_legacy_time_dtype(path: Path) -> str:
    """Width of a legacy long-double time file: X87 (16 bytes, x86-64 Linux) or '<f8' (8 bytes, Apple Silicon).

    Primary check: the entry count must match the companion file (frames of gillespie_lengths.bin for interval times,
    entries of gillespie_frap.bin for FRAP times). Runs that ended without closing their files (killed jobs) lose a few
    unflushed entries at the end of each file, so the counts can differ slightly: then the width whose count is clearly
    closest to the companion's wins. Fallback without a companion: whichever reading gives finite, non-negative,
    non-decreasing times. An empty file reads as empty either way and is reported as X87.
    """
    path = Path(path)
    size = path.stat().st_size
    if size == 0:
        return X87
    candidates = [dtype for dtype in (X87, "<f8") if size % _itemsize(dtype) == 0]
    if len(candidates) == 1:
        return candidates[0]
    if not candidates:
        raise ValueError(f"{path}: size {size} fits neither 8- nor 16-byte long doubles")

    companion = _LEGACY_TIME_COMPANIONS.get(path.name)
    if companion is not None and (path.parent / companion[0]).exists():
        companion_path = path.parent / companion[0]
        if companion[1] == "frames":
            n_expected = _count_frames(companion_path)
        else:
            n_expected = companion_path.stat().st_size // 4  # gillespie_frap.bin is <u4 in every version
        matches = [dtype for dtype in candidates if size // _itemsize(dtype) == n_expected]
        if len(matches) == 1:
            return matches[0]
        if n_expected > 0:
            # the two candidate counts differ by a factor 2; accept the closer one if it is within a quarter of the gap
            distances = sorted((abs(size // _itemsize(dtype) - n_expected), dtype) for dtype in candidates)
            gap = abs(size // _itemsize(X87) - size // _itemsize("<f8"))
            if distances[0][0] < gap / 4:
                return distances[0][1]

    plausible = []
    for dtype in candidates:
        try:
            if _plausible_times(_read_raw(path, dtype, mmap=False)):
                plausible.append(dtype)
        except (ValueError, OverflowError):
            pass
    if len(plausible) == 1:
        return plausible[0]
    raise ValueError(f"{path}: cannot decide between 8- and 16-byte long doubles ({plausible or 'neither plausible'})")


def _read_raw(path: Path, dtype: str, mmap: bool) -> np.ndarray:
    if dtype == X87:
        if path.stat().st_size == 0:
            return np.zeros(0, dtype=np.float64)
        return decode_x87(np.memmap(path, dtype=np.uint8, mode="r"))
    if path.stat().st_size == 0:
        return np.zeros(0, dtype=dtype)
    if mmap:
        return np.memmap(path, dtype=dtype, mode="r")
    return np.fromfile(path, dtype=dtype)


def read_array(path: Path | str, mmap: bool = False, output_format: OutputFormat | None = None) -> np.ndarray:
    """Read one binary output file as a flat array with the dtype of its run directory's format.

    Args:
        path: the binary file, inside its run directory.
        mmap: return a read-only np.memmap instead of loading the file (not possible for x87 files, which are decoded).
        output_format: format to use; default OutputFormat.for_run(path.parent).
    """
    path = Path(path)
    output_format = output_format or OutputFormat.for_run(path.parent)
    return _read_raw(path, output_format.dtype(path.name), mmap)


def read_entries(path: Path | str, start: int, stop: int, output_format: OutputFormat | None = None) -> np.ndarray:
    """Read entries [start, stop) of a flat binary file without loading the rest (negative indices count from the end)."""
    path = Path(path)
    output_format = output_format or OutputFormat.for_run(path.parent)
    dtype = output_format.dtype(path.name)
    itemsize = _itemsize(dtype)
    n_entries = path.stat().st_size // itemsize
    start, stop, _ = slice(start, stop).indices(n_entries)
    if stop <= start:
        return np.zeros(0, dtype=np.float64 if dtype == X87 else dtype)
    raw = np.memmap(path, dtype=np.uint8, mode="r", offset=start * itemsize, shape=((stop - start) * itemsize,))
    if dtype == X87:
        return decode_x87(raw)
    return np.frombuffer(raw.tobytes(), dtype=dtype)


def n_entries(path: Path | str, output_format: OutputFormat | None = None) -> int:
    """Number of entries of a flat binary file."""
    path = Path(path)
    output_format = output_format or OutputFormat.for_run(path.parent)
    return path.stat().st_size // _itemsize(output_format.dtype(path.name))


def iter_frames(path: Path | str, output_format: OutputFormat | None = None):
    """Yield the frames of a frame-structured file (lengths, cappers, sequestered, blocked): ``[n, v_0, ..., v_{n-1}]``."""
    flat = read_array(path, mmap=True, output_format=output_format)
    index = 0
    while index < flat.size:
        n_entries = int(flat[index])
        yield flat[index + 1:index + 1 + n_entries]
        index += 1 + n_entries


def write_output_format(run_directory: Path | str, overwrite: bool = False) -> dict:
    """Port a legacy run directory: write output_format.json with the dtypes LEGACY_FORMAT implies for its files.

    Long-double time files are detected (x87 or 8-byte) and recorded; no data file is changed. The written format keeps
    version 1, so readers know the data still has legacy precision. Returns the written content.
    """
    run_directory = Path(run_directory)
    format_path = run_directory / FORMAT_FILE
    if format_path.exists() and not overwrite:
        raise FileExistsError(f"{format_path} exists")
    legacy = OutputFormat.for_run(run_directory) if not format_path.exists() else OutputFormat(
        version=1, files=dict(LEGACY_FORMAT), run_directory=run_directory)
    files = {}
    for path in sorted(run_directory.glob("*.bin")):
        try:
            files[path.name] = legacy.dtype(path.name)
        except KeyError:
            continue
    content = {"format_version": 1, "byte_order": "little", "ported_from_legacy": True, "files": files}
    format_path.write_text(json.dumps(content, indent=4) + "\n")
    return content
