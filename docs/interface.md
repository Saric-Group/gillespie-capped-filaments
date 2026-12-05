# Interface: solver input and output

This page is the contract between the C++ solver and the Python package. If you change a key, a default or a dtype on one side, change the other side and this page in the same commit.

- Input keys are defined once in `src/capped_filaments/input_keys.json`. The solver embeds that file at build time and checks every input against it (`lib/gillespie_solver/input_validation.cpp`) before `main.cpp` reads the values; the Python side is `capped_filaments.input_keys` and the parameter classes in `src/capped_filaments/parameters.py`.
- Output files are written by `lib/gillespie_solver/printers.cpp` and the state classes in `lib/gillespie_solver/gillespie_states.h`, all through `write_binary` in `lib/gillespie_solver/output_format.h`, which defines the on-disk types. The Python readers are in `src/capped_filaments/io.py` (`read_array`, `iter_frames`); the `CGCAnalysis.load_*` methods use them.

The key tables below are generated from `input_keys.json`; do not edit them by hand (see [Changing a key](#changing-a-key)).

## Input: `cgc_input.json`

`cgcfilaments -in <file>` reads one JSON object (default file `cgc_input.json`). `run_mode` selects the solver. Keys marked **required** must be present; any other missing key gets the default shown.

Example of a multi-filament run with FRAP, monomer lifetimes and splitting: [`examples/multi_filament_input.json`](examples/multi_filament_input.json).

**The input is checked strictly before the run starts.** The solver exits with code 1 and prints one `Input error:` line per problem if a key is unknown for the run mode (a typo such as `seed` instead of `rng_seed`), has the wrong type, has a value outside its choices, or if a required key is missing. Keys that a run mode accepts but does not use print an `Input warning:` and are otherwise ignored.

Types: `float` is any number; `count` is a whole number ≥ 0 (`50` or `50.0`); `integer` is a whole number; `bool` is `true`/`false` (not `0`/`1`); `count_list` is a list of counts.

To check inputs without running the solver, for example a whole experiment before submitting it:

```bash
python -m capped_filaments.input_keys check experiments/<exp>      # every cgc_input.json below the directory
```

On the Python side, use the parameter class of the run mode (`capped_filaments.parameters`, also importable from `cgc_interface`) and write `params.to_dict()`: fields left at `None` are dropped, so the C++ default applies, and the result is checked against the same key definition (`ValueError` for an input the solver would refuse).

| Python class | `run_mode` |
|---|---|
| `SingleFilamentParameters` | `"single_filament"` |
| `MultiFilamentParameters` | `"multi_filament"` |
| `EquilibriumFilamentParameters` | `"equilibrium_filament"` |

Rates are in 1/s and times in s (any unit works as long as it is consistent; the paper uses seconds). Symbols are those of [model.md](model.md).

### Keys of all run modes

<!-- input-keys:common:start (generated from input_keys.json, do not edit) -->
| Key | Type | Default | Meaning |
|---|---|---|---|
| `run_mode` | string | **required** | one of `multi_filament`, `single_filament`, `equilibrium_filament`; selects the solver |
| `sim_time` | float | **required** | simulated time |
| `rng_seed` | integer | `123` | seed of the Mersenne Twister |
| `print_interval` | float | `0` | minimum simulated time between two output frames; `0` writes a frame after every step |
| `print_mode` | string | `"standard"` | one of `standard`, `visualise`; `"visualise"` also writes `visualisation.txt` |
| `monomer_lifetimes` | bool | `false` | write `gillespie_monomer_lifetimes.bin` |
| `lifetime_filename` | string | `"gillespie_monomer_lifetimes.bin"` | name of the lifetime file |
<!-- input-keys:common:end -->

### `multi_filament`

Keys of this mode, plus the keys of all run modes:

<!-- input-keys:multi_filament:start (generated from input_keys.json, do not edit) -->
| Key | Type | Default | Symbol | Meaning |
|---|---|---|---|---|
| `addition_rate` | float | **required** | k_on | growth of an uncapped plus end |
| `dissociation_rate` | float | **required** | k_off | loss of a GDP monomer at the minus end |
| `hydrolysis_rate` | float | **required** | k_hyd | hydrolysis of one GTP monomer in a filament |
| `monomer_reservoir` | count | `0` | Ñ_FtsZ | total FtsZ. `0` = unlimited monomers: nucleation and growth rates are not scaled by the free fraction |
| `poly_mono_fraction` | float | `0` | K_nuc | `> 0`: second-order nucleation with this constant; `0`: first-order nucleation. Ignored without `monomer_reservoir` |
| `nucleation_rate` | float | `0` → `addition_rate` | k_nuc | nucleation rate constant |
| `denucleation_rate` | float | `0` → `dissociation_rate` |  | rate at which a dimer whose minus end is not GTP falls apart |
| `capping_rate` | float | `0` | k_cap | `0` = no capping reaction |
| `capper_reservoir` | count | `0` | Ñ_reg | total regulators. `0` = capping is not scaled by the free regulator fraction |
| `sequestration_rate` | float | `0` | k_seq | `0` = no sequestration. Needs `monomer_reservoir` and `poly_mono_fraction > 0` (the solver exits otherwise); see [model.md](model.md#multi_filament) for the relation to K_seq |
| `splitting_rate` | float | `0` | k_sev | severing per bond. `0` = no severing |
| `second_order_start_growth` | bool | `false` |  | growth at the minus end; needs `poly_mono_fraction`. Not used in the paper |
| `gtp_reservoir` | count | `0` |  | legacy GTP-reservoir model; cannot be combined with `poly_mono_fraction`. Not used in the paper |
| `gtp_recovery_rate` | float | `0` → `hydrolysis_rate` |  | only with `gtp_reservoir` |
| `frap_time` | float | `0` |  | `> 0`: bleach all monomers every `frap_time` and write the FRAP files. Also always writes the lifetime file |
| `fluorescence_limits` | count_list | `[]` | L_min | extra FRAP files counting only filaments of length ≥ L; needs `frap_time` |
<!-- input-keys:multi_filament:end -->

### `single_filament`

One filament, used for benchmarks. Keys of this mode, plus the keys of all run modes:

<!-- input-keys:single_filament:start (generated from input_keys.json, do not edit) -->
| Key | Type | Default | Symbol | Meaning |
|---|---|---|---|---|
| `addition_rate` | float | **required** | k_on | growth at the plus end |
| `dissociation_rate` | float | **required** | k_off | loss of a GDP monomer at the minus end |
| `hydrolysis_rate` | float | **required** | k_hyd | hydrolysis of one GTP monomer |
| `capping_rate` | float | `0` | k_cap | `0` = no capping |
<!-- input-keys:single_filament:end -->

### `equilibrium_filament`

Growth and shrinkage at both ends (no hydrolysis), see [model.md](model.md#equilibrium_filament).

<!-- input-keys:equilibrium_filament:start (generated from input_keys.json, do not edit) -->
| Key | Type | Default | Meaning |
|---|---|---|---|
| `addition_rate` | float | **required** | growth at the plus end |
| `dissociation_rate` | float | **required** | shrinkage at the minus end |
| `monomer_reservoir` | count | **required** | total monomers |
| `wegner_multiplier` | float | `10` | the opposite ends grow and shrink with `addition_rate / wegner_multiplier` and `dissociation_rate / wegner_multiplier` |
| `poly_mono_fraction` | float | `0` | as in `multi_filament`; nucleation uses `addition_rate` |
| `capping_rate` | float | `0` | `0` = no capping |
| `capper_reservoir` | count | `0` | with `0`, capping has a constant total rate `capping_rate` (not per end) |
| `frap_time` | float | `0` | as in `multi_filament` |

Accepted with a warning, no effect in this mode: `nucleation_rate` (nucleation uses addition_rate in this mode); `denucleation_rate` (not used in this mode); `fluorescence_limits` (not used in this mode).
<!-- input-keys:equilibrium_filament:end -->

`EquilibriumFilamentParameters` keeps fields for the ignored keys so that old inputs still load; `to_dict()` does not write them.

### Changing a key

A key exists in four places, and the tests check that they agree:

1. **`src/capped_filaments/input_keys.json`**: type, default (as shown in the docs), symbol, meaning. Rebuild the solver afterwards: CMake embeds the file, so a key that is not listed there is refused at run time.
2. **`lib/gillespie_solver/main.cpp`**: read the value (with its default) and pass it to the solver.
3. **`src/capped_filaments/parameters.py`**: a field in the parameter class of the run mode (`unittests/test_input_keys.py` fails if the fields and the key definition differ).
4. **This page**: `python -m capped_filaments.input_keys docs --write` regenerates the tables; `python -m capped_filaments.input_keys docs` (also run by the tests) fails while they are out of date.

A key that a run mode should accept but not use goes into that mode's `ignored` section with a reason. A new run mode that is an existing one plus some keys uses `"extends"` (and optionally `"exclude"`).

## Output files

All files are written to the solver's working directory. Binary files are flat little-endian streams of one fixed-width type each, with no header, so they have the same size and meaning on every machine (output format version 2). Next to them the solver writes **`output_format.json`** with the format version and the NumPy dtype of every binary file the run can produce:

```json
{"format_version": 2, "byte_order": "little",
 "files": {"gillespie_timesteps.bin": "<f8", "gillespie_process.bin": "<u4", ...}}
```

Read the files with `capped_filaments.io.read_array(path)` (or `iter_frames` for frame files): the dtype is taken from that file, so analysis code never names a dtype.

| File | Written | dtype | Content |
|---|---|---|---|
| `gillespie_timesteps.bin` | every step | `<f8` | time step dt |
| `gillespie_process.bin` | every step | `<u4` | id of the reaction that fired (order in [model.md](model.md)) |
| `gillespie_interval_times.bin` | every frame | `<f8` | simulated time of the frame |
| `gillespie_lengths.bin` | every frame | `<u8` | frame = `[n_filaments, L_0, …, L_{n−1}]`, lengths include a tip capper |
| `gillespie_cappers.bin` | every frame | `<u8` | frame = `[n_capped, i_0, …]`, indices into that frame's filament list |
| `gillespie_sequestrated.bin` | every frame | `<u8` | frame = `[n_sequestered, i_0, …]`, same indexing |
| `gillespie_monomer_lifetimes.bin` | whenever a monomer leaves a filament | `<f8` | time between the monomer's binding and unbinding. Not written for cappers or for sequestered complexes |
| `gillespie_frap.bin` | at every change of the fluorescent count, and at each bleach | `<u4` | number of fluorescent (unbleached) monomers in filaments |
| `gillespie_frap_times.bin` | with every `gillespie_frap.bin` entry | `<f8` | time of the entry |
| `gillespie_frap_limit<L>.bin` | with every `gillespie_frap.bin` entry | `<u4` | fluorescent monomers in filaments of length ≥ L |
| `visualisation.txt` | every frame, `print_mode: "visualise"` | text | `TIME: <t>`, then one line per filament with its monomer types |

Notes:

- A **step** is one Gillespie reaction. A **frame** is written after the first step whose time is at least `print_interval` after the previous frame, so frame times are not exact multiples of `print_interval`; use `gillespie_interval_times.bin`.
- **Filament indices are only valid within one frame.** Filaments are removed from the middle of the list and added at the end, and there is no persistent filament ID.
- **Monomer types** in `visualisation.txt` and in the solver state: `0` GTP, `1` GDP, `2` capper. Index 0 of a filament is the minus (shrinking) end, the last entry the plus (growing) end; a capper always sits at the plus end.
- Sequestered complexes (a GTP monomer bound to a regulator) count as filaments of length 2 in `gillespie_lengths.bin` and as capped. Subtract them when you need the number of real filaments.
- The FRAP files are written at every change of the fluorescent count, not per frame, so they can be much larger than the other files.
- `run_mode: "single_filament"` and `"equilibrium_filament"` write the same per-step and per-frame files.

## Older runs (format version 1)

Run directories without `output_format.json` were written before format version 2 (December 2026). `capped_filaments.io` reads them with `LEGACY_FORMAT`: `gillespie_timesteps.bin` and the lifetime file are `<f4`, the frame files `<u8`, process and FRAP counts `<u4`. The two time files (`gillespie_interval_times.bin`, `gillespie_frap_times.bin`) hold a C++ `long double`, whose size depends on the machine that ran the solver: 16-byte x87 extended precision on x86-64 Linux (the cluster), 8 bytes on Apple Silicon. The reader detects the width per file (entry count against `gillespie_lengths.bin` / `gillespie_frap.bin`) and decodes x87 values to float64.

`python -m capped_filaments.format_check <experiments dir>` checks a sample of run directories (sizes, entry counts, time values) without loading large files. With `--port` it writes an `output_format.json` into each legacy run that passed, recording the detected dtypes (`format_version` stays 1, x87 files are marked `"x87"`). No data file is changed; reading then no longer needs detection. Each run is reported `ok`, `warn` (readable, but with data defects such as a few entries lost at the end of a killed job, a truncated last frame or a few negative lifetimes) or `FAIL` (a file cannot be read with the expected format); `--port` skips `FAIL` runs. On the cluster data (December 2026, 74 sampled runs) every run was readable and every legacy time file was x87.
