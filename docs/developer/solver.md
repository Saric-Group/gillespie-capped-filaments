# Solver internals

How `cgcfilaments` (`lib/gillespie_solver/`, C++14) is organised and what happens in one step. The model it simulates is described in [Model](../model.md), and its files in [Interface](../interface.md). The headers carry `///` comments for every class; this page is the overview.

## Files

| File | Contents |
|---|---|
| `main.cpp` | reads and validates `cgc_input.json`, builds the solver of the run mode, sets the printer, writes `output_format.json`, runs |
| `input_validation.{h,cpp}` | strict input check against the embedded `input_keys.json` |
| `gillespie_solver.{h,cpp}` | `GillespieSolver`: reactions, step, run |
| `gillespie_states.h` | the state classes (header only; `gillespie_states.cpp` is empty) |
| `rate_calculators.{h,cpp}` | one class per rate formula |
| `reactions.{h,cpp}` | one class per state change |
| `multi_filament.{h,cpp}` | `MultiFilament`, `FRAPSolver` (run mode `multi_filament`, the paper model) |
| `single_filament.{h,cpp}` | `SingleFilamentGillespie` |
| `equilibrium_filament.{h,cpp}` | `EquilibriumFilament`, `EquilibriumFilamentFRAP` and their special reactions |
| `printers.{h,cpp}` | `PrintGillespieState`, `VisualisationPrinter` |
| `output_format.{h,cpp}` | on-disk types, `write_binary`, `write_output_format` |

## Object model

```
GillespieSolver
  reactions       : vector<unique_ptr<BaseReaction>>   index = reaction id in gillespie_process.bin
  rates           : vector<double>                      parallel to reactions
  gillespie_state : BaseVState*                         owned, deleted in ~GillespieSolver
  printer         : unique_ptr<BasePrinter>
  step(), run(t_max)
   ├─ SingleFilamentGillespie
   ├─ MultiFilament                populate_reactions(...)
   │    └─ FRAPSolver              step(): bleach every frap_time, then GillespieSolver::step()
   └─ EquilibriumFilament
        └─ EquilibriumFilamentFRAP

BaseReaction       { unique_ptr<BaseRateCalulator> rate_calculator; int react(BaseVState*, double* u) }
BaseRateCalulator  { double rate; int calculate_rate(BaseVState*, double* out) }
  └─ BaseReservoirCalculator   helpers that multiply by the free fraction of a reservoir
```

A **reaction** is a pair: a rate calculator that counts the eligible sites and multiplies by the rate constant (and by free fractions), and `react`, which picks one of these sites uniformly and applies a state mutation. Site counting is written twice, once in the calculator and once in `react` (for example `HydrolisedStartRate::calculate_rate` and `StartShrinkage::react`), and the two must agree. If `react` finds no site, it returns 0 and the run aborts with "Reaction failed" (exit code 1).

The class name `BaseRateCalulator` keeps its historical spelling.

## State

`gillespie_states.h` defines the state in three layers. Each override calls its parent first and then updates its own data:

- **`GillespieState`** changes `polymers` and keeps the counters `n_gtp`, `n_gdp`, `n_cappers` and `n_sequestrated`.
- **`TimedGillespieState`** adds `lifetimes[p][m]`, the time monomer `m` of filament `p` bound. Whenever a monomer leaves a filament, it writes the monomer's lifetime to the lifetime file. Cappers and the monomers of sequestered complexes are skipped.
- **`FRAPGillespieState`** adds `is_fluorescent[p][m]`. It writes the FRAP files at **every change** of the fluorescent count, not per frame, which is why these files are so large.

A filament (`VPolymer`) is a `vector<int>` of monomer types (0 GTP, 1 GDP, 2 capper). Index 0 is the minus end; `back()` is the plus end. A filament carries at most one capper, always last. Free monomers and regulators are not stored. They are derived from the counters:

- free monomers F = `monomer_reservoir − (n_gtp + n_gdp)`;
- free regulators R = `capper_reservoir − n_cappers`;
- uncapped plus ends = `polymers.size() − n_cappers`.

Things to keep in mind when changing the state:

- **Filament indices are not stable.** `denucleate` erases from the middle of `polymers`, and `split` appends the new piece at the back. There is no persistent filament ID. The indices in the capper and sequestered output files refer to their own frame only.
- The data of the upper layers lives in **arrays parallel to `polymers`**. Every mutation that adds, removes or reorders filaments or monomers must update them in the same way.
- `grow_start` and `shrink_start` insert and erase at the front of a `std::vector`, which costs O(length).

## One step

`GillespieSolver::step()`:

1. **Recompute every rate** from scratch, and set `step_rate = Σ rates`. Some calculators scan all filaments (`HydrolisedStartRate`, `DenucleationRate`), so this is O(N_fil) per step. If `step_rate` is 0, the step fails with "No reactions possible".
2. **Draw the time step:** `dt = −ln(u₁) / step_rate`.
3. **Choose a reaction** by a linear scan of the cumulative rates with `u₂ · step_rate`.
4. **React:** `react()` gets `u₃`, multiplies it by its site count and walks the filaments to the chosen site. Hydrolysis walks all monomers, which is O(N_monomers).
5. **Advance time:** `time += dt`.

`run(t_max)` repeats this and calls `printer->print(this)` after each step. The printer writes dt and the reaction id every step, and a frame (time, lengths, cappers, sequestered) once at least `print_interval` has passed since the last frame. At the end, `run` calls `printer->finish()` and `gillespie_state->finish()`, which flush and close all files. The streams are not closed in destructors. A run that is killed therefore loses the unflushed end of its files, which `capped_filaments.format_check` reports as a warning.

While writing a frame, the printer recounts capped and sequestered filaments. It prints a warning if the recount disagrees with the state's counters, which makes it a cheap invariant check for new state.

## FRAP

`FRAPSolver::step()` (and the same code in `EquilibriumFilamentFRAP`) checks `time_since_last_frap ≥ frap_time` before every step. When that holds, it clears every fluorescence flag, writes an entry with count 0 and resets the timer. Bleaches therefore happen at the first step after each multiple of `frap_time`. Monomers that bind afterwards are fluorescent; cappers and the monomer of a sequestered complex never are. `write_limit_fluorescence` recounts the fluorescent monomers in filaments of length ≥ L by a full scan at every FRAP entry.

## Precision and random numbers

Since output format version 2, everything is `double`: rates, `dt`, `time`, lifetimes and the uniform numbers from `std::uniform_real_distribution<double>` driven by `std::mt19937`, which is seeded with `rng_seed`. Before version 2, rates, `dt` and the random numbers were `float` and `time` was `long double`. The two versions therefore give different trajectories for the same seed. The standard libraries implement the uniform distribution differently, so the same seed also gives different trajectories with libstdc++ (Linux) and libc++ (macOS).

All binary output goes through `output_format::write_binary<T>` with the types in `output_format.h`. `main.cpp` refuses to run on a big-endian host.

## Run modes

`main.cpp` dispatches on `run_mode`. For each mode it reads every key by hand (`config.find(key)` with the default inline), constructs the solver with a long positional argument list, seeds it, attaches the printer from `print_mode`, writes `output_format.json` and calls `run(sim_time)`. Before any of this, `validate_input` has rejected unknown keys, wrong types and missing required keys, so `main.cpp` only handles valid input.

`MultiFilament::populate_reactions` chooses each reaction's rate calculator from the reservoirs that are set (monomer, capper, legacy GTP). It adds the optional reactions only when their rate is non-zero, which shifts the ids of later reactions (see [Model](../model.md)).

Each mode has a different known quirk:

- **`multi_filament` severing:** `split` handles three special cases. Splitting at index 0 is minus-end shrinkage, splitting at index L−2 releases the plus-end monomer or capper, and a split dimer denucleates.
- **`single_filament` reset:** shrinkage stops at [GDP, capper], and the reset (a special reaction in `single_filament.h`) takes the filament from there back to [GTP, GTP] (see [Model](../model.md#single_filament)).
- **`EndGrowth::react` failures:** it returns 0 without a message on failure, unlike the other reactions, which print "X failed".

## Tests

`lib/test/` builds `TestInstantiator`, which `ctest` runs. It covers nucleation, hydrolysis, addition, capping, the equilibrium minus-end shrinkage and the input validation. Each test is a function in `test_reactions.cpp` or `test_input_validation.cpp`, called from `test_instantiator.cpp`. The Python tests (`python -m unittest discover unittests`) check the key definition against the parameter classes and the docs, as well as the output-format readers. Some of them run the built solver and are skipped if `build/cgcfilaments` is missing.

To debug with VS Code, see `lib/README.md`.
