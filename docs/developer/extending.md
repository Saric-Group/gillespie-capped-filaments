# Extending the solver

Checklists for the most common changes. [Solver internals](solver.md) explains the classes involved. After any change, rebuild (`cmake --build build`) and run both test suites:

```bash
(cd build && ctest)
python -m unittest discover unittests      # the solver tests run only if build/cgcfilaments exists
```

## Add an input key

A key exists in four places, and `unittests/test_input_keys.py` checks that they agree (see also [Interface: Changing a key](../interface.md#changing-a-key)):

1. **`src/capped_filaments/input_keys.json`:** add the key with its type, default, symbol and meaning, under the run mode or modes that accept it. CMake embeds this file in the solver, so until you rebuild, the solver refuses the key as unknown.
2. **`lib/gillespie_solver/main.cpp`:** read the value with its default (`config.find(key)`). Pass it to the solver constructor. For `multi_filament`, that means adding it to the positional argument lists of `MultiFilament`, `MultiFilament::populate_reactions` and `FRAPSolver` (the constructor and its call of `populate_reactions`), and to both constructor calls in `main.cpp`.
3. **`src/capped_filaments/parameters.py`:** add a field, defaulting to `None`, to the dataclass of the run mode, and describe it in the class docstring.
4. **Docs:** run `python -m capped_filaments.input_keys docs --write` to regenerate the key tables in `docs/interface.md`. If the key changes a rate, also update the reaction table in [Model](../model.md).

A key that a run mode should accept but ignore goes into that mode's `ignored` section, with a reason.

## Add a reaction

1. **Rate:** write a rate calculator in `rate_calculators.{h,cpp}`, or reuse one. Derive it from `BaseReservoirCalculator` if it scales with a free fraction. Count the eligible sites from the state counters where possible; a full scan of the filaments costs O(N_fil) in every step.
2. **Mutation:** write the reaction in `reactions.{h,cpp}`. `react()` must count exactly the sites the calculator counts, scale the random number by that count and pick the site as the existing reactions do. If it needs a new kind of state change, add it as a virtual method of `BaseVState` and implement it in all three state layers (see below).
3. **Registration:** add the reaction in the run mode's `populate_reactions` (or constructor), behind an input key that switches it on, so that existing inputs keep their reaction set.
4. **Reaction ids:** the position in the list is the id written to `gillespie_process.bin`. Append new reactions after the existing ones of the same condition, and update the id tables in [Model](../model.md). Analysis code addresses reactions by index, sometimes from the end of the list (`effective_rates.csv`, `addition_reaction_index` in `calculate_temporal_spreads`). An inserted reaction shifts every later id.
5. **Tests:** add a test in `lib/test/test_reactions.cpp` that builds a small state, calls `calculate_rate` and `react`, and checks the counters. Call it from `test_instantiator.cpp`.

## Add per-filament or per-monomer state

- **Per-filament data:** put it in `VPolymer`, so that it moves with the filament when `polymers` is erased from or appended to. Then update `split`, `denucleate`, `nucleate` and `nucleate_capped` to set or carry it.
- **Data used only by a state layer:** add a parallel array to that layer, as `lifetimes` and `is_fluorescent` do. Every override that adds, removes or moves monomers or filaments must update the array in the same way.
- **New global counters:** add them to `BaseVState`. Consider a recount check in `PrintGillespieState::print`, like the one for cappers.

## Add an output file

1. **Type:** add its on-disk type in `output_format.h`, and write it with `output_format::write_binary<T>`.
2. **Format list:** list the file in `output_format::write_output_format` (`output_format.cpp`) so that `output_format.json` names its dtype.
3. **Writer:** write it from a printer (once per step or per frame), or from a state class (per event). Flush and close it in `finish()`.
4. **Docs:** add a row to the output table in [Interface](../interface.md#output-files).
5. **Reader:** add a reader in `capped_filaments.cgc_interface.CGCAnalysis` that uses `capped_filaments.io.read_array` or `iter_frames`. The dtype then comes from `output_format.json`.
6. **Workflow:** no change is needed. The run rule only declares `gillespie.finished`, so the workflow only changes when an evaluation uses the new file.

## Add an evaluation

1. **Method:** write a `CGCAnalysis` method that reads one run directory and, with `dump=True`, writes to `<run>/evaluations/`. Then add a `click` command in `CGCAnalysisCLI`, and register it on `cli`.
2. **Workflow:** add the files it writes to `EVALUATION_OUTPUTS` in `workflow/rules/common.smk`, add a rule in `workflow/rules/evaluate.smk`, and add the evaluation to the run modes in `config/config.yaml` (`evaluations`).
3. **Loader:** if analysis code should get the result from `CGCAnalysisUtilities.load_evaluations`, read it there.
4. **Docs:** document the evaluation in the docstring, and add a row to the evaluation table in [Pipeline](../pipeline.md#evaluations).

## Add a run mode

1. **Keys:** add the run mode to `input_keys.json`. Use `"extends"` if it is an existing mode plus some keys.
2. **Solver:** write a solver class derived from `GillespieSolver`, or from an existing mode. It chooses its state class and adds its reactions.
3. **Dispatch:** add a branch in `main.cpp` that reads the keys, constructs the solver, sets the printer, calls `write_output_format` and runs.
4. **Python and docs:** add a parameter class in `parameters.py` and a section in [Model](../model.md). Also add the mode's evaluations in `config/config.yaml`.
