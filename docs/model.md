# Model

The solver simulates filaments as lists of monomers and evolves them with the Gillespie direct method.
This page lists what each run mode simulates and the rate of every reaction. The `multi_filament` mode is the model of the paper (Methods, "Simulations"); the notation follows the paper.

## Notation

| Symbol | Meaning | Input key / code |
|---|---|---|
| Ñ_FtsZ | total FtsZ | `monomer_reservoir` |
| N_FtsZ | FtsZ that is not a free monomer (in filaments or sequestered) | `n_gtp + n_gdp` |
| F = Ñ_FtsZ − N_FtsZ | free monomers | |
| Ñ_reg | total regulators (cappers) | `capper_reservoir` |
| N_reg | regulators bound to FtsZ (at a plus end or sequestering) | `n_cappers` |
| R = Ñ_reg − N_reg | free regulators | |
| N_fil | number of filaments, including sequestered complexes | `polymers.size()` |
| N_fil,u | filaments with an uncapped plus end | `polymers.size() − n_cappers` |
| N_GTP | GTP monomers in filaments | `n_gtp` |
| k_on, k_off, k_hyd | growth, minus-end loss, hydrolysis | `addition_rate`, `dissociation_rate`, `hydrolysis_rate` |
| K_nuc | nucleation constant (free : nucleation-competent monomers) | `poly_mono_fraction` |
| k_nuc, k_cap, k_seq, k_sev | nucleation, capping, sequestration, severing | `nucleation_rate`, `capping_rate`, `sequestration_rate`, `splitting_rate` |

A tilde means a total. Rates of reactions that use free monomers are defined for all-monomeric FtsZ and scaled by the free fraction F/Ñ_FtsZ; capping is scaled by R/Ñ_reg in the same way.

## State

A filament is a list of monomers of type GTP (`0`), GDP (`1`) or capper (`2`). The first entry is the **minus end**, which shrinks; the last is the **plus end**, which grows. A filament carries at most one capper, always at the plus end. Free monomers and free regulators are not tracked individually, only through the totals.

## Algorithm

Each step:

1. Every reaction computes its total rate r_i from the current state (all rates are recomputed every step).
2. The time step is dt = −ln(u) / Σ r_i with u uniform in [0, 1).
3. A reaction is chosen with probability r_i / Σ r_i.
4. The reaction picks one eligible site (filament or monomer) uniformly at random and changes the state.

Time, dt, rates and random numbers are double precision (single precision before output format version 2). The random number generator is `mt19937` seeded with `rng_seed`; uniform numbers come from `std::uniform_real_distribution<double>`, whose implementation differs between standard libraries, so the same seed gives different trajectories on Linux (libstdc++) and macOS (libc++).

The **reaction id** written to `gillespie_process.bin` and used by `effective_rates.csv` is the position of the reaction in the lists below. Optional reactions only get an id when they are switched on, so later ids shift. Analysis code that addresses reactions by index (including negative indices) must use the reaction set of that run.

## `multi_filament`

The paper model: many filaments drawing from a finite monomer pool, with optional regulators. Rates below are for a finite `monomer_reservoir` and no `gtp_reservoir`.

| id | Reaction | Rate | What happens |
|---|---|---|---|
| 0 | nucleation | k_nuc/K_nuc · F² / Ñ_FtsZ (first order, `poly_mono_fraction = 0`: k_nuc · F / Ñ_FtsZ) | new filament [GTP, GTP]. Rate is 0 if exactly one free monomer is left |
| 1 | denucleation | k_denuc · (number of dimers whose minus end is not GTP) | the dimer is removed; a capper on it is released |
| 2 | hydrolysis | k_hyd · N_GTP | a random GTP monomer in a filament becomes GDP |
| 3 | plus-end growth | k_on · F / Ñ_FtsZ · N_fil,u | a GTP monomer is added to a random uncapped plus end |
| 4 | minus-end shrinkage | k_off · (number of filaments with length > 2 and GDP at the minus end) | the minus-end monomer is released |
| (5) | minus-end growth, only with `second_order_start_growth` | k_on/K_nuc · F · N_fil / Ñ_FtsZ | a GTP monomer is added at the minus end of any filament. Not used in the paper |
| next | capping, if `capping_rate > 0` | k_cap · R / Ñ_reg · N_fil,u (without `capper_reservoir`: k_cap · N_fil,u) | a capper is added to a random uncapped plus end |
| next | sequestration, if `sequestration_rate > 0` | k_seq/K_nuc · R · F / Ñ_FtsZ | new complex [GTP, capper] that counts as a capped filament |
| next | severing, if `splitting_rate > 0` | k_sev · (monomers and cappers in filaments − N_fil), i.e. per bond | a random bond breaks; the plus-end piece becomes a new filament. Pieces of one monomer are released, a broken dimer denucleates |
| next | GTP recovery, if `gtp_reservoir > 0` | legacy GTP-reservoir variant | not used in the paper |

Without `monomer_reservoir` the monomer supply is unlimited: nucleation has the constant rate k_nuc and growth the rate k_on · N_fil,u.
k_nuc defaults to k_on and k_denuc to k_off.

Consequences worth knowing:

- **There is no uncapping reaction.** A capped filament keeps hydrolysing and losing monomers at its minus end until it is a dimer [GDP, capper]; denucleation then releases the regulator. How long a regulator stays bound is therefore set by filament length and k_off.
- **Sequestered complexes** count as filaments of length 2 and as capped (they cannot grow). They hydrolyse and then denucleate like any dimer. Subtract them when counting real filaments.
- **Relation to the paper's K_seq.** The paper writes r_seq = R/K_seq · k_on · F/Ñ_FtsZ. The solver computes k_seq/K_nuc · R · F/Ñ_FtsZ, so the paper rate is obtained with `sequestration_rate` = k_on · K_nuc / K_seq.
- **Paper reference value for capping:** k_cap = k_on · Ñ_reg / Ñ_FtsZ.

### FRAP

With `frap_time > 0`, every `frap_time` all monomers in filaments are bleached. Monomers that bind afterwards, by growth or nucleation, are fluorescent; cappers and the monomer of a sequestered complex never are. The solver writes the fluorescent count at every change; `cgc_interface evaluate-frap` extracts the half-recovery time after each bleach. With `fluorescence_limits`, the count is also written for filaments of length ≥ L only (the paper uses L_min = 5 to mimic the detection limit).

## `single_filament`

One filament that starts as [GTP, GTP], without reservoirs. Used for benchmarks against analytical results.

| id | Reaction | Rate |
|---|---|---|
| 0 | hydrolysis | k_hyd · N_GTP |
| 1 | minus-end shrinkage | k_off if length > 2 and GDP at the minus end |
| 2 | plus-end growth | k_on if uncapped |
| (3) | capping, if `capping_rate > 0` | k_cap if uncapped |
| last | reset | k_off once only a capper is left (never reached, see below) |

The reset reaction was meant to restart a filament that has shrunk away under its capper, but it never fires. It requires a filament that is a lone capper (length 1), while minus-end shrinkage requires length > 2, and the capper counts towards the length. A capped filament therefore stops shrinking at [GDP, capper], where no reaction is possible: nothing is left to hydrolyse, the plus end is capped, it is too short to shrink, and it is not a lone capper. **With capping, a run stops with "No reactions possible" (exit code 1)** once it reaches this state. Without capping, the filament never shrinks below two monomers and the run continues.

## `equilibrium_filament`

Filaments without hydrolysis (all monomers stay GTP) that grow and shrink at both ends, with a finite monomer pool. The minus end is slower by the factor w = `wegner_multiplier`. Used to compare treadmilling with equilibrium polymers.

| id | Reaction | Rate |
|---|---|---|
| 0 | nucleation | as in `multi_filament`, with k_nuc = k_on |
| 1 | minus-end growth | k_on/w · F/Ñ · N_fil (on filaments whose minus end is not a capper) |
| 2 | minus-end shrinkage | k_off · N_fil; a dimer denucleates instead |
| 3 | plus-end growth | k_on · F/Ñ · N_fil,u |
| 4 | plus-end shrinkage | k_off/w · N_fil,u; a dimer denucleates instead |
| (5) | capping, if `capping_rate > 0` | k_cap · R/Ñ_reg · N_fil,u (without `capper_reservoir`: constant k_cap) |
