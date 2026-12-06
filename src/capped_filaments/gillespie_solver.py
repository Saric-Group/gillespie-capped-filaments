"""Pure-Python Gillespie solver: a small prototype of the C++ solver, kept for tests and experiments.

Not used by ``cgcfilaments`` or the evaluations, and not the paper model. The state is a list of filaments, each a
list of monomer types (0 GTP, 1 GDP, 2 capper). Reactions (``reactions.py``) and rate calculators
(``rate_calculators.py``) are callables that take the solver; unlike the C++ code, a new filament is a single monomer.
"""
from typing import Callable, Type, Self
import numpy as np

class GillespieSolver:
    """Gillespie direct method on ``state`` with user-supplied (reaction, rate calculator) pairs.

    Attributes:
        state: Filaments as lists of monomer types.
        history: ``(t, reaction index, filament lengths)`` after every step; index -1 if the reaction failed.
        creation_times, survival_times: Bookkeeping for the ``Timed*`` reactions (monomer lifetimes).
    """
    def __init__(self, rng: np.random.Generator=None):
        if rng is None:
            rng = np.random.default_rng()
        self.rng: np.random.Generator = rng

        self.state: list[list[int]] = []
        self.reactions: list[Callable[[Self], None]] = []
        self.rate_calculators: list[Callable[[Self], float]] = []

        # time logging for monomers
        self.creation_times: list[list[float]] = []
        self.survival_times: list[float] = []

        self.t = 0
        self.history = []

    def add_reaction(
            self, 
            reaction: Callable[[Self], None], 
            rate_calculator: Callable[[Self], float]
        ) -> None:
        """Register a reaction (returns 1 on success, 0 if it could not fire) with the calculator of its total rate."""
        self.reactions.append(reaction)
        self.rate_calculators.append(rate_calculator)
    
    def step(self):
        """One step: compute all rates, advance ``t`` by an exponential waiting time, fire one reaction."""
        rates = [rate_calculator(self) for rate_calculator in self.rate_calculators]
        total_rate = np.sum(rates)

        dt = self.rng.exponential(scale=1./total_rate)
        self.t += dt
        reaction_index = self.rng.choice(len(self.reactions), p=[rate / total_rate for rate in rates])

        reaction = self.reactions[reaction_index]
        # reactions return 0 if they can't be performed
        res = reaction(self)

        if res:
            self.history.append((self.t, reaction_index, [len(polymer) for polymer in self.state]))
        else:
            # TODO: make this raise an error, this should technically not happen
            print("Reaction failed, attemped %u" %reaction_index)
            print(rates)
            print(self.state)
            self.history.append((self.t, -1, [len(polymer) for polymer in self.state]))

    def run(self, t_max):
        """Step until ``t`` reaches ``t_max``."""
        while self.t < t_max:
            self.step()