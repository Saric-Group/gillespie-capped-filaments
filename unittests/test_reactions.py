# TODO: this expects a type of history that does not exist anymore, fix
import unittest

import numpy as np

from capped_filaments.gillespie_solver import GillespieSolver
import capped_filaments as cf

class TestReactions(unittest.TestCase):
    def test_constant(self):
        rates = np.logspace(-1, 3, 5)
        for rate in rates:
            target_dt = 1./rate
            const_rate_solver = GillespieSolver()
            const_rate_solver.add_reaction(
                cf.reactions.BaseReaction(),
                cf.rate_calculators.ConstantRate(rate)
            )
            const_rate_solver.run(1e5*target_dt)
            times, reactions, _ = zip(*const_rate_solver.history)

            dts = np.diff(times)
            assert np.allclose(np.mean(dts), target_dt, atol=1e-1), f"Mean dt: {np.mean(dts)}, Target dt: {target_dt}"

    def test_nucleation(self):
        const_rate_nucleator = GillespieSolver()
        const_rate_nucleator.add_reaction(
            cf.reactions.Nucleation(),
            cf.rate_calculators.ConstantRate(10)
        )
        const_rate_nucleator.run(5)

        times, reactions, _ = zip(*const_rate_nucleator.history)
        assert len(reactions) == len(const_rate_nucleator.state), f"Number of reactions: {len(reactions)}, Number of states: {len(const_rate_nucleator.state)}"

    def test_growth(self):
        const_rate_adder = GillespieSolver()
        const_rate_adder.state = [[0], [0], [0]]
        const_rate_adder.add_reaction(
            cf.reactions.EndGrowth(),
            cf.rate_calculators.ConstantRate(10)
        )

        const_rate_adder.run(5)
        times, reactions, _ = zip(*const_rate_adder.history)

        added_monomers = 0
        for polymer in const_rate_adder.state:
            assert np.all(np.logical_not(polymer)), f"Found invalid polymer containing hydrolised monomer: {polymer}"
            added_monomers += len(polymer) - 1

        assert len(reactions) == added_monomers, f"Number of reactions: {len(reactions)}, Number of monomers: {added_monomers}"

    def test_shrinkage(self):
        const_rate_remover = GillespieSolver()
        const_rate_remover.add_reaction(
            cf.reactions.StartShrinkage(),
            cf.rate_calculators.ConstantRate(10)
        )

        const_rate_remover.state = [[1, 0, 0], [1, 0, 0], [1, 0, 0], [1]]
        n_removable = np.sum([1 for polymer in const_rate_remover.state if len(polymer) > 1 and polymer[0] == 1])
        n_init_monomers = np.sum([len(polymer) for polymer in const_rate_remover.state])

        const_rate_remover.run(5)
        times, reactions, _ = zip(*const_rate_remover.history)

        n_final_monomers = np.sum([len(polymer) for polymer in const_rate_remover.state])
        removed_monomers = n_init_monomers - n_final_monomers
        n_reactions = np.count_nonzero(np.array(reactions)>=0)

        assert n_reactions == removed_monomers, f"Number of reactions: {n_reactions}, Number of removed monomers: {removed_monomers}"
        assert removed_monomers == n_removable, f"Number of removed monomers: {removed_monomers}, Number of removable monomers: {n_removable}"

    def test_hydrolysis(self):
        const_rate_hydroliser = GillespieSolver()
        const_rate_hydroliser.add_reaction(
            cf.reactions.Hydrolysis(),
            cf.rate_calculators.ConstantRate(10)
        )
        const_rate_hydroliser.state = [[0, 0, 0], [0, 0, 0], [0, 0, 0], [2]]
        n_hydrolisable = np.sum([1 for polymer in const_rate_hydroliser.state for monomer in polymer if len(polymer) > 1 and monomer == 0])

        const_rate_hydroliser.run(5)
        times, reactions, _ = zip(*const_rate_hydroliser.history)

        n_reactions = np.count_nonzero(np.array(reactions)>=0)
        n_final_hydrolised = np.sum([1 for polymer in const_rate_hydroliser.state for monomer in polymer if monomer == 1])

        assert n_reactions == n_final_hydrolised, f"Number of reactions: {n_reactions}, Number of hydrolised monomers: {n_final_hydrolised}"
        assert n_final_hydrolised == n_hydrolisable, f"Number of hydrolised monomers: {n_final_hydrolised}, Number of hydrolisable monomers: {n_hydrolisable}"

    def test_timing(self):
        timing_debug_solver = DebugTimingSolver()
        k_a = 10
        k_d = 10
        k_h = 10

        # add nucleation for pool of monomers
        timing_debug_solver.add_reaction(
            cf.reactions.TimedNucleation(),
            cf.rate_calculators.ConstantRate(k_a)
        )
        # denucleation can just be constant maybe? if not could also be coupled to monomer pool
        timing_debug_solver.add_reaction(
            cf.reactions.TimedDenucleation(),
            cf.rate_calculators.DenucleableMonomers(k_d)
        )

        # add end growth and shrinkage for pool of polymers
        timing_debug_solver.add_reaction(
            cf.reactions.TimedEndGrowth(),
            cf.rate_calculators.UncappedEndRate(k_a)
        )
        timing_debug_solver.add_reaction(
            cf.reactions.TimedStartShrinkage(),
            cf.rate_calculators.HydrolisedStartRate(k_d)
        )

        # add hydrolysis
        timing_debug_solver.add_reaction(
            cf.reactions.Hydrolysis(),
            cf.rate_calculators.HydrolysisRate(rate=k_h)
        )
        # add capping based on reservoir
        timing_debug_solver.add_reaction(
            cf.reactions.TimedEndCapping(),
            cf.rate_calculators.UncappedEndRate(k_a)
        )

        # solver now checks shapes through assertions in step() method
        timing_debug_solver.run(500)

class DebugTimingSolver(cf.gillespie_solver.GillespieSolver):
    def step(self):
        super().step()

        assert len(self.state) == len(self.creation_times), f"Number of states: {len(self.state)}, Number of creation times: {len(self.creation_times)} at time {self.t} after {len(self.history)} steps"
        for ii_polymer, polymer in enumerate(self.state):
            assert len(polymer) == len(self.creation_times[ii_polymer]), f"Number of monomers in state {ii_polymer}: {len(polymer)}, Number of creation times: {len(self.creation_times[polymer])} at time {self.t} after {len(self.history)} steps"