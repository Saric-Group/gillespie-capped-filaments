import numpy as np

from .gillespie_solver import GillespieSolver

class BaseRateCalculator:
    def __init__(self, *args, **kwargs):
        pass

    def __call__(self, solver: GillespieSolver) -> float:
        return 0

class ConstantRate(BaseRateCalculator):
    def __init__(self, rate: float):
        self.rate = rate

    def __call__(self, solver: GillespieSolver) -> float:
        return self.rate
    
class GTPaseReservoirRate(BaseRateCalculator):
    def __init__(self, rate: float, n_reservoir: int):
        self.rate = rate
        self.n_reservoir = n_reservoir

    def __call__(self, solver: GillespieSolver) -> float:
        n_gtp = np.sum([1 for polymer in solver.state for monomer in polymer if monomer == 1])
        return self.rate * (self.n_reservoir - n_gtp) / self.n_reservoir

class CapperReservoir(BaseRateCalculator):
    def __init__(self, rate: float, n_reservoir: int):
        self.rate = rate
        self.n_reservoir = n_reservoir

    def __call__(self, solver: GillespieSolver) -> float:
        n_cappers = np.sum([1 for polymer in solver.state if polymer[-1] == 2])
        return self.rate * (self.n_reservoir - n_cappers) / self.n_reservoir
    
class MonomerReservoir(BaseRateCalculator):
    def __init__(self, rate: float, n_reservoir: int):
        self.rate = rate
        self.n_reservoir = n_reservoir

    def __call__(self, solver: GillespieSolver) -> float:
        n_monomers = np.sum([1 for polymer in solver.state for monomer in polymer if monomer != 2])
        return self.rate * (self.n_reservoir - n_monomers) / self.n_reservoir

class MonomerDependentRate(BaseRateCalculator):
    def __init__(self, rate: float, target_type: int):
        self.rate = rate
        self.target_type = target_type

    def __call__(self, solver: GillespieSolver) -> float:
        n_target = np.sum([1 for polymer in solver.state for monomer in polymer if monomer == self.target_type])
        return self.rate * n_target
    
class HydrolysisRate(BaseRateCalculator):
    def __init__(self, rate: float):
        self.rate = rate

    def __call__(self, solver: GillespieSolver) -> float:
        n_gtp = np.sum([1 for polymer in solver.state for monomer in polymer if monomer == 0 and len(polymer) > 1])
        return self.rate * n_gtp
    
class PolymerDependentRate(BaseRateCalculator):
    def __init__(self, rate: float):
        self.rate = rate

    def __call__(self, solver: GillespieSolver) -> float:
        return self.rate * len(solver.state)
    
class UncappedEndRate(BaseRateCalculator):
    def __init__(self, rate: float):
        self.rate = rate

    def __call__(self, solver: GillespieSolver) -> float:
        n_free_ends = np.sum([1 for polymer in solver.state if polymer[-1] != 2])
        return self.rate * n_free_ends
    
class CappedEndRate(BaseRateCalculator):
    def __init__(self, rate: float):
        self.rate = rate

    def __call__(self, solver: GillespieSolver) -> float:
        n_capped_ends = np.sum([1 for polymer in solver.state if polymer[-1] == 2])
        return self.rate * n_capped_ends

class HydrolisedStartRate(BaseRateCalculator):
    def __init__(self, rate: float):
        self.rate = rate

    def __call__(self, solver: GillespieSolver) -> float:
        n_hydrolised_starts = np.sum([1 for polymer in solver.state if polymer[0] == 1 and len(polymer) > 1])
        return self.rate * n_hydrolised_starts
    
class DenucleableMonomers(BaseRateCalculator):
    def __init__(self, rate: float):
        self.rate = rate

    def __call__(self, solver: GillespieSolver) -> float:
        n_denucleable_monomers = np.sum([1 for polymer in solver.state if len(polymer) == 1])
        return self.rate * n_denucleable_monomers