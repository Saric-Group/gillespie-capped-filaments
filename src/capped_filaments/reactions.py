from  .gillespie_solver import GillespieSolver

class BaseReaction:
    # TODO: all of these do multiple loops through state and only then pick from possibilities
    # this is not how Gillespie proposed it, but has the same effect
    def __init__(self, *args, **kwargs):
        pass

    def __call__(self, solver: GillespieSolver) -> None:
        return 1

class Nucleation(BaseReaction):
    def __call__(self, solver: GillespieSolver) -> None:
        solver.state.append([0])
        return 1
    
class TimedNucleation(Nucleation):
    def __call__(self, solver: GillespieSolver) -> None:
        super().__call__(solver)
        solver.creation_times.append([solver.t])
        return 1

class Denucleation(BaseReaction):
    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.target_state: int = None

    def __call__(self, solver: GillespieSolver) -> None:
        if not len(solver.state):
            return 0

        possible_states = [state_ind for state_ind in range(len(solver.state)) if len(solver.state[state_ind]) == 1]
        if not len(possible_states):
            return 0
        
        self.target_state = solver.rng.choice(possible_states)
        solver.state.pop(self.target_state)
        return 1

class TimedDenucleation(Denucleation):
    def __call__(self, solver: GillespieSolver) -> None:
        super().__call__(solver)
        solver.survival_times.append(solver.t - solver.creation_times.pop(self.target_state)[0])
        return 1

class EndGrowth(BaseReaction):
    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.target_state: int = None

    def __call__(self, solver: GillespieSolver) -> None:
        if not len(solver.state):
            return 0

        possible_states = [state_ind for state_ind in range(len(solver.state)) if solver.state[state_ind][-1] != 2]
        if not len(possible_states):
            print("No states found in EndGrowth")
            return 0

        self.target_state = solver.rng.choice(possible_states)
        solver.state[self.target_state].append(0)
        return 1

class TimedEndGrowth(EndGrowth):
    def __call__(self, solver: GillespieSolver) -> None:
        super().__call__(solver)
        solver.creation_times[self.target_state].append(solver.t)
        return 1

class StartShrinkage(BaseReaction):
    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.target_state: int = None

    def __call__(self, solver: GillespieSolver) -> None:
        if not len(solver.state):
            return 0

        possible_states = [state_ind for state_ind in range(len(solver.state)) if len(solver.state[state_ind]) > 1 and solver.state[state_ind][0] == 1]
        if not len(possible_states):
            print("No states found in StartShrinkage")
            return 0
        
        self.target_state = solver.rng.choice(possible_states)
        solver.state[self.target_state].pop(0)
        return 1

class TimedStartShrinkage(StartShrinkage):
    def __call__(self, solver: GillespieSolver) -> None:
        super().__call__(solver)
        solver.survival_times.append(solver.t - solver.creation_times[self.target_state].pop(0))
        return 1

class Hydrolysis(BaseReaction):
    def __call__(self, solver: GillespieSolver) -> None:
        if not len(solver.state):
            return 0

        possible_indices = [
            (state_ind, bead_ind) 
            for state_ind in range(len(solver.state)) 
            for bead_ind in range(len(solver.state[state_ind])) if len(solver.state[state_ind]) > 1 and solver.state[state_ind][bead_ind] == 0
        ]

        if not len(possible_indices):
            return 0

        target_indices = solver.rng.choice(len(possible_indices))
        solver.state[possible_indices[target_indices][0]][possible_indices[target_indices][1]] = 1
        return 1

class EndCapping(BaseReaction):
    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.target_state: int = None

    def __call__(self, solver: GillespieSolver) -> None:
        if not len(solver.state):
            return 0

        possible_states = [state_ind for state_ind in range(len(solver.state)) if solver.state[state_ind][-1] != 2]
        if not len(possible_states):
            return 0

        self.target_state = solver.rng.choice(possible_states)
        solver.state[self.target_state].append(2)
        return 1
    
class TimedEndCapping(EndCapping):
    def __call__(self, solver: GillespieSolver) -> None:
        super().__call__(solver)
        solver.creation_times[self.target_state].append(solver.t)
        return 1