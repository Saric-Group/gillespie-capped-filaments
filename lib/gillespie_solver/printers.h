# pragma once

# include <fstream>
# include <cstdio>
# include <memory>
# include <string>
# include <stdexcept>

// Forward declaration of GillespieSolver
// This is necessary to circumvent circular dependencies
class GillespieSolver;

# include "gillespie_solver.h"
# include "output_format.h"

// Selects which printer the solver uses, set by "print_mode" in the input json
enum class PrintMode {
    Standard,   // "standard": binary state files only
    Visualise   // "visualise": standard files + text dump of every filament
};

/// Writes the per-step and per-frame output files (docs/interface.md). The state classes write the lifetime and
/// FRAP files themselves (gillespie_states.h).
class BasePrinter {
public:
    /// Called by GillespieSolver::run after every step.
    virtual void print(GillespieSolver* gillespie_solver) = 0;
    virtual ~BasePrinter(){};
    /// Flush and close all files; called once at the end of run() (not left to the destructor).
    virtual void finish() = 0;
};

/// "standard" or "visualise"; throws std::invalid_argument otherwise.
PrintMode parse_print_mode(const std::string& name);
/// The printer for a print mode.
std::unique_ptr<BasePrinter> make_printer(PrintMode mode, double print_interval);

/// Every step: dt to gillespie_timesteps.bin and the reaction id to gillespie_process.bin.
/// Every frame (the first step at least print_interval after the previous frame): the time to
/// gillespie_interval_times.bin and the frames of gillespie_lengths.bin, gillespie_cappers.bin and
/// gillespie_sequestrated.bin. While writing a frame it recounts capped and sequestered filaments and prints a
/// warning if they disagree with the state's counters, a cheap consistency check of the state.
class PrintGillespieState : public BasePrinter {
protected:
    double print_interval;
    double last_print{0};
private:
    std::ofstream times_file;
    std::ofstream interval_times_file;
    std::ofstream lengths_file;
    std::ofstream process_file;
    std::ofstream cappers_file;
    std::ofstream sequestrated_file;
public:
    PrintGillespieState(double print_interval=0.0);
    void print(GillespieSolver* gillespie_solver) override;
    void finish() override;
};

/// The standard output plus visualisation.txt: per frame "TIME: <t>" and one line of monomer types per filament.
class VisualisationPrinter : public PrintGillespieState {
private:
    std::ofstream visualisation_file;

public:
    VisualisationPrinter(double print_interval=0.0) : PrintGillespieState(print_interval) {
        this->visualisation_file.open("visualisation.txt");
    };
    void print(GillespieSolver* gillespie_solver) override;
    void finish() override;
};