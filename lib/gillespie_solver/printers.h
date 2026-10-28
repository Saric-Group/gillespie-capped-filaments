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

// Selects which printer the solver uses, set by "print_mode" in the input json
enum class PrintMode {
    Standard,   // "standard": binary state files only
    Visualise   // "visualise": standard files + text dump of every filament
};

class BasePrinter {
public:
    virtual void print(GillespieSolver* gillespie_solver) = 0;
    virtual ~BasePrinter(){};
    virtual void finish() = 0;
};

PrintMode parse_print_mode(const std::string& name);
std::unique_ptr<BasePrinter> make_printer(PrintMode mode, float print_interval);

class PrintGillespieState : public BasePrinter {
protected:
    float print_interval;
    long double last_print{0};
private:
    long unsigned int length_buffer{0};
    float dt_buffer{0};
    long unsigned int p_index_buffer{0};
    std::ofstream times_file;
    std::ofstream interval_times_file;
    std::ofstream lengths_file;
    std::ofstream process_file;
    std::ofstream cappers_file;
    std::ofstream sequestrated_file;
public:
    PrintGillespieState(float print_interval=0.F);
    void print(GillespieSolver* gillespie_solver) override;
    void finish() override;
};

class VisualisationPrinter : public PrintGillespieState {
private:
    std::ofstream visualisation_file;

public:
    VisualisationPrinter(float print_interval=0.F) : PrintGillespieState(print_interval) {
        this->visualisation_file.open("visualisation.txt");
    };
    void print(GillespieSolver* gillespie_solver) override;
    void finish() override;
};