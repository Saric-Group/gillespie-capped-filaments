# pragma once

# include <fstream>

// Forward declaration of GillespieSolver
// This is necessary to circumvent circular dependencies
class GillespieSolver;

# include "gillespie_solver.h"

class BasePrinter {
public:
    virtual void print(GillespieSolver* gillespie_solver) = 0;
    virtual ~BasePrinter(){};
    virtual void finish() = 0;
};

class PrintGillespieState : public BasePrinter {
private:
    float print_interval;
    long double last_print{0};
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
    ~PrintGillespieState() override;
    void print(GillespieSolver* gillespie_solver) override;
    void finish() override;
};