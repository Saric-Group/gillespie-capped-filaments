# pragma once

# include <vector>
# include <random>
# include <memory>

# include "gillespie_states.h"
# include "reactions.h"

// solver class object
template <class STATE>
class GillespieSolver
{
protected:
    std::vector<float> rates;
    std::vector<std::unique_ptr<BaseReaction>> reactions;

    std::uniform_real_distribution<float> *uniform_dist;
    std::mt19937 * generator;

    // step variables
    float step_rate {0};
    float dt {0};
    int reaction_index {0};
    float rate_sum {0};
    float r2 {0};
    float react_random_number {0};

    float time {0};
public:
    GillespieSolver(){};
    ~GillespieSolver();
    // having gillespie_state as a pointer to avoid propagating it to child classes where it could be of different class
    // it should now be passed to all functions by reference https://stackoverflow.com/questions/30905487/how-can-i-pass-stdunique-ptr-into-a-function
    std::unique_ptr<STATE> gillespie_state;
    void initialize_rng(){
        std::random_device rd; this->generator = new std::mt19937(rd());
        this->uniform_dist = new std::uniform_real_distribution<float>(0, 1);
    };
    void initialize_rng(int seed){
        this->generator = new std::mt19937(seed);
        this->uniform_dist = new std::uniform_real_distribution<float>(0, 1);
    };
    void add_reaction(std::unique_ptr<BaseReaction>);
    // GillespieState& state(){return (GillespieState&)*gillespie_state;};
    int step();
    int run(float t_max);
};