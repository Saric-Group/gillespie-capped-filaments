# pragma once

# include <vector>
# include <set>

struct VPolymer
{   
public:
    // TODO: could be interesting to instead collect the state vector as sets or something
    unsigned int n_gtp {0};
    unsigned int n_gdp {0};
    std::vector<int> monomers;
    VPolymer(/* args */){};
    ~VPolymer(){};
    unsigned int size(){return this->monomers.size();};
    int operator[](int index){return this->monomers[index];};

};

class BaseVState
{
public:
    unsigned int n_gtp {0}; // TODO: maybe also save n_denucleable (len 1)
    unsigned int n_gdp {0};
    unsigned int n_cappers {0};

    unsigned int monomer_reservoir{0};
    unsigned int capper_reservoir{0};
    unsigned int gtp_reservoir{0};
    unsigned int dehydrolysed_gtp {0}; // TODO: is this necessary?
    std::vector<VPolymer> polymers;

    virtual ~BaseVState() = default;
    virtual void grow_end(unsigned int p_index) = 0;
    virtual void shrink_start(unsigned int p_index) = 0;
};

class GillespieState : public BaseVState
{
public:
    GillespieState(unsigned int monomer_reservoir=0, unsigned int capper_reservoir=0, unsigned int gtp_reservoir=0)
    {
        this->monomer_reservoir = monomer_reservoir;
        this->capper_reservoir = capper_reservoir;
        this->gtp_reservoir = gtp_reservoir;
    };

    void grow_end(unsigned int p_index) override {
        this->polymers[p_index].monomers.push_back(0);
        this->n_gtp++;
        this->polymers[p_index].n_gtp++;
    }

    void shrink_start(unsigned int p_index) override {
        this->polymers[p_index].monomers.erase(
            this->polymers[p_index].monomers.begin()
        );
        this->n_gdp--;
        this->polymers[p_index].n_gdp--;
    }
    // TODO: implement the other reactions here as well
};

class TimedGillespieState : public GillespieState
{   
public:
    std::vector<std::vector<float>> lifetimes;
    void grow_end(unsigned int p_index) override {
        GillespieState::grow_end(p_index);
        this->lifetimes[p_index].push_back(0.F);
    }

    void shrink_start(unsigned int p_index) override {
        GillespieState::shrink_start(p_index);
        this->lifetimes[p_index].erase(
            this->lifetimes[p_index].begin()
        );
    }
};