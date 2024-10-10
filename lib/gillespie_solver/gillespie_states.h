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

struct GillespieState
{
public:
    unsigned int n_gtp {0};
    unsigned int n_gdp {0};
    unsigned int n_cappers {0};
    std::vector<VPolymer> polymers; 
    GillespieState(/* args */){};
    ~GillespieState(){};
};

struct ReservoirState : public GillespieState
{
public:
    unsigned int monomer_reservoir;
    unsigned int capper_reservoir;
    unsigned int gtp_reservoir;
    float gtp_recovery_rate;
    unsigned int dehydrolysed_gtp {0}; // TODO: is this necessary
    ReservoirState(unsigned int monomer_reservoir, unsigned int capper_reservoir, unsigned int gtp_reservoir, float gtp_recovery_rate=0.F)
    {
        this->monomer_reservoir = monomer_reservoir;
        this->capper_reservoir = capper_reservoir;
        this->gtp_reservoir = gtp_reservoir;
        this->gtp_recovery_rate = gtp_recovery_rate;
    };
    ~ReservoirState(){};
};