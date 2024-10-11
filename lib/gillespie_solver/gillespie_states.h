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
    unsigned int n_gtp {0}; // TODO: maybe also save n_denucleable (len 1)
    unsigned int n_gdp {0};
    unsigned int n_cappers {0};
    std::vector<VPolymer> polymers; 
    virtual ~GillespieState() = default;

    unsigned int monomer_reservoir{0};
    unsigned int capper_reservoir{0};
    unsigned int gtp_reservoir{0};
    unsigned int dehydrolysed_gtp {0}; // TODO: is this necessary
    GillespieState(unsigned int monomer_reservoir=0, unsigned int capper_reservoir=0, unsigned int gtp_reservoir=0)
    {
        this->monomer_reservoir = monomer_reservoir;
        this->capper_reservoir = capper_reservoir;
        this->gtp_reservoir = gtp_reservoir;
    };
};