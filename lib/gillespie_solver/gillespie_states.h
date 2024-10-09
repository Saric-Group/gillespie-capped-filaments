# pragma once

# include <vector>
# include <set>

struct VPolymer
{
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
private:
    /* data */
public:
    unsigned int n_gtp {0};
    unsigned int n_gdp {0};
    unsigned int n_cappers {0};
    std::vector<VPolymer> polymers; 
    GillespieState(/* args */){};
    ~GillespieState(){};
};