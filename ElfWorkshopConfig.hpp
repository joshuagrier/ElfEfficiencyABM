#ifndef ELF_WORKSHOP_CONFIG_HPP_
#define ELF_WORKSHOP_CONFIG_HPP_
#include "UblasVectorInclude.hpp"
#include <array>
#include <algorithm>
#include <cmath>

struct ElfStation
{
    double xmin, xmax, ymin, ymax;
    c_vector<double,2> ClosestPoint(const c_vector<double,2>& x) const
    {
        c_vector<double,2> q;
        q[0]=std::max(xmin,std::min(xmax,x[0]));
        q[1]=std::max(ymin,std::min(ymax,x[1]));
        return q;
    }
    double Distance(const c_vector<double,2>& x) const
    { return norm_2(x-ClosestPoint(x)); }
    // Project a disc out of the rectangle, including rounded corners.
    void Exclude(c_vector<double,2>& x,double radius) const
    {
        c_vector<double,2> q=ClosestPoint(x);
        c_vector<double,2> delta=x-q;
        double d=norm_2(delta);
        if (d>=radius) return;
        if (d>1e-12) { x=q+radius*delta/d; return; }
        std::array<double,4> gaps={{x[0]-xmin,xmax-x[0],x[1]-ymin,ymax-x[1]}};
        unsigned side=std::min_element(gaps.begin(),gaps.end())-gaps.begin();
        if(side==0) x[0]=xmin-radius;
        if(side==1) x[0]=xmax+radius;
        if(side==2) x[1]=ymin-radius;
        if(side==3) x[1]=ymax+radius;
    }
};
struct ElfWorkshopConfig
{
    std::array<ElfStation,4> stations;
    std::array<double,4> workTimes;
    double contactTolerance=0.05;
    double drive=2.0;
    double stiffness=20.0;
    unsigned capacity=3;
    ElfWorkshopConfig(): stations{{{2,8,23,27},{22,28,23,27},{22,28,3,7},{2,8,3,7}}}, workTimes{{1,5,3,1}} {}
};
#endif
