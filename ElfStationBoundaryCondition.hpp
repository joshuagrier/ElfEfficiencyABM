#ifndef ELF_STATION_BOUNDARY_CONDITION_HPP_
#define ELF_STATION_BOUNDARY_CONDITION_HPP_
#include "AbstractCellPopulationBoundaryCondition.hpp"
#include "NodeBasedCellPopulation.hpp"
#include "ElfWorkshopConfig.hpp"
#include <map>

class ElfStationBoundaryCondition : public AbstractCellPopulationBoundaryCondition<2>
{
    ElfWorkshopConfig mConfig;
public:
    ElfStationBoundaryCondition(AbstractCellPopulation<2>* pPopulation,const ElfWorkshopConfig& config)
        : AbstractCellPopulationBoundaryCondition<2>(pPopulation),mConfig(config) {}
    void ImposeBoundaryCondition(const std::map<Node<2>*,c_vector<double,2>>& rOldLocations) override
    {
        auto* pop=static_cast<NodeBasedCellPopulation<2>*>(this->mpCellPopulation);
        for(auto it=pop->Begin();it!=pop->End();++it)
        {
            auto* node=pop->GetNode(pop->GetLocationIndexUsingCell(*it));
            for(const auto& station:mConfig.stations)
                station.Exclude(node->rGetModifiableLocation(),node->GetRadius());
        }
    }
    bool VerifyBoundaryCondition() override
    {
        auto* pop=static_cast<NodeBasedCellPopulation<2>*>(this->mpCellPopulation);
        for(auto it=pop->Begin();it!=pop->End();++it)
        {
            auto* node=pop->GetNode(pop->GetLocationIndexUsingCell(*it));
            for(const auto& station:mConfig.stations)
                if(station.Distance(node->rGetLocation())+1e-9<node->GetRadius()) return false;
        }
        return true;
    }
    void OutputCellPopulationBoundaryConditionParameters(out_stream& rParamsFile) override
    { AbstractCellPopulationBoundaryCondition<2>::OutputCellPopulationBoundaryConditionParameters(rParamsFile); }
};
#endif