#ifndef ELF_WORKSHOP_MODIFIER_HPP_
#define ELF_WORKSHOP_MODIFIER_HPP_

#include "ElfWorkshopConfig.hpp"
#include "AbstractCellBasedSimulationModifier.hpp"
#include "AbstractCellProperty.hpp"
#include "CellData.hpp"
#include "SimulationTime.hpp"
#include "OutputFileHandler.hpp"
#include <boost/shared_ptr.hpp>
#include <vector>
#include <string>

class ElfWorkshopModifier : public AbstractCellBasedSimulationModifier<2>
{
    ElfWorkshopConfig mConfig;
    std::vector<boost::shared_ptr<AbstractCellProperty>> mProperties;
    unsigned mPresents=0;
    out_stream mpCounts;
public:
    ElfWorkshopModifier(const ElfWorkshopConfig& config,
        const std::vector<boost::shared_ptr<AbstractCellProperty>>& properties)
        : mConfig(config), mProperties(properties) {}

    unsigned GetPresentCount() const { return mPresents; }

    void SetupSolve(AbstractCellPopulation<2>& rPop, std::string outputDirectory) override
    {
        OutputFileHandler handler(outputDirectory,false);
        mpCounts=handler.OpenOutputFile("present_counts.csv");
        *mpCounts << "time,cumulative_count\n0,0\n";
    }

    void UpdateAtEndOfTimeStep(AbstractCellPopulation<2>& rPop) override
    {
        const double dt=SimulationTime::Instance()->GetTimeStep();
        std::array<unsigned,4> occupied={{0,0,0,0}};
        // First release workers pushed outside their station.
        for (auto it=rPop.Begin(); it!=rPop.End(); ++it)
        {
            auto data=it->GetCellData();
            unsigned s=static_cast<unsigned>(data->GetItem("stage"));
            double d=mConfig.stations[s].Distance(rPop.GetLocationOfCellCentre(*it));
            double contact=data->GetItem("radius")+mConfig.contactTolerance;
            if (d>contact)
            {
                data->SetItem("working",0.0);
                data->SetItem("work_elapsed",0.0);
            }
            if (data->GetItem("working")>0.5) ++occupied[s];
        }
        // Advance existing workers, or admit waiting elves if a slot is free.
        for (auto it=rPop.Begin(); it!=rPop.End(); ++it)
        {
            CellPtr cell=*it;
            auto data=cell->GetCellData();
            unsigned s=static_cast<unsigned>(data->GetItem("stage"));
            double d=mConfig.stations[s].Distance(rPop.GetLocationOfCellCentre(cell));
            double contact=data->GetItem("radius")+mConfig.contactTolerance;
            if (data->GetItem("working")<0.5)
            {
                if (d<=contact && occupied[s]<mConfig.capacity)
                {
                    ++occupied[s];
                    data->SetItem("working",1.0);
                    data->SetItem("work_elapsed",0.0);
                }
                continue;
            }
            double elapsed=data->GetItem("work_elapsed")+dt;
            data->SetItem("work_elapsed",elapsed);
            if (elapsed+1e-10<mConfig.workTimes[s]) continue;
            --occupied[s];
            unsigned next=(s+1)%4;
            cell->rGetCellPropertyCollection().RemoveProperty(mProperties[s]);
            cell->AddCellProperty(mProperties[next]);
            data->SetItem("stage",next);
            data->SetItem("working",0.0);
            data->SetItem("work_elapsed",0.0);
            if (s==3)
            {
                ++mPresents;
                data->SetItem("presents",data->GetItem("presents")+1.0);
            }
        }
    }

    void UpdateAtEndOfOutputTimeStep(AbstractCellPopulation<2>& rPop) override
    {
        *mpCounts << SimulationTime::Instance()->GetTime() << ',' << mPresents << '\n';
        mpCounts->flush();
    }
    void OutputSimulationModifierParameters(out_stream& rParamsFile) override
    { AbstractCellBasedSimulationModifier<2>::OutputSimulationModifierParameters(rParamsFile); }
};

#endif
