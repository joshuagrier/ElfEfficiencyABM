#ifndef TEST_ELF_WORKSHOP_HPP_
#define TEST_ELF_WORKSHOP_HPP_

#include <cxxtest/TestSuite.h>
#include "AbstractCellBasedTestSuite.hpp"
#include "AbstractCellBasedSimulationModifier.hpp"
#include "AbstractForce.hpp"
#include "NodesOnlyMesh.hpp"
#include "NodeBasedCellPopulation.hpp"
#include "OffLatticeSimulation.hpp"
#include "NoCellCycleModel.hpp"
#include "WildTypeCellMutationState.hpp"
#include "DifferentiatedCellProliferativeType.hpp"
#include "CellPropertyGenerator.hpp"
#include "CellColourWriter.hpp"
#include "CellRadiusWriter.hpp"
#include "CellPropertyRegistry.hpp"
#include "PlaneBoundaryCondition.hpp"
#include "OutputFileHandler.hpp"
#include "RandomNumberGenerator.hpp"
#include "SimulationTime.hpp"
#include "SmartPointers.hpp"
#include "CellData.hpp"
#include "FakePetscSetup.hpp"
#include <array>
#include <vector>
#include <string>
#include <cmath>
#include <algorithm>
#include <cstdlib>
#include <limits>
#include <stdexcept>

#include "ElfWorkshopModifier.hpp"
#include "ElfStationBoundaryCondition.hpp"

// Repulsion only: elves should not adhere to one another.
class ElfMigrationForce : public AbstractForce<2>
{
    ElfWorkshopConfig mConfig;
public:
    explicit ElfMigrationForce(const ElfWorkshopConfig& config) : mConfig(config) {}
    void AddForceContribution(AbstractCellPopulation<2>& rPop) override
    {
        auto& pop = static_cast<NodeBasedCellPopulation<2>&>(rPop);
        for (auto it=pop.Begin(); it!=pop.End(); ++it)
        {
            auto data=it->GetCellData();
            unsigned index=pop.GetLocationIndexUsingCell(*it);
            Node<2>* node=pop.GetNode(index);
            unsigned stage=static_cast<unsigned>(data->GetItem("stage"));
            c_vector<double,2> delta=mConfig.stations[stage].ClosestPoint(node->rGetLocation())-node->rGetLocation();
            double d=norm_2(delta);
            // Drive towards the closest point on the target station.
            if (d>1e-12)
            {
                c_vector<double,2> force=mConfig.drive*delta/d;
                node->AddAppliedForceContribution(force);
            }
            // Mesh neighbour search, with each pair processed only once.
            for (unsigned j : pop.GetNeighbouringNodeIndices(index))
            {
                if (j<=index) continue;
                Node<2>* other=pop.GetNode(j);
                c_vector<double,2> separation=node->rGetLocation()-other->rGetLocation();
                double distance=norm_2(separation);
                double rest=node->GetRadius()+other->GetRadius();
                if (distance<rest)
                {
                    c_vector<double,2> direction;
                    if (distance>1e-12) direction=separation/distance;
                    else { direction[0]=1.0; direction[1]=0.0; }
                    c_vector<double,2> force=mConfig.stiffness*(rest-distance)*direction;
                    node->AddAppliedForceContribution(force);
                    c_vector<double,2> opposite=-force;
                    other->AddAppliedForceContribution(opposite);
                }
            }
        }
    }
    void OutputForceParameters(out_stream& rParamsFile) override
    { AbstractForce<2>::OutputForceParameters(rParamsFile); }
};

class TestElfWorkshop : public AbstractCellBasedTestSuite
{
private:
    static unsigned ReadUnsignedEnv(const char* name, unsigned fallback)
    {
        const char* value=std::getenv(name);
        if (!value) return fallback;
        std::string text(value);
        if (text.empty() || text.find_first_not_of("0123456789")!=std::string::npos)
            throw std::runtime_error(std::string("Invalid environment variable: ")+name);
        unsigned long n=std::stoul(text);
        if (n>std::numeric_limits<unsigned>::max())
            throw std::runtime_error("Parameter out of range");
        return static_cast<unsigned>(n);
    }
public:
    void TestCircularWorkshop()
    {
        const unsigned num_elves=ReadUnsignedEnv("ELF_COUNT",20);
        const unsigned seed=ReadUnsignedEnv("ELF_SEED",42);
        const bool criss_cross=ReadUnsignedEnv("ELF_CROSSED",0)!=0;
        RandomNumberGenerator::Instance()->Reseed(seed);
        ElfWorkshopConfig config;
        if (criss_cross) std::swap(config.stations[1],config.stations[2]);
        std::vector<std::string> names={"Collecting","Building","Wrapping","Delivering"};
        CellPropertyGenerator generator(names);
        auto dyn_props=generator.GetProperties();
        std::vector<boost::shared_ptr<AbstractCellProperty>> properties;
        for (const auto& name:names) properties.push_back(dyn_props.at(name));
        auto mutation=CellPropertyRegistry::Instance()->Get<WildTypeCellMutationState>();
        auto differentiated=CellPropertyRegistry::Instance()->Get<DifferentiatedCellProliferativeType>();
        std::vector<Node<2>*> nodes;
        std::vector<CellPtr> cells;
        // Non-overlapping initial grid, centred in the workshop.
        std::vector<c_vector<double,2>> initial;
        for (double y=1.0;y<=29.0;y+=1.1)
            for (double x=1.0;x<=29.0;x+=1.1)
            {
                c_vector<double,2> pos; pos[0]=x; pos[1]=y;
                bool free=true;
                for (const auto& station:config.stations)
                    if (station.Distance(pos)<0.55) free=false;
                if (free) initial.push_back(pos);
            }
        // Shuffle with Chaste RNG to distribute elves across the workshop.
        for (unsigned i=initial.size();i>1;--i)
            std::swap(initial[i-1],initial[RandomNumberGenerator::Instance()->randMod(i)]);
        TS_ASSERT_LESS_THAN_EQUALS(num_elves,initial.size());
        if (num_elves>initial.size()) return;
        for (unsigned i=0;i<num_elves;++i)
        {
            c_vector<double,2> pos=initial[i];
            nodes.push_back(new Node<2>(i,pos));
            CellPropertyCollection collection;
            collection.AddProperty(properties[0]);
            CellPtr cell(new Cell(mutation,new NoCellCycleModel(),nullptr,false,collection));
            cell->SetCellProliferativeType(differentiated);
            cell->GetCellData()->SetItem("radius",0.5);
            cell->GetCellData()->SetItem("stage",0.0);
            cell->GetCellData()->SetItem("working",0.0);
            cell->GetCellData()->SetItem("work_elapsed",0.0);
            cell->GetCellData()->SetItem("presents",0.0);
            cells.push_back(cell);
        }
        NodesOnlyMesh<2> mesh;
        mesh.ConstructNodesWithoutMesh(nodes,1.5);
        for (auto node:nodes) delete node;
        for (unsigned i=0;i<num_elves;++i) mesh.GetNode(i)->SetRadius(0.5);
        NodeBasedCellPopulation<2> population(mesh,cells);
        population.AddCellWriter<CellColourWriter>();
        population.AddCellWriter<CellRadiusWriter>();
        OffLatticeSimulation<2> simulator(population);
        simulator.SetOutputDirectory(std::string("ElfWorkshopSweep/")+
            (criss_cross?"Crossed":"Circular")+"/N_"+
            std::to_string(num_elves)+"/seed_"+std::to_string(seed));
        simulator.SetDt(0.01);
        simulator.SetSamplingTimestepMultiple(50);
        simulator.SetEndTime(200.0);
        MAKE_PTR_ARGS(ElfMigrationForce,force,(config));
        simulator.AddForce(force);
        MAKE_PTR_ARGS(ElfWorkshopModifier,modifier,(config,properties));
        simulator.AddSimulationModifier(modifier);
        // Plane normals point outwards; keep elf centres inside [0.5,29.5]^2.
        for (unsigned axis=0;axis<2;++axis)
        {
            for (unsigned side=0;side<2;++side)
            {
                c_vector<double,2> point=zero_vector<double>(2);
                c_vector<double,2> normal=zero_vector<double>(2);
                point[axis]=side?29.5:0.5;
                normal[axis]=side?1.0:-1.0;
                MAKE_PTR_ARGS(PlaneBoundaryCondition<2>,wall,(&population,point,normal));
                simulator.AddCellPopulationBoundaryCondition(wall);
            }
        }
        MAKE_PTR_ARGS(ElfStationBoundaryCondition, stations, (&population,config));
        simulator.AddCellPopulationBoundaryCondition(stations);
        simulator.Solve();
        TS_ASSERT_EQUALS(population.GetNumRealCells(),num_elves);
        unsigned total=0;
        for (auto it=population.Begin();it!=population.End();++it)
            total+=static_cast<unsigned>(it->GetCellData()->GetItem("presents"));
        TS_ASSERT_EQUALS(total,modifier->GetPresentCount());
        // Zero presents is a valid outcome in a congested workshop.
    }
};
#endif
