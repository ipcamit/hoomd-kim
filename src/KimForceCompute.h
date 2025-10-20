#pragma once

#include "KIM.h"

#include <hoomd/ForceCompute.h>
#include <hoomd/md/NeighborList.h>

#include <memory>
#include <string>
#include <vector>


namespace hoomd::kim_force
    {

class KimForceCompute : public ForceCompute
    {
    public:
    KimForceCompute(std::shared_ptr<SystemDefinition> sysdef,
                    const std::shared_ptr<ParticleGroup>& group,
                    std::shared_ptr<md::NeighborList> nlist,
                    const std::string& model_name,
                    const std::string& numbering,
                    const std::string& length_unit,
                    const std::string& energy_unit,
                    const std::string& charge_unit,
                    const std::string& temperature_unit,
                    const std::string& time_unit);

    ~KimForceCompute();

    std::shared_ptr<md::NeighborList> getNeighborList() const
        {
        return m_nlist;
        }

    Scalar getInfluenceDistance() const
        {
        return static_cast<Scalar>(m_influence_distance);
        }

    Scalar getMaximumCutoff() const;

    protected:
    void computeForces(uint64_t timestep) override;

    private:
    struct NeighborContext
        {
        KimForceCompute* parent = nullptr;
        };

    static int neighborCallback(void* data_object,
                                int number_of_neighbor_lists,
                                double const* cutoffs,
                                int neighbor_list_index,
                                int particle_index,
                                int* number_of_neighbors,
                                int const** neighbors);

    int provideNeighbors(int neighbor_list_index,
                         int particle_index,
                         int* number_of_neighbors,
                         int const** neighbors,
                         double cutoff);

    void prepareSpeciesMap();

    std::shared_ptr<md::NeighborList> m_nlist;
    std::unique_ptr<Kim> m_kim;

    double m_influence_distance = 0.0;
    std::vector<double> m_neighbor_cutoffs;

    bool m_supports_energy = false;
    bool m_supports_forces = false;

    std::vector<int> m_species_codes;
    std::vector<int> m_particle_species;
    std::vector<int> m_particle_contributing;
    std::vector<double> m_coordinates;
    std::vector<double> m_force_buffer;
    double m_partial_energy = 0.0;
    int m_number_of_particles = 0;

    std::vector<std::vector<int>> m_neighbor_lists;

    NeighborContext m_neighbor_context;
    std::string m_model_name;
    };

    } // namespace hoomd::kim_force

