#pragma once

#include <KIM_SimulatorHeaders.hpp>

#include <string>
#include <vector>


namespace hoomd::kim_force
    {

//! Thin C++ wrapper around the KIM-API model and compute arguments
class Kim
    {
    public:
    Kim(const std::string& model_name,
        KIM::Numbering numbering,
        KIM::LengthUnit length_unit,
        KIM::EnergyUnit energy_unit,
        KIM::ChargeUnit charge_unit,
        KIM::TemperatureUnit temperature_unit,
        KIM::TimeUnit time_unit);

    ~Kim();

    [[nodiscard]] double getInfluenceDistance() const
        {
        return m_influence_distance;
        }

    [[nodiscard]] const std::vector<double>& getCutoffs() const
        {
        return m_neighbor_cutoffs;
        }

    [[nodiscard]] bool supportsEnergy() const
        {
        return m_supports_energy;
        }

    [[nodiscard]] bool supportsForces() const
        {
        return m_supports_forces;
        }

    void setNeighborListCallback(KIM::GetNeighborListFunction* func, void *data);
    void setComputeArguments(
            int * numberOfParticles,
            int * particleSpeciesCodes,
            int * particleContributing,
            double * coordinates,
            double * partialForces,
            double * partialEnergy
            ) const;

    [[nodiscard]] int getSpeciesCode(const std::string& type_name) const;

    void compute();

    private:
    KIM::Model* m_model = nullptr;
    KIM::ComputeArguments* m_compute_arguments = nullptr;

    double m_influence_distance = 0.0;
    std::vector<double> m_neighbor_cutoffs;

    bool m_supports_energy = false;
    bool m_supports_forces = false;
    };

    } // namespace hoomd::kim_force

