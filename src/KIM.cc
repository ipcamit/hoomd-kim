#include "KIM.h"

#include <KIM_ComputeArgumentName.hpp>
#include <KIM_ComputeCallbackName.hpp>
#include <KIM_EnergyUnit.hpp>
#include <KIM_LengthUnit.hpp>
#include <KIM_Numbering.hpp>
#include <KIM_SpeciesName.hpp>
#include <KIM_SupportStatus.hpp>

#include <sstream>
#include <stdexcept>
#include <iostream>

namespace hoomd::kim_force {

    Kim::Kim(const std::string& model_name,
             const KIM::Numbering numbering,
             const KIM::LengthUnit length_unit,
             const KIM::EnergyUnit energy_unit,
             const KIM::ChargeUnit charge_unit,
             const KIM::TemperatureUnit temperature_unit,
             const KIM::TimeUnit time_unit)
    {
        int units_accepted = 0;
        auto err = KIM::Model::Create(numbering,
                                      length_unit,
                                      energy_unit,
                                      charge_unit,
                                      temperature_unit,
                                      time_unit,
                                      model_name,
                                      &units_accepted,
                                      &m_model);

        if (err){
            throw std::runtime_error("Model creation failed, please check kim.log");
        }

        if (!units_accepted)
        {
            throw std::runtime_error("KIM model did not accept the requested unit system.");
        }

        m_model->GetInfluenceDistance(&m_influence_distance);

        const double* cutoffs = nullptr;
        const int* ghost_flags = nullptr;
        int number_of_neighbor_lists = 0;
        m_model->GetNeighborListPointers(&number_of_neighbor_lists, &cutoffs, &ghost_flags);

        if (number_of_neighbor_lists <= 0)
        {
            throw std::runtime_error("KIM model reported zero neighbor lists.");
        }

        m_neighbor_cutoffs.assign(cutoffs, cutoffs + number_of_neighbor_lists);

        err = m_model->ComputeArgumentsCreate(&m_compute_arguments);

        if (err) throw std::runtime_error("Could not create ComputeArguments, check kim.log");

        KIM::SupportStatus status;
        err = m_compute_arguments->GetArgumentSupportStatus(KIM::COMPUTE_ARGUMENT_NAME::partialForces, &status);
        if (err) throw std::runtime_error("Could get ComputeArguments, check kim.log");
        m_supports_forces = (status != KIM::SUPPORT_STATUS::notSupported);
        if (!m_supports_forces)
        {
            throw std::runtime_error("KIM model does not provide forces.");
        }

        m_compute_arguments->GetArgumentSupportStatus(KIM::COMPUTE_ARGUMENT_NAME::partialEnergy, &status);
        m_supports_energy = (status != KIM::SUPPORT_STATUS::notSupported);
    }

    Kim::~Kim()
    {
        if (m_model && m_compute_arguments)
        {
            auto err = m_model->ComputeArgumentsDestroy(&m_compute_arguments);
            if (err) std::cerr << "Could not destroy CA";
            m_compute_arguments = nullptr;
        }

        if (m_model)
        {
            KIM::Model::Destroy(&m_model);
            m_model = nullptr;
        }
    }

    void Kim::setNeighborListCallback(KIM::GetNeighborListFunction* func, void* data)
    {
        auto err = m_compute_arguments->SetCallbackPointer(KIM::COMPUTE_CALLBACK_NAME::GetNeighborList,
                                                           KIM::LANGUAGE_NAME::cpp,
                                                           reinterpret_cast<KIM::Function*>(func),
                                                           data);
        if (err) throw std::runtime_error("Could not set Cutoff");
    }

    void Kim::setComputeArguments(int * const numberOfParticles,
                                  int * const particleSpeciesCodes,
                                  int * const particleContributing,
                                  double * const coordinates,
                                  double * const partialForces,
                                  double * const partialEnergy) const {
        for (int i = 0; i < *numberOfParticles;i++) {
            for (int j=0; j < 3; j++) {
                std::cout << coordinates[i * 3 + j] << " ";
            }
            std::cout << "\n";
        }
        auto err = m_compute_arguments->SetArgumentPointer(KIM::COMPUTE_ARGUMENT_NAME::numberOfParticles, numberOfParticles)
                   || m_compute_arguments->SetArgumentPointer(KIM::COMPUTE_ARGUMENT_NAME::particleSpeciesCodes, particleSpeciesCodes)
                   || m_compute_arguments->SetArgumentPointer(KIM::COMPUTE_ARGUMENT_NAME::particleContributing, particleContributing)
                   || m_compute_arguments->SetArgumentPointer(KIM::COMPUTE_ARGUMENT_NAME::coordinates, coordinates)
                   || m_compute_arguments->SetArgumentPointer(KIM::COMPUTE_ARGUMENT_NAME::partialForces, partialForces)
                   || m_compute_arguments->SetArgumentPointer(KIM::COMPUTE_ARGUMENT_NAME::partialEnergy, partialEnergy);
        if (err) throw std::runtime_error("Could not set argument pointers, please check kim.log");
    }

    int Kim::getSpeciesCode(const std::string& type_name) const
    {
        KIM::SpeciesName species_name(type_name);
        int supported = 0;
        int species_code = 0;
        auto err = m_model->GetSpeciesSupportAndCode(species_name, &supported, &species_code);
        if(err) throw std::runtime_error("Could not get species codes");
        if (!supported)
        {
            std::ostringstream oss;
            oss << "KIM model does not support species \"" << type_name << "\"";
            throw std::runtime_error(oss.str());
        }
        return species_code;
    }

    void Kim::compute()
    {
        auto err = m_model->Compute(m_compute_arguments);
        if (err) throw std::runtime_error("Compute");
    }

}
