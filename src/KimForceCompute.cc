#include "KimForceCompute.h"

#include <hoomd/ParticleData.h>

#include <algorithm>
#include <stdexcept>


namespace hoomd::kim_force
    {

KimForceCompute::KimForceCompute(std::shared_ptr<SystemDefinition> sysdef,
                                 const std::shared_ptr<ParticleGroup>& group,
                                 std::shared_ptr<md::NeighborList> nlist,
                                 const std::string& model_name,
                                 const std::string& numbering,
                                 const std::string& length_unit,
                                 const std::string& energy_unit,
                                 const std::string& charge_unit,
                                 const std::string& temperature_unit,
                                 const std::string& time_unit)
    : ForceCompute(sysdef),
      m_nlist(std::move(nlist)),
      m_neighbor_context(m_sysdef, m_nlist),
      m_model_name(model_name)
    {
    if (!m_nlist) throw std::invalid_argument("KimForceCompute requires a neighbor list.");

    if (!group || group->getNumMembersGlobal() != m_pdata->getNGlobal()) throw std::invalid_argument("KimForceCompute currently requires a group spanning the full system.");

    m_nlist->setStorageMode(md::NeighborList::storageMode::full);

    auto numbering_enum = KIM::Numbering(numbering);
    auto length_unit_enum = KIM::LengthUnit(length_unit);
    auto energy_unit_enum = KIM::EnergyUnit(energy_unit);
    auto charge_unit_enum = KIM::ChargeUnit(charge_unit);
    auto temperature_unit_enum = KIM::TemperatureUnit(temperature_unit);
    auto time_unit_enum = KIM::TimeUnit(time_unit);

    m_kim = std::make_unique<Kim>(model_name,
                                  numbering_enum,
                                  length_unit_enum,
                                  energy_unit_enum,
                                  charge_unit_enum,
                                  temperature_unit_enum,
                                  time_unit_enum);

    m_influence_distance = m_kim->getInfluenceDistance();
    m_neighbor_cutoffs = m_kim->getCutoffs();
    m_supports_energy = m_kim->supportsEnergy();
    m_supports_forces = m_kim->supportsForces();

    m_kim->setNeighborListCallback(&KimForceCompute::neighborCallback, &m_neighbor_context);

    prepareSpeciesMap();

    m_force.zeroFill();
    m_virial.zeroFill();

    unsigned int n_types = m_sysdef->getParticleData()->getNTypes();

    // set the cutoff manually here as we cant in the main window
    for (unsigned int i = 0; i < n_types; i++) {
        for (unsigned int j = 0; j < n_types; j++) {
            m_nlist->setRcut(i, j, m_influence_distance);
        }
    }
    }

KimForceCompute::~KimForceCompute() = default;

Scalar KimForceCompute::getMaximumCutoff() const
    {
    if (m_neighbor_cutoffs.empty())
        {
        return Scalar(0.0);
        }
    return static_cast<Scalar>(*std::max_element(m_neighbor_cutoffs.begin(), m_neighbor_cutoffs.end()));
    }

void KimForceCompute::prepareSpeciesMap()
    {
    const unsigned int n_types = m_pdata->getNTypes();
    m_species_codes.resize(n_types);
    for (unsigned int typ = 0; typ < n_types; ++typ)
        {
        const std::string type_name = m_pdata->getNameByType(typ);
        m_species_codes[typ] = m_kim->getSpeciesCode(type_name);
        }
    }

int KimForceCompute::neighborCallback(void* data_object,
                                      int number_of_neighbor_lists,
                                      double const* cutoffs,
                                      int neighbor_list_index,
                                      int particle_index,
                                      int* number_of_neighbors,
                                      int const** neighbors)
    {
    auto* context = static_cast<KimNeighborContext*>(data_object);
    if (!context)
        {
        return 1;
        }

    if (neighbor_list_index < 0 || neighbor_list_index >= number_of_neighbor_lists)
        {
        return 1;
        }

    const double cutoff = cutoffs ? cutoffs[neighbor_list_index] : 0.0;
    return context->provideNeighbors(neighbor_list_index,
                                     particle_index,
                                     number_of_neighbors,
                                     neighbors,
                                     cutoff);
    }

void KimForceCompute::computeForces(uint64_t timestep)
    {
    const unsigned int n_local = m_pdata->getN();
    const unsigned int n_ghost = m_pdata->getNGhosts();
    const unsigned int base_total = n_local + n_ghost;

    {
    ArrayHandle<Scalar4> h_pos(m_pdata->getPositions(), access_location::host, access_mode::read);
    m_particle_species.resize(base_total);
    for (unsigned int i = 0; i < base_total; ++i)
        {
        const Scalar4 pos = h_pos.data[i];
        const unsigned int type = __scalar_as_int(pos.w);
        if (type >= m_species_codes.size())
            {
            throw std::runtime_error("Encountered particle with invalid type index while preparing KIM input.");
            }
        m_particle_species[i] = m_species_codes[type];
        }
    }

    m_nlist->compute(timestep);
    m_neighbor_context.update();

    m_particle_index_map = m_neighbor_context.getIndexMap();
    m_particle_contributing = m_neighbor_context.getParticleContributing();
    m_coordinates = m_neighbor_context.getCoordinates();

    const size_t total_particles = m_particle_index_map.size();
    if (m_particle_species.size() < total_particles)
        {
        const auto previous_size = m_particle_species.size();
        m_particle_species.resize(total_particles);
        for (size_t idx = previous_size; idx < total_particles; ++idx)
            {
            const int mapped = m_particle_index_map[idx];
            if (mapped < 0 || static_cast<size_t>(mapped) >= previous_size)
                {
                throw std::runtime_error("Invalid mapping for padding atom species assignment.");
                }
            m_particle_species[idx] = m_particle_species[static_cast<size_t>(mapped)];
            }
        }
    else
        {
        for (size_t idx = base_total; idx < total_particles; ++idx)
            {
            m_particle_species[idx] = m_particle_species[static_cast<size_t>(m_particle_index_map[idx])];
            }
        }

    m_force_buffer.assign(static_cast<size_t>(3) * total_particles, 0.0);

    m_number_of_particles = static_cast<int>(total_particles);
    m_partial_energy = 0.0;

    double* partial_energy_ptr = m_supports_energy ? &m_partial_energy : nullptr;

    m_kim->setComputeArguments(&m_number_of_particles,
                               m_particle_species.data(),
                               m_particle_contributing.data(),
                               m_coordinates.data(),
                               m_force_buffer.data(),
                               partial_energy_ptr);

    m_kim->compute();

    for (size_t idx = base_total; idx < total_particles; ++idx)
        {
        const int mapped = m_particle_index_map[idx];
        if (mapped < 0 || static_cast<size_t>(mapped) >= base_total)
            {
            throw std::runtime_error("Invalid padding atom mapping encountered while accumulating forces.");
            }
        m_force_buffer[static_cast<size_t>(3) * mapped + 0]
            += m_force_buffer[static_cast<size_t>(3) * idx + 0];
        m_force_buffer[static_cast<size_t>(3) * mapped + 1]
            += m_force_buffer[static_cast<size_t>(3) * idx + 1];
        m_force_buffer[static_cast<size_t>(3) * mapped + 2]
            += m_force_buffer[static_cast<size_t>(3) * idx + 2];
        }

    m_force.zeroFill();
    m_virial.zeroFill();

    {
    ArrayHandle<Scalar4> h_force(m_force, access_location::host, access_mode::overwrite);
    for (unsigned int i = 0; i < n_local; ++i)
        {
        const Scalar fx = static_cast<Scalar>(m_force_buffer[3 * i + 0]);
        const Scalar fy = static_cast<Scalar>(m_force_buffer[3 * i + 1]);
        const Scalar fz = static_cast<Scalar>(m_force_buffer[3 * i + 2]);
        h_force.data[i] = make_scalar4(fx, fy, fz, 0.0);
        }
    }

    m_external_energy = m_supports_energy ? static_cast<Scalar>(m_partial_energy) : Scalar(0.0);
    }

    } // namespace hoomd::kim_force
