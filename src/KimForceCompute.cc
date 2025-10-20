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
    : ForceCompute(std::move(sysdef)),
      m_nlist(std::move(nlist)),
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

    m_neighbor_context.parent = this;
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
    std::cout << "Called neighbor callback for " << particle_index <<"\n";
    auto* context = static_cast<NeighborContext*>(data_object);
    if (!context || !context->parent)
        {
        return 1;
        }

    if (neighbor_list_index < 0 || neighbor_list_index >= number_of_neighbor_lists)
        {
        return 1;
        }

    return context->parent->provideNeighbors(neighbor_list_index,
                                             particle_index,
                                             number_of_neighbors,
                                             neighbors,
                                             cutoffs[neighbor_list_index]);
    }

int KimForceCompute::provideNeighbors(int neighbor_list_index,
                                      int particle_index,
                                      int* number_of_neighbors,
                                      int const** neighbors,
                                      double cutoff)
    {
    (void)neighbor_list_index;
    (void)cutoff;
    std::cout << "provideNeigh : " << particle_index << " " << cutoff  << "\n";

    if (particle_index < 0 || static_cast<size_t>(particle_index) >= m_neighbor_lists.size())
        {
        std::cout << "returning;"<<"\n";
        return 1;
        }

    const auto& plist = m_neighbor_lists[particle_index];
    *number_of_neighbors = static_cast<int>(plist.size());
    std::cout << "num of neigh" << *number_of_neighbors << "\n";
    *neighbors = plist.empty() ? nullptr : plist.data();
    for (int i =0 ; i < *number_of_neighbors; i++) std::cout << (*neighbors)[i] << "|";
    std::cout << "\n";
    return 0;
    }

void KimForceCompute::computeForces(uint64_t timestep)
    {
    const unsigned int n_local = m_pdata->getN();
    const unsigned int n_ghost = m_pdata->getNGhosts();
    const unsigned int n_total = n_local + n_ghost;

    {
    ArrayHandle<Scalar4> h_pos(m_pdata->getPositions(), access_location::host, access_mode::read);

    m_particle_species.resize(n_total);
    m_particle_contributing.resize(n_total);
    m_coordinates.resize(static_cast<size_t>(3) * n_total);
    m_force_buffer.assign(static_cast<size_t>(3) * n_total, 0.0);

    for (unsigned int i = 0; i < n_total; ++i)
        {
        const Scalar4 pos = h_pos.data[i];
        m_coordinates[3 * i + 0] = static_cast<double>(pos.x);
        m_coordinates[3 * i + 1] = static_cast<double>(pos.y);
        m_coordinates[3 * i + 2] = static_cast<double>(pos.z);

        const unsigned int type = __scalar_as_int(pos.w);
        if (type >= m_species_codes.size())
            {
            throw std::runtime_error("Encountered particle with invalid type index while preparing KIM input.");
            }

        m_particle_species[i] = m_species_codes[type];
        m_particle_contributing[i] = (i < n_local) ? 1 : 0;
        }
    }

    m_number_of_particles = static_cast<int>(n_total);
    m_partial_energy = 0.0;

    double * partial_energy_ptr = nullptr;
    if (m_supports_energy)
        {
        partial_energy_ptr = &m_partial_energy;
        }
    m_kim->setComputeArguments(
        &m_number_of_particles,
        m_particle_species.data(),
        m_particle_contributing.data(),
        m_coordinates.data(),
        m_force_buffer.data(),
        partial_energy_ptr);

    m_nlist->compute(timestep);

    {
    ArrayHandle<unsigned int> h_n_neigh(m_nlist->getNNeighArray(),
                                        access_location::host,
                                        access_mode::read);
    ArrayHandle<unsigned int> h_nlist(m_nlist->getNListArray(),
                                      access_location::host,
                                      access_mode::read);
    ArrayHandle<size_t> h_head_list(m_nlist->getHeadList(),
                                    access_location::host,
                                    access_mode::read);

    m_neighbor_lists.resize(n_total);
    for (unsigned int i = 0; i < n_total; ++i)
        {
        const size_t head = h_head_list.data[i];
        const unsigned int count = h_n_neigh.data[i];
        auto& list = m_neighbor_lists[i];
        list.resize(count);
        for (unsigned int k = 0; k < count; ++k)
            {
            list[k] = static_cast<int>(h_nlist.data[head + k]);
            }
        }
    }

    m_kim->compute();

    m_force.zeroFill();
    m_virial.zeroFill();

    {
    ArrayHandle<Scalar4> h_force(m_force, access_location::host, access_mode::overwrite);
    for (unsigned int i = 0; i < n_local; ++i)
        {
        const Scalar fx = static_cast<Scalar>(m_force_buffer[3 * i + 0]);
        const Scalar fy = static_cast<Scalar>(m_force_buffer[3 * i + 1]);
        const Scalar fz = static_cast<Scalar>(m_force_buffer[3 * i + 2]);

        std::cout << fx << " "
                  << fy << " "
                  << fz << "<< \n";

        h_force.data[i] = make_scalar4(fx, fy, fz, 0.0);
        }
    }

    std::cout << m_partial_energy << " :Energy\n";

    m_external_energy = m_supports_energy ? static_cast<Scalar>(m_partial_energy) : Scalar(0.0);
    }

    } // namespace hoomd::kim_force

