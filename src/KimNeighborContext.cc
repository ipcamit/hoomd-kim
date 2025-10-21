#include "KimNeighborContext.h"

#include <hoomd/ParticleData.h>

#include <cmath>
#include <stdexcept>

namespace hoomd::kim_force
    {

namespace
    {
constexpr Scalar SHIFT_TOLERANCE = Scalar(1e-6);

inline Scalar3 subtract(const Scalar3& a, const Scalar3& b)
    {
    return make_scalar3(a.x - b.x, a.y - b.y, a.z - b.z);
    }

inline Scalar3 add(const Scalar3& a, const Scalar3& b)
    {
    return make_scalar3(a.x + b.x, a.y + b.y, a.z + b.z);
    }
    } // namespace

KimNeighborContext::KimNeighborContext(std::shared_ptr<SystemDefinition> sysdef,
                                       std::shared_ptr<md::NeighborList> nlist)
    : m_sysdef(std::move(sysdef)), m_nlist(std::move(nlist))
    {
    if (!m_sysdef)
        {
        throw std::invalid_argument("KimNeighborContext requires a valid SystemDefinition.");
        }
    if (!m_nlist)
        {
        throw std::invalid_argument("KimNeighborContext requires a valid NeighborList.");
        }
    }

void KimNeighborContext::update()
    {
    auto pdata = m_sysdef->getParticleData();

    m_n_local = pdata->getN();
    const unsigned int n_ghost = pdata->getNGhosts();
    m_n_total = m_n_local + n_ghost;
    m_box = pdata->getGlobalBox();

    ArrayHandle<Scalar4> h_pos(pdata->getPositions(), access_location::host, access_mode::read);
    ArrayHandle<int3> h_image(pdata->getImages(), access_location::host, access_mode::read);

    m_unwrapped_positions.resize(m_n_total);

    m_particle_contributing.clear();
    m_particle_contributing.reserve(m_n_total);

    m_coordinates.clear();
    m_coordinates.reserve(static_cast<size_t>(3) * m_n_total);

    m_index_map.clear();
    m_index_map.reserve(m_n_total);

    for (unsigned int i = 0; i < m_n_total; ++i)
        {
        const Scalar4 pos = h_pos.data[i];
        const Scalar3 pos3 = make_scalar3(pos.x, pos.y, pos.z);
        Scalar3 frac = m_box.makeFraction(pos3);
        const int3 image = h_image.data[i];
        frac.x += static_cast<Scalar>(image.x);
        frac.y += static_cast<Scalar>(image.y);
        frac.z += static_cast<Scalar>(image.z);
        const Scalar3 unwrapped = m_box.makeCoordinates(frac);

        m_unwrapped_positions[i] = unwrapped;
        m_index_map.push_back(static_cast<int>(i));
        m_particle_contributing.push_back(i < m_n_local ? 1 : 0);
        m_coordinates.push_back(static_cast<double>(unwrapped.x));
        m_coordinates.push_back(static_cast<double>(unwrapped.y));
        m_coordinates.push_back(static_cast<double>(unwrapped.z));
        }

    m_neighbor_lists.clear();
    m_neighbor_lists.resize(m_index_map.size());
    m_padding_lookup.clear();

    ArrayHandle<unsigned int> h_n_neigh(m_nlist->getNNeighArray(),
                                        access_location::host,
                                        access_mode::read);
    ArrayHandle<unsigned int> h_nlist(m_nlist->getNListArray(),
                                      access_location::host,
                                      access_mode::read);
    ArrayHandle<size_t> h_head(m_nlist->getHeadList(),
                               access_location::host,
                               access_mode::read);

    for (unsigned int i = 0; i < m_n_total; ++i)
        {
        const size_t base_index = static_cast<size_t>(i);
        const unsigned int count = h_n_neigh.data[i];
        m_neighbor_lists[base_index].clear();
        m_neighbor_lists[base_index].reserve(count);

        const Scalar3 pos_i = make_scalar3(h_pos.data[i].x, h_pos.data[i].y, h_pos.data[i].z);

        for (unsigned int k = 0; k < count; ++k)
            {
            const unsigned int neighbor = h_nlist.data[h_head.data[i] + k];
            const Scalar3 pos_j = make_scalar3(h_pos.data[neighbor].x,
                                               h_pos.data[neighbor].y,
                                               h_pos.data[neighbor].z);

            const Scalar3 delta = subtract(pos_j, pos_i);
            const Scalar3 mic = m_box.minImage(delta);
            const Scalar3 shift_vec = subtract(mic, delta);

            if (std::abs(shift_vec.x) < SHIFT_TOLERANCE && std::abs(shift_vec.y) < SHIFT_TOLERANCE
                && std::abs(shift_vec.z) < SHIFT_TOLERANCE)
                {
                m_neighbor_lists[base_index].push_back(static_cast<int>(neighbor));
                continue;
                }

            Scalar3 ghost_unwrapped = add(m_unwrapped_positions[neighbor], shift_vec);

            const Scalar3 frac_base = m_box.makeFraction(m_unwrapped_positions[neighbor]);
            const Scalar3 frac_ghost = m_box.makeFraction(ghost_unwrapped);

            const int shift_x = static_cast<int>(std::llround(static_cast<double>(frac_ghost.x - frac_base.x)));
            const int shift_y = static_cast<int>(std::llround(static_cast<double>(frac_ghost.y - frac_base.y)));
            const int shift_z = static_cast<int>(std::llround(static_cast<double>(frac_ghost.z - frac_base.z)));

            if (shift_x == 0 && shift_y == 0 && shift_z == 0)
                {
                m_neighbor_lists[base_index].push_back(static_cast<int>(neighbor));
                continue;
                }

            const GhostKey key{static_cast<int>(neighbor), shift_x, shift_y, shift_z};
            const int ghost_index = getOrCreateGhost(key, ghost_unwrapped);
            m_neighbor_lists[base_index].push_back(ghost_index);
            }
        }
    }

int KimNeighborContext::provideNeighbors(int neighbor_list_index,
                                         int particle_index,
                                         int* number_of_neighbors,
                                         int const** neighbors,
                                         double cutoff) const
    {
    (void)neighbor_list_index;
    (void)cutoff;

    if (!number_of_neighbors || !neighbors)
        {
        return 1;
        }

    if (particle_index < 0 || static_cast<size_t>(particle_index) >= m_neighbor_lists.size())
        {
        *number_of_neighbors = 0;
        *neighbors = nullptr;
        return 1;
        }

    const auto& list = m_neighbor_lists[static_cast<size_t>(particle_index)];
    *number_of_neighbors = static_cast<int>(list.size());
    *neighbors = list.empty() ? nullptr : list.data();
    return 0;
    }

int KimNeighborContext::getOrCreateGhost(const GhostKey& key, const Scalar3& unwrapped_position)
    {
    auto iter = m_padding_lookup.find(key);
    if (iter != m_padding_lookup.end())
        {
        return iter->second;
        }

    const int new_index = static_cast<int>(m_index_map.size());
    m_padding_lookup.emplace(key, new_index);

    m_index_map.push_back(key.base_index);
    m_particle_contributing.push_back(0);
    m_neighbor_lists.emplace_back();
    m_coordinates.push_back(static_cast<double>(unwrapped_position.x));
    m_coordinates.push_back(static_cast<double>(unwrapped_position.y));
    m_coordinates.push_back(static_cast<double>(unwrapped_position.z));

    return new_index;
    }

    } // namespace hoomd::kim_force
