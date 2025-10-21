#pragma once

#include <hoomd/BoxDim.h>
#include <hoomd/HOOMDMath.h>
#include <hoomd/ParticleData.h>
#include <hoomd/md/NeighborList.h>

#include <cstddef>
#include <cstdint>
#include <memory>
#include <unordered_map>
#include <vector>

namespace hoomd::kim
    {

class KimNeighborContext
    {
    public:
    KimNeighborContext(std::shared_ptr<SystemDefinition> sysdef,
                       std::shared_ptr<md::NeighborList> nlist);

    void update();

    int provideNeighbors(int neighbor_list_index,
                         int particle_index,
                         int* number_of_neighbors,
                         int const** neighbors,
                         double cutoff) const;

    int getNumberOfParticles() const
        {
        return static_cast<int>(m_index_map.size());
        }

    const std::vector<int>& getParticleContributing() const
        {
        return m_particle_contributing;
        }

    const std::vector<double>& getCoordinates() const
        {
        return m_coordinates;
        }

    const std::vector<int>& getIndexMap() const
        {
        return m_index_map;
        }

    private:
    struct GhostKey
        {
        int base_index = 0;
        int shift_x = 0;
        int shift_y = 0;
        int shift_z = 0;

        bool operator==(const GhostKey& other) const
            {
            return base_index == other.base_index && shift_x == other.shift_x
                   && shift_y == other.shift_y && shift_z == other.shift_z;
            }
        };

    struct GhostKeyHash
    // boost like hash
    // TODO: switch to more performant hash?
    // Easier will be to just recompute the nl using KIMPY code
        {
        std::size_t operator()(const GhostKey& key) const noexcept
            {
            std::size_t seed = std::hash<int>{}(key.base_index);
            seed ^= std::hash<int>{}(key.shift_x) + 0x9e3779b9 + (seed << 6) + (seed >> 2);
            seed ^= std::hash<int>{}(key.shift_y) + 0x9e3779b9 + (seed << 6) + (seed >> 2);
            seed ^= std::hash<int>{}(key.shift_z) + 0x9e3779b9 + (seed << 6) + (seed >> 2);
            return seed;
            }
        };

    int getOrCreateGhost(const GhostKey& key, const Scalar3& unwrapped_position);

    std::shared_ptr<SystemDefinition> m_sysdef;
    std::shared_ptr<md::NeighborList> m_nlist;

    BoxDim m_box;
    unsigned int m_n_local = 0;
    unsigned int m_n_total = 0;

    std::vector<Scalar3> m_unwrapped_positions;
    std::vector<int> m_particle_contributing;
    std::vector<double> m_coordinates;
    std::vector<int> m_index_map;
    std::vector<std::vector<int>> m_neighbor_lists;

    std::unordered_map<GhostKey, int, GhostKeyHash> m_padding_lookup;
    };

    } // namespace hoomd::kim
