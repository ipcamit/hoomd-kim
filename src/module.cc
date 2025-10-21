#include "KimForceCompute.h"

#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

namespace hoomd::kim::detail {

    void export_KimForceCompute(pybind11::module& m)
    {
        pybind11::class_<KimForceCompute,
                    ForceCompute,
                    std::shared_ptr<KimForceCompute>>(m, "KimForceCompute")
                .def(pybind11::init<std::shared_ptr<SystemDefinition>,
                         std::shared_ptr<ParticleGroup>,
                         std::shared_ptr<md::NeighborList>,
                         const std::string&,
                         const std::string&,
                         const std::string&,
                         const std::string&,
                         const std::string&,
                         const std::string&,
                         const std::string&>(),
                     pybind11::arg("sysdef"),
                     pybind11::arg("group"),
                     pybind11::arg("nlist"),
                     pybind11::arg("model_name"),
                     pybind11::arg("numbering") = "zeroBased",
                     pybind11::arg("length_unit") = "A",
                     pybind11::arg("energy_unit") = "eV",
                     pybind11::arg("charge_unit") = "e",
                     pybind11::arg("temperature_unit") = "K",
                     pybind11::arg("time_unit") = "ps")
                .def_property_readonly("neighbor_list", &KimForceCompute::getNeighborList)
                .def_property_readonly("influence_distance", &KimForceCompute::getInfluenceDistance)
                .def_property_readonly("maximum_cutoff", &KimForceCompute::getMaximumCutoff);
    }

} // namespace hoomd::kim::detail

PYBIND11_MODULE(_kim, m)
    {
    hoomd::kim::detail::export_KimForceCompute(m);
    }
