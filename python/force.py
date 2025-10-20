import copy

import hoomd
from hoomd.data.parameterdicts import ParameterDict
from hoomd.data.typeconverter import OnlyTypes
from hoomd.filter import ParticleFilter
from hoomd.md import _md
from hoomd.md import force as md_force
from hoomd.md import nlist as md_nlist

from . import _kim_force


class KimForce(md_force.Force):
    """KIM-API backed force that delegates evaluations to a portable model."""

    def __init__(
        self,
        filter,
        model,
        nlist=None,
        numbering="zeroBased",
        length_unit="A",
        energy_unit="eV",
        charge_unit="e",
        temperature_unit="K",
        time_unit="ps",
    ):
        super().__init__()
        params = ParameterDict(
            filter=ParticleFilter,
            model=str,
            nlist=OnlyTypes((md_nlist.NeighborList, type(None))),
            numbering=str,
            length_unit=str,
            energy_unit=str,
            charge_unit=str,
            temperature_unit=str,
            time_unit=str,
        )
        params["filter"] = filter
        params["model"] = model
        params["nlist"] = nlist
        params["numbering"] = numbering
        params["length_unit"] = length_unit
        params["energy_unit"] = energy_unit
        params["charge_unit"] = charge_unit
        params["temperature_unit"] = temperature_unit
        params["time_unit"] = time_unit
        self._param_dict.update(params)

    def _attach_hook(self):
        sim = self._simulation
        if not isinstance(sim.device, hoomd.device.CPU):
            raise RuntimeError("kim_force.KimForce currently supports CPU devices only.")

        if self.nlist is None:
            self.nlist = md_nlist.Cell()

        if self.nlist._attached and self._simulation is not self.nlist._simulation:
            self.nlist = copy.deepcopy(self.nlist)

        self.nlist._attach(sim)
        self.nlist._cpp_obj.setStorageMode(_md.NeighborList.storageMode.full)

        group = sim.state._get_group(self.filter)
        self._cpp_obj = _kim_force.KimForceCompute(
            sim.state._cpp_sys_def,
            group,
            self.nlist._cpp_obj,
            self.model,
            self.numbering,
            self.length_unit,
            self.energy_unit,
            self.charge_unit,
            self.temperature_unit,
            self.time_unit,
        )

        # max_cut = float(self._cpp_obj.influence_distance)
        # if max_cut > 0.0 and hasattr(self.nlist, "r_cut"):
        #     current = getattr(self.nlist.r_cut, "default", 0.0) or 0.0
        #     if max_cut > current:
        #         self.nlist.r_cut.default = max_cut

    def _detach_hook(self):
        if self.nlist is not None and self.nlist._attached:
            self.nlist._detach()
        super()._detach_hook()

    def _setattr_param(self, attr, value):
        if attr == "nlist" and self.is_attached:
            raise RuntimeError("Cannot change neighbor list after attaching kim_force.KimForce.")
        super()._setattr_param(attr, value)

    def get_influence_distance(self):
        return self._cpp_obj.influence_distance