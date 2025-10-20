# _kim_force.pyi
from __future__ import annotations

from typing import Any

# These imports are for type checking only; the stubs don't execute at runtime.
# If your HOOMD Python API exposes different paths, adjust the imports below.
import hoomd
import hoomd.md

__all__ = ["KimForceCompute"]

# Aliases for readability (tweak to match your installed HOOMD Python names)
SystemDefinition = hoomd.SystemDefinition  # type: ignore[attr-defined]
ParticleGroup = hoomd.ParticleGroup        # type: ignore[attr-defined]
NeighborList = hoomd.md.nlist.NeighborList  # type: ignore[attr-defined]
ForceCompute = hoomd.ForceCompute          # type: ignore[attr-defined]


class KimForceCompute(ForceCompute):  # type: ignore[misc]
    def __init__(
        self,
        sysdef: SystemDefinition,
        group: ParticleGroup,
        nlist: NeighborList,
        model_name: str,
        numbering: str = "zeroBased",
        length_unit: str = "A",
        energy_unit: str = "eV",
        charge_unit: str = "e",
        temperature_unit: str = "K",
        time_unit: str = "ps",
    ) -> None: ...

    @property
    def neighbor_list(self) -> NeighborList: ...
    @property
    def influence_distance(self) -> float: ...
    @property
    def maximum_cutoff(self) -> float: ...
