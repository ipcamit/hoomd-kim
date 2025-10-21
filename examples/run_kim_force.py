import hoomd
import hoomd.md

from hoomd import kim_force

import numpy as np
from ase.build import bulk
from ase.calculators.kim.kim import KIM

# def build_pair(communicator, separation=1.0):
#     snap = hoomd.Snapshot(communicator)
#     if communicator.rank == 0:
#         snap.particles.N = 2
#         snap.particles.position[:] = [[-separation / 2, 0.0, 0.0], [separation / 2, 0.0, 0.0]]
#         snap.particles.types = ["Si"]
#         snap.particles.typeid[:] = 0
#         box_length = separation * 4
#         snap.configuration.box = [box_length, box_length, box_length, 0, 0, 0]
#     return snap

def ase_to_hoomd(atoms, communicator, wrap=True):
    """
    Convert ASE Atoms object to HOOMD snapshot.

    Parameters:
    -----------
    atoms : ase.Atoms
        ASE Atoms object to convert
    communicator : hoomd.communicator
        HOOMD communicator object
    wrap : bool
        Whether to wrap positions into the box

    Returns:
    --------
    snap : hoomd.Snapshot
        HOOMD snapshot with the atomic system
    """
    # Create HOOMD snapshot
    snap = hoomd.Snapshot(communicator)

    if communicator.rank == 0:
        # Get positions
        positions = atoms.get_positions()

        # Get unique atom types and create type mapping
        chemical_symbols = atoms.get_chemical_symbols()
        unique_types = list(dict.fromkeys(chemical_symbols))  # Preserve order
        type_ids = [unique_types.index(symbol) for symbol in chemical_symbols]

        # Set up particles
        snap.particles.N = len(atoms)
        snap.particles.types = unique_types
        snap.particles.typeid[:] = type_ids

        # Handle periodic boundary conditions and box
        if atoms.cell is not None and atoms.pbc.any():
            # Get cell vectors
            cell = atoms.cell[:]

            # Orthorhombic box
            Lx, Ly, Lz = np.diagonal(cell)
            snap.configuration.box = [Lx, Ly, Lz, 0, 0, 0]
        else:
            raise RuntimeError("No support for non periodic systems for now")

        # Set positions
        snap.particles.position[:] = positions - np.array([Lx/2, Ly/2, Lz/2])

    return snap

def main():
    device = hoomd.device.CPU()
    sim = hoomd.Simulation(device=device, seed=123)

    # snap = build_pair(device.communicator, separation=3.0)
    si = bulk("Si", cubic=True)
    si = si * (2,2,2)
    print(si.cell, si.positions)
    snap = ase_to_hoomd(si, device.communicator)

    sim.create_state_from_snapshot(snap)

    kim_model = "SW_StillingerWeber_1985_Si__MO_405512056662_006"
    cell = hoomd.md.nlist.Cell(buffer=0.4)
    kim = kim_force.KimForce(filter=hoomd.filter.All(), model=kim_model, nlist=cell)

    integrator = hoomd.md.Integrator(dt=0.001)
    integrator.forces.append(kim)
    thermostat = hoomd.md.methods.thermostats.MTTK(kT=1.0, tau=0.5)
    integrator.methods.append(hoomd.md.methods.ConstantVolume(filter=hoomd.filter.All(), thermostat=thermostat))

    thermo = hoomd.md.compute.ThermodynamicQuantities(filter=hoomd.filter.All())
    sim.operations.computes.append(thermo)

    sim.operations.integrator = integrator
    #sim.state.thermalize_particle_momenta(filter=hoomd.filter.All(), kT=1.0)

    sim.run(0)
    print(f"HOOMD energies | potential: {thermo.potential_energy:.6f} ")
    with kim.cpu_local_force_arrays as arrays:
        print("First particle force:", arrays.force[0])
        print("Second particle force:", arrays.force[1])

    ase_calc = KIM("SW_StillingerWeber_1985_Si__MO_405512056662_006")
    si.calc = ase_calc
    # si.set_pbc([False, False, False])
    print(si.get_potential_energy(), si.get_forces()[0:2,:])

if __name__ == "__main__":
    main()
