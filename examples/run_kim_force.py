import hoomd
import hoomd.md

from hoomd import kim_force


def build_pair(communicator, separation=1.0):
    snap = hoomd.Snapshot(communicator)
    if communicator.rank == 0:
        snap.particles.N = 2
        snap.particles.position[:] = [[-separation / 2, 0.0, 0.0], [separation / 2, 0.0, 0.0]]
        snap.particles.types = ["Si"]
        snap.particles.typeid[:] = 0
        box_length = separation * 4
        snap.configuration.box = [box_length, box_length, box_length, 0, 0, 0]
    return snap


def main():
    device = hoomd.device.CPU()
    sim = hoomd.Simulation(device=device, seed=123)

    snap = build_pair(device.communicator, separation=3.0)
    print(snap.particles.position, snap.configuration.box)
    sim.create_state_from_snapshot(snap)

    kim_model = "SW_StillingerWeber_1985_Si__MO_405512056662_006"
    cell = hoomd.md.nlist.Cell(buffer=0.4)
    cell.r_cut.default = 3.5
    kim = kim_force.KimForce(filter=hoomd.filter.All(), model=kim_model, nlist=cell)

    integrator = hoomd.md.Integrator(dt=0.001)
    integrator.forces.append(kim)
    thermostat = hoomd.md.methods.thermostats.MTTK(kT=1.0, tau=0.5)
    integrator.methods.append(hoomd.md.methods.ConstantVolume(filter=hoomd.filter.All(), thermostat=thermostat))

    sim.operations.integrator = integrator
    #sim.state.thermalize_particle_momenta(filter=hoomd.filter.All(), kT=1.0)

    sim.run(1)

    with kim.cpu_local_force_arrays as arrays:
        print("First particle force:", arrays.force[0])
        print("Second particle force:", arrays.force[1])

if __name__ == "__main__":
    main()
