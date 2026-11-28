import argparse
import os
import tempfile
import PeptideBuilder
from PeptideBuilder import Geometry
import Bio.PDB
from pdbfixer import PDBFixer
import openmm as mm
from openmm import app, unit


def build_extended_pdb(sequence: str, output_path: str) -> None:
    """Builds an extended peptide chain from a 1-letter sequence using PeptideBuilder."""
    if not sequence:
        raise ValueError("Protein sequence cannot be empty.")

    # Initialize the first residue with extended beta-strand-like backbone angles
    geo = Geometry.geometry(sequence[0])
    geo.phi = -135.0
    geo.psi_im1 = 135.0
    structure = PeptideBuilder.initialize_res(geo)

    # Append remaining residues in an extended conformation
    for aa in sequence[1:]:
        geo = Geometry.geometry(aa)
        geo.phi = -135.0
        geo.psi_im1 = 135.0
        PeptideBuilder.add_residue(structure, geo)

    # Add terminal oxygen (OXT) so PDBFixer recognizes a complete C-terminus
    PeptideBuilder.add_terminal_OXT(structure)

    io = Bio.PDB.PDBIO()
    io.set_structure(structure)
    io.save(output_path)


def generate_unfolded_structures(
    sequence: str,
    out_dir: str = "unfolded_ensemble",
    num_structures: int = 10,
    steps_per_sample: int = 50000,
    temperature_k: float = 600.0,
    ph: float = 7.0,
) -> None:
    """Runs high-temperature implicit solvent MD to sample diverse unfolded states."""
    os.makedirs(out_dir, exist_ok=True)
    raw_pdb = os.path.join(out_dir, "00_extended_raw.pdb")
    fixed_pdb = os.path.join(out_dir, "01_extended_protonated.pdb")

    print(f"1. Building extended chain for sequence ({len(sequence)} residues)...")
    build_extended_pdb(sequence.upper().strip(), raw_pdb)

    print(f"2. Adding missing atoms and hydrogens at pH {ph}...")
    fixer = PDBFixer(filename=raw_pdb)
    fixer.findMissingResidues()
    fixer.findMissingAtoms()
    fixer.addMissingAtoms()
    fixer.addMissingHydrogens(ph)

    with open(fixed_pdb, "w") as f:
        app.PDBFile.writeFile(fixer.topology, fixer.positions, f)

    print("3. Setting up OpenMM AMBER14 + GBn2 implicit solvent system...")
    pdb = app.PDBFile(fixed_pdb)
    forcefield = app.ForceField("amber14-all.xml", "implicit/gbn2.xml")

    # NoCutoff is standard for small-to-medium peptides in implicit solvent;
    # HBonds constraints allow a 2 fs timestep safely at elevated temperatures.
    system = forcefield.createSystem(
        pdb.topology,
        nonbondedMethod=app.NoCutoff,
        constraints=app.HBonds,
    )

    # Use a slightly stronger friction coefficient (2.0 ps^-1) for stability at high T
    integrator = mm.LangevinMiddleIntegrator(
        temperature_k * unit.kelvin,
        2.0 / unit.picoseconds,
        0.002 * unit.picoseconds,
    )

    simulation = app.Simulation(pdb.topology, system, integrator)
    print("Running on platform:", simulation.context.getPlatform().getName())
    simulation.context.setPositions(pdb.positions)

    print("4. Minimizing initial steric clashes...")
    simulation.minimizeEnergy(maxIterations=1000)

    # Save the minimized extended starting structure
    minimized_positions = simulation.context.getState(getPositions=True).getPositions()
    with open(os.path.join(out_dir, "02_minimized_extended.pdb"), "w") as f:
        app.PDBFile.writeFile(pdb.topology, minimized_positions, f)

    print(f"5. Equilibrating velocities at {temperature_k} K...")
    simulation.context.setVelocitiesToTemperature(temperature_k * unit.kelvin)
    simulation.step(10000)  # 20 ps initial thermalization

    print(
        f"6. Sampling {num_structures} conformations "
        f"({steps_per_sample * 0.002:.1f} ps intervals)..."
    )
    for i in range(1, num_structures + 1):
        simulation.step(steps_per_sample)
        state = simulation.context.getState(getPositions=True)
        out_file = os.path.join(out_dir, f"unfolded_{i:03d}.pdb")
        with open(out_file, "w") as f:
            app.PDBFile.writeFile(pdb.topology, state.getPositions(), f)
        print(f"   Saved {out_file}")

    print("Done.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Generate diverse unfolded protein PDBs via high-T implicit solvent MD."
    )
    parser.add_argument(
        "-s", "--sequence", required=True, help="1-letter amino acid sequence"
    )
    parser.add_argument(
        "-o", "--out_dir", default="unfolded_ensemble", help="Output directory"
    )
    parser.add_argument(
        "-n", "--num_structures", type=int, default=10, help="Number of PDBs to save"
    )
    parser.add_argument(
        "--steps",
        type=int,
        default=50000,
        help="MD steps between saved snapshots (50000 steps = 100 ps at 2 fs)",
    )
    parser.add_argument(
        "-t", "--temp", type=float, default=600.0, help="Simulation temperature in Kelvin"
    )
    args = parser.parse_args()

    generate_unfolded_structures(
        sequence=args.sequence,
        out_dir=args.out_dir,
        num_structures=args.num_structures,
        steps_per_sample=args.steps,
        temperature_k=args.temp,
    )
