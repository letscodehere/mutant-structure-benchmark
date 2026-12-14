"""Molecular-mechanics / molecular-dynamics methods (OpenMM 8).

Both start from the PDBFixer mutant (see simple.py), add hydrogens at pH 7 and
use the AMBER ff99SB-ILDN force field with the OBC generalized-Born implicit-
solvent model (water is represented as a continuum, which keeps the cost
manageable on a CPU). This combination is used because OpenMM evaluates it
with a fast native kernel; the newer ff14SB implicit-solvent files use a
generic custom force that was about 20x slower on our CPUs.

openmm_min : energy minimisation only (up to 1,000 steps). Removes clashes
             created by the new side chain; atoms move to the nearest energy minimum.
openmm_md  : minimisation, then molecular dynamics at 300 K:
               - 20 ps equilibration with the backbone heavy atoms held by
                 weak harmonic restraints (so the structure settles gently),
               - 100 ps unrestrained production run, one frame saved every 1 ps.
             The predicted structure is the production frame closest to the
             average structure of the run, followed by a short minimisation to
             remove thermal noise.
             Time step 4 fs, made possible by hydrogen-mass repartitioning
             (hydrogens are made 1.5x heavier, a standard trick that does not
             change the equilibrium structure).
"""
import time
from pathlib import Path

import numpy as np
import openmm as mm
import openmm.app as app
import openmm.unit as u

from ..structure import kabsch, rmsd
from .simple import build_pdbfixer_mutant

TEMPERATURE = 300 * u.kelvin
TIMESTEP = 0.004 * u.picoseconds
EQUIL_PS = 20
PROD_PS = 100
FRAME_PS = 1
MIN_STEPS = 1000
SEED = 2027


def _system(topology):
    ff = app.ForceField("amber99sbildn.xml", "amber99_obc.xml")
    return ff.createSystem(topology, nonbondedMethod=app.NoCutoff, constraints=app.HBonds,
                           hydrogenMass=1.5 * u.amu)


def _platform():
    names = [mm.Platform.getPlatform(i).getName() for i in range(mm.Platform.getNumPlatforms())]
    for pref in ("CUDA", "OpenCL", "CPU"):
        if pref in names:
            return mm.Platform.getPlatformByName(pref)
    return mm.Platform.getPlatformByName("Reference")


def _write_heavy(topology, positions, out_pdb):
    modeller = app.Modeller(topology, positions)
    modeller.delete([a for a in modeller.topology.atoms() if a.element is not None and a.element.symbol == "H"])
    with open(out_pdb, "w") as fh:
        app.PDBFile.writeFile(modeller.topology, modeller.positions, fh, keepIds=True)


def _prepare(pair_dir, info):
    fixer = build_pdbfixer_mutant(pair_dir, info, add_hydrogens=True)
    system = _system(fixer.topology)
    return fixer.topology, fixer.positions, system


def run_openmm_min(pair_dir: Path, info: dict, out_pdb: Path) -> dict:
    top, pos, system = _prepare(pair_dir, info)
    integ = mm.LangevinMiddleIntegrator(TEMPERATURE, 1 / u.picosecond, TIMESTEP)
    sim = app.Simulation(top, system, integ, _platform())
    sim.context.setPositions(pos)
    e0 = sim.context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(u.kilojoule_per_mole)
    sim.minimizeEnergy(maxIterations=MIN_STEPS)
    state = sim.context.getState(getPositions=True, getEnergy=True)
    _write_heavy(top, state.getPositions(), out_pdb)
    return {"energy_start_kj": e0, "energy_end_kj": state.getPotentialEnergy().value_in_unit(u.kilojoule_per_mole)}


def run_openmm_md(pair_dir: Path, info: dict, out_pdb: Path) -> dict:
    t0 = time.time()
    top, pos, system = _prepare(pair_dir, info)
    # weak positional restraints on backbone heavy atoms, switched off for production
    restraint = mm.CustomExternalForce("k*periodicdistance(x, y, z, x0, y0, z0)^2")
    restraint.addGlobalParameter("k", 100.0)  # kJ/mol/nm^2
    for p in ("x0", "y0", "z0"):
        restraint.addPerParticleParameter(p)
    for atom in top.atoms():
        if atom.name in ("N", "CA", "C", "O"):
            restraint.addParticle(atom.index, pos[atom.index].value_in_unit(u.nanometer))
    system.addForce(restraint)

    integ = mm.LangevinMiddleIntegrator(TEMPERATURE, 1 / u.picosecond, TIMESTEP)
    integ.setRandomNumberSeed(SEED)
    sim = app.Simulation(top, system, integ, _platform())
    sim.context.setPositions(pos)
    sim.minimizeEnergy(maxIterations=MIN_STEPS)
    sim.context.setVelocitiesToTemperature(TEMPERATURE, SEED)
    steps_per_ps = int(round(1 / TIMESTEP.value_in_unit(u.picoseconds)))
    sim.step(EQUIL_PS * steps_per_ps)

    sim.context.setParameter("k", 0.0)
    heavy = [a.index for a in top.atoms() if a.element.symbol != "H"]
    ca = [a.index for a in top.atoms() if a.name == "CA"]
    frames = []
    for _ in range(PROD_PS // FRAME_PS):
        sim.step(FRAME_PS * steps_per_ps)
        frames.append(sim.context.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(u.nanometer))
    frames = np.array(frames)
    # align all frames on CA atoms to the first, compute the average, pick the closest frame
    ref = frames[0][ca]
    aligned = []
    for f in frames:
        P = f[ca]
        pc, qc = P.mean(0), ref.mean(0)
        H = (P - pc).T @ (ref - qc)
        U, _, Vt = np.linalg.svd(H)
        d = np.sign(np.linalg.det(Vt.T @ U.T))
        R = Vt.T @ np.diag([1, 1, d]) @ U.T
        aligned.append((f - pc) @ R.T + qc)
    aligned = np.array(aligned)
    mean = aligned[:, heavy].mean(0)
    dev = np.sqrt(((aligned[:, heavy] - mean) ** 2).sum(-1).mean(-1))
    best = int(np.argmin(dev))
    sim.context.setPositions(frames[best] * u.nanometer)
    sim.minimizeEnergy(maxIterations=200)
    state = sim.context.getState(getPositions=True)
    _write_heavy(top, state.getPositions(), out_pdb)
    start = np.array(pos.value_in_unit(u.nanometer))[ca]
    R, t = kabsch(aligned[-1][ca], start)
    ca_drift = rmsd(aligned[-1][ca] @ R.T + t, start) * 10  # nm -> Angstrom
    return {"md_frame_chosen_ps": EQUIL_PS + (best + 1) * FRAME_PS, "md_final_ca_drift_A": ca_drift,
            "wallclock_s": time.time() - t0, "platform": sim.context.getPlatform().getName()}
