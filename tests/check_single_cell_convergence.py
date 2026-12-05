"""Run the actual exp1 driver on one mesh and check corrected temporal order."""

import argparse
from math import cos, exp, log, sin
from pathlib import Path
import subprocess
import sys

import numpy as np
from firedrake import CheckpointFile, Function, FunctionSpace, SpatialCoordinate, assemble, dS, ds, dx

from reconstruct_emi_output import reconstruct_checkpoint


ROOT = Path(__file__).resolve().parents[1]
STEPS = (40, 80, 160)
FIELDS = ("ue", "ui", "current", "v")


def read_frames(path, indices, mesh=None, check_boundaries=False):
    frames = []
    with CheckpointFile(str(path), "r") as file:
        saved_mesh = file.load_mesh()
        space = FunctionSpace(saved_mesh, "CG", 1)
        coordinates = np.column_stack([
            Function(space).interpolate(axis).dat.data_ro
            for axis in (SpatialCoordinate(saved_mesh)[0], SpatialCoordinate(saved_mesh)[1])
        ])
        if mesh is not None:
            np.testing.assert_array_equal(coordinates, mesh)
        jump_defects = []
        for sample, index in enumerate(indices, 1):
            time = file.get_attr("/times", str(index))
            np.testing.assert_allclose(time, 0.5 + sample/4, rtol=0, atol=1e-12)
            state = file.load_function(saved_mesh, "w", idx=index)
            ue, ui, current, v = state.subfunctions
            if check_boundaries:
                ue_boundary = 3*exp(-time)*time*cos(time**2)*log(4)
                ui_boundary = exp(-time)*(6 - sin(time**2))/2
                assert assemble((ue - ue_boundary)**2 * ds(2)) < 1e-18
                assert assemble((ui - ui_boundary)**2 * ds(4)) < 1e-18
            jump_defects.append(assemble(((ui - ue - v)**2)("-") * dS(3)))
            frames.append(np.stack([field.dat.data_ro for field in (ue, ui, current, v)]))
    return np.stack(frames), coordinates, saved_mesh, np.sqrt(max(jump_defects))


def rms_difference(left, right, mesh):
    space = FunctionSpace(mesh, "CG", 1)
    error = Function(space)
    terms = [lambda u: u**2 * dx(1), lambda u: u**2 * dx(3),
             lambda u: (u**2)("-") * dS(3), lambda u: (u**2)("-") * dS(3)]
    errors = np.zeros(len(terms))
    for differences in left - right:
        for k, (coefficients, term) in enumerate(zip(differences, terms)):
            error.dat.data[:] = coefficients
            errors[k] += assemble(term(error)) / assemble(term(Function(space).assign(1)))
    return np.sqrt(errors / len(left))


def run(mesh_path, output):
    corrected, raw = [], []
    coordinates = None
    for steps in STEPS:
        original = output / f"raw-{steps}.h5"
        observed = output / f"observed-{steps}.h5"
        if original.exists() or observed.exists():
            raise FileExistsError("use a fresh output directory")
        subprocess.run([sys.executable, str(ROOT / "exp1_single_circular_cell.py"),
                        "--strang", "--steps", str(steps), "--mesh", str(mesh_path),
                        "--output", str(original)], cwd=ROOT, check=True)
        indices = list(range(steps//10, steps+1, steps//10))
        assert reconstruct_checkpoint(original, observed, indices) == 10
        a, coordinates, mesh, raw_defect = read_frames(original, indices, coordinates)
        b, _, _, corrected_defect = read_frames(observed, indices, coordinates, check_boundaries=True)
        np.testing.assert_array_equal(a[:, 3], b[:, 3])
        assert raw_defect > 1e-5, raw_defect
        assert corrected_defect < 1e-9, corrected_defect
        raw.append(a)
        corrected.append(b)
        print(f"N={steps} max jump L2 raw={raw_defect:.8e}, corrected={corrected_defect:.8e}")

    for label, frames in (("raw", raw), ("corrected", corrected)):
        differences = [rms_difference(a, b, mesh) for a, b in zip(frames, frames[1:])]
        rates = np.log2(differences[0] / differences[1])
        print(f"{label} {FIELDS} successive rates: {rates}")
        if label == "corrected":
            np.testing.assert_array_less(1.9, rates)
            np.testing.assert_array_less(rates, 2.1)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mesh", type=Path)
    parser.add_argument("output", type=Path)
    arguments = parser.parse_args()
    arguments.output.mkdir(parents=True, exist_ok=True)
    run(arguments.mesh.resolve(strict=True), arguments.output.resolve())
