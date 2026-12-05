"""Exercise selected and final-only reconstruction on a chirped checkpoint."""

import argparse
from hashlib import sha256
from math import cos, exp, log, sin
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from firedrake import CheckpointFile, assemble, dS, ds

from reconstruct_emi_output import reconstruct_checkpoint


def digest(path):
    return sha256(path.read_bytes()).digest()


def check_observations(source, corrected, expected_indices):
    with CheckpointFile(str(source), "r") as raw, CheckpointFile(str(corrected), "r") as observed:
        raw_mesh, mesh = raw.load_mesh(), observed.load_mesh()
        np.testing.assert_array_equal(raw_mesh.coordinates.dat.data_ro, mesh.coordinates.dat.data_ro)
        history = set(map(int, observed.get_timestepping_history(mesh, "w")["index"]))
        assert history == set(expected_indices)
        for index in expected_indices:
            time = raw.get_attr("/times", str(index))
            assert observed.get_attr("/times", str(index)) == time
            before = raw.load_function(raw_mesh, "w", idx=index)
            after = observed.load_function(mesh, "w", idx=index)
            ue, ui, _, v = after.subfunctions
            np.testing.assert_array_equal(before.sub(3).dat.data_ro, v.dat.data_ro)
            outer = 3*exp(-time)*time*cos(time**2)*log(4)
            inner = exp(-time)*(6 - sin(time**2))/2
            assert assemble((ue - outer)**2 * ds(2)) < 1e-18
            assert assemble((ui - inner)**2 * ds(4)) < 1e-18
            assert assemble(((ui - ue - v)**2)("-") * dS(3)) < 1e-18


def run(source):
    original_digest = digest(source)
    with CheckpointFile(str(source), "r") as checkpoint:
        mesh = checkpoint.load_mesh()
        indices = sorted(map(int, checkpoint.get_timestepping_history(mesh, "w")["index"]))
    assert len(indices) > 1, "the test needs at least two saved frames"
    selected_indices = [indices[len(indices)//2], indices[-1]]
    with TemporaryDirectory() as directory:
        selected = Path(directory) / "selected.h5"
        final = Path(directory) / "final.h5"
        assert reconstruct_checkpoint(source, selected, selected_indices) == 2
        assert reconstruct_checkpoint(source, final) == 1
        check_observations(source, selected, selected_indices)
        check_observations(source, final, [indices[-1]])
    assert digest(source) == original_digest
    print("Selected and final-only observations, unchanged source and membrane, and constraints passed")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("checkpoint", type=Path)
    run(parser.parse_args().checkpoint)
