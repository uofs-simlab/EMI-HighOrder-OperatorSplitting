"""Reconstruct selected observations of the circular-cell EMI experiment."""

import argparse
import os
from pathlib import Path
from tempfile import TemporaryDirectory


def reconstruct_checkpoint(source, destination, indices=None):
    from firedrake import COMM_WORLD, CheckpointFile, Constant

    from utils.observation_forms import circular
    from utils.reconstruct import ConstraintError, ObservationReconstruction

    if COMM_WORLD.size != 1:
        raise ValueError("run checkpoint reconstruction in a single process")
    destination = Path(destination)
    if destination.exists():
        raise FileExistsError(destination)
    with TemporaryDirectory(dir=destination.parent) as temporary:
        pending = Path(temporary) / "observations.h5"
        with CheckpointFile(str(source), "r") as raw:
            mesh = raw.load_mesh()
            history = raw.get_timestepping_history(mesh, "w")
            available = {int(index) for index in history.get("index", [])}
            if not available:
                raise ValueError("the source checkpoint has no saved observations")
            requested = [max(available)] if indices is None else sorted(set(indices))
            if not requested or not set(requested) <= available:
                raise ValueError("each observation index must exist in the source checkpoint")
            first = raw.load_function(mesh, "w", idx=requested[0])
            clock = Constant(raw.get_attr("/times", str(requested[0])))
            if len(first.subfunctions) != 4 or any(field.ufl_shape for field in first.subfunctions):
                raise ValueError("expected the four scalar fields of the circular-cell experiment")
            reconstruct = ObservationReconstruction(first, clock, circular)

            with CheckpointFile(str(pending), "w") as corrected:
                corrected.save_mesh(mesh)
                corrected.create_group("times")
                for index in requested:
                    time = raw.get_attr("/times", str(index))
                    frame = first if index == requested[0] else raw.load_function(mesh, "w", idx=index)
                    try:
                        result, defect = reconstruct(frame, time)
                    except ConstraintError as exc:
                        raise ConstraintError(f"observation {index} at t={time}: {exc}") from exc
                    corrected.save_function(result, idx=index)
                    corrected.set_attr("/times", str(index), time)
                    print(f"index={index} t={time:.16g} scaled residual={defect:.3e}")
                corrected.set_attr("/times", "last_idx", requested[-1])
        os.link(pending, destination)  # Publish after all files close cleanly.
    return reconstruct.solve_count


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("destination", type=Path)
    parser.add_argument("--indices", type=int, nargs="+",
                        help="saved indices to reconstruct (default: final saved index)")
    args = parser.parse_args()
    count = reconstruct_checkpoint(args.source, args.destination, args.indices)
    print(f"Reconstructed {count} observation(s)")


if __name__ == "__main__":
    main()
