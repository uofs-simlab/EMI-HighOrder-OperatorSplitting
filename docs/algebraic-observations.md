# Optional algebraic reconstruction for the circular-cell experiment

The last ionic half-step in Strang changes the membrane voltage while holding
the extracellular potential, intracellular potential, and interface current
fixed. A non-stiffly-accurate propagation integrator can also leave the
algebraic fields with boundary values that differ from the physical end-time
values.

At an observation time the reconstruction fixes the saved membrane voltage
and uses the Dirichlet data at that time. It solves the original conductivity,
signed interface flux balance and weak membrane jump equations
$u_i-u_e=v$. This calculation determines the two potentials and the membrane
current. On a fixed mesh those algebraic fields depend affinely on the
membrane voltage and the boundary data. The reconstruction introduces no new time discretization. The regressions
measure its algebraic residual separately.

The command supports the chirped circular-cell problem in
`exp1_single_circular_cell.py` with its shipped physical parameters and tags.
Firedrake assembles the active constraints on the saved mesh and SciPy solves
them in one process. No reconstruction runs within the time-stepping method.
The original checkpoint, splitting coefficients, and integration methods
retain their historical behavior. The output preserves the differential
coefficients and the selected original checkpoint indices and physical times.
The command publishes the new file only after the solves and both file closes
succeed. It refuses to overwrite an existing destination.

For the ten observations of an 80-step run, select the saved indices explicitly.

```sh
python reconstruct_emi_output.py raw-80.h5 observed-80.h5 \
    --indices 8 16 24 32 40 48 56 64 72 80
```

Omitting `--indices` selects the final saved index. The final-only command
performs one solve and the ten-observation command performs ten. The matrix
and, for the nonsingular circular test, its sparse LU factors are reused.
The coupled experiments are outside this patch. In particular, their
differential traces can be incompatible at a shared membrane–gap vertex
and require separate investigation.

## Verification commands

Run from the repository root. The algebraic-only command and archived
checkpoint test require Firedrake and SciPy. They do not import pythOS or
Irksome. Running the time-dependent driver additionally requires a stack
compatible with the historical pythOS/Irksome interfaces. Use one spatial
mesh for all time-step counts. The archived thesis mesh allows a direct
comparison with the independent audit.

```sh
python -m unittest discover -s tests -p 'test_*.py' -v
PYTHONPATH=.${PYTHONPATH:+:$PYTHONPATH} python tests/check_circular_checkpoint.py /path/to/chirped-raw.h5
sed 's/^lc = 0.01;/lc = 0.05;/' meshes/single_circular_cell.geo > /tmp/emi-circular-0p05.geo
gmsh -2 /tmp/emi-circular-0p05.geo -o /tmp/emi-circular-0p05.msh
PYTHONPATH=.${PYTHONPATH:+:$PYTHONPATH} python tests/check_single_cell_convergence.py \
    /tmp/emi-circular-0p05.msh /tmp/emi-strang-observation-regression
```

The convergence regression runs the published Strang/Heun/Pareschi–Russo
choices at 40, 80, and 160 steps. It tests the physical observation times,
boundary data, membrane jump, exact equality of the membrane coefficients,
and successive differences for the potentials, current, and membrane voltage.
The checkpoint test separately verifies default-final and explicit-index
selection, preservation of the raw file, and physical-time boundary values.
