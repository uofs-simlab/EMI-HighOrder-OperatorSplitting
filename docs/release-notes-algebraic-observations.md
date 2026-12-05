# Draft patch release notes

- Add an optional postprocessing command for the chirped circular-cell
  experiment. It reconstructs the potentials and membrane current at the
  selected saved times using the corresponding boundary data and the saved
  membrane voltage.
- Preserve the original checkpoint and the differential solution. The patch
  adds no solves during time stepping and makes no change to the splitting
  method, its subintegrators, or their coefficients.
- Add checkpoint and temporal regression tests for the single-cell workflow.
  Coupled-cell reconstruction is outside this release.
- The historical thesis implementation remains available as
  `v1.0.0` at `08cd58fdbf7834372b6f7655fffb863e3011957d`.
