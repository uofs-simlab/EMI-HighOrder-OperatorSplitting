"""Recover the algebraic portion of a checkpoint on its original FE space."""

import numpy as np
from scipy.sparse import csr_matrix, diags
from scipy.sparse.linalg import lsmr, splu


class ConstraintError(RuntimeError):
    """The fixed differential state did not admit a verified reconstruction."""


class AlgebraicSystem:
    """Restrict the linear residual to active algebraic columns and free test rows."""

    def __init__(self, residual, variables, free, tolerance=1e-9):
        # Remove unused bulk extensions and off-interface current DOFs.
        self.rows = free & (np.asarray(abs(residual).sum(axis=1)).ravel() != 0)
        self.residual = residual[self.rows].tocsr()
        self.absolute = abs(self.residual)
        active = np.asarray(self.absolute.sum(axis=0)).ravel() != 0
        self.columns = variables & free & active
        if not self.rows.any() or not self.columns.any():
            raise ConstraintError("no active algebraic system on the supplied mesh")
        self.tolerance = tolerance

        matrix = self.residual[:, self.columns]
        # Equilibrate the algebraic correction before solving. Scale rows using
        # the full residual, including rows with only fixed coefficients.
        self.row_scale = 1 / self.absolute.max(axis=1).toarray().ravel()
        matrix = diags(self.row_scale) @ matrix
        column_scale = abs(matrix).max(axis=0).toarray().ravel()
        self.column_scale = 1 / column_scale
        self.matrix = (matrix @ diags(self.column_scale)).tocsc()
        self.factor = None
        if self.matrix.shape[0] == self.matrix.shape[1]:
            try:
                factor = splu(self.matrix)
            except RuntimeError:
                pass  # Dependent constraints or unobservable current modes.
            else:
                pivots = abs(factor.U.diagonal())
                if min(pivots) > 1e-12 * max(pivots):
                    self.factor = factor

    def correct(self, values):
        """Return a copy; accept only corrections satisfying all free rows."""
        values = values.copy()
        rhs = -self.row_scale * (self.residual @ values)
        if self.factor is not None:
            correction = self.factor.solve(rhs)
        else:
            correction = lsmr(self.matrix, rhs, atol=1e-13, btol=1e-13)[0]
        values[self.columns] += self.column_scale * correction
        defect = self.defect(values)
        if not np.isfinite(defect) or defect > self.tolerance:
            raise ConstraintError(
                f"algebraic residual {defect:.3e} exceeds {self.tolerance:.1e}; "
                "fixed voltage traces may be incompatible or the linear solve did not converge"
            )
        return values, defect

    def defect(self, values):
        scale = 1 + self.row_scale * (self.absolute @ abs(values))
        return float(np.max(abs(self.row_scale * (self.residual @ values)) / scale))


class ObservationReconstruction:
    """Firedrake adapter. Only fields 0–2 are algebraic in the EMI drivers."""

    def __init__(self, state, time, forms):
        from firedrake import Function, assemble, derivative

        space = state.function_space()
        if space.mesh().comm.size != 1:
            raise ValueError("checkpoint reconstruction currently requires a serial process")
        self.time = time
        residual, self.boundaries = forms(state, time)
        operator = assemble(derivative(residual, state), mat_type="aij").petscmat
        indptr, indices, data = operator.getValuesCSR()
        matrix = csr_matrix((data, indices, indptr), shape=operator.getSize()).copy()

        marker = Function(space)
        for field in range(3):
            marker.sub(field).dat.data[:] = 1
        with marker.dat.vec_ro as vector:
            variables = vector.array_r != 0
        with marker.dat.vec_wo as vector:
            vector.set(1)
        for condition in self.boundaries:
            condition.zero(marker)
        with marker.dat.vec_ro as vector:
            free = vector.array_r != 0
        self.system = AlgebraicSystem(matrix, variables, free)
        self.solve_count = 0

    def __call__(self, state, time):
        """Reconstruct at the physical time on a new Function."""
        from firedrake import Function

        self.time.assign(time)
        output = Function(state.function_space(), name=state.name()).assign(state)
        for condition in self.boundaries:
            condition.apply(output)
        with output.dat.vec as vector:
            values, defect = self.system.correct(vector.array_r)
            vector.array[:] = values
        self.solve_count += 1
        return output, defect
