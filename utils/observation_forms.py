"""Algebraic equations of the circular-cell experiment on a checkpoint mesh."""

from firedrake import DirichletBC, TestFunctions, cos, dS, dx, exp, grad, inner, ln, sin, split


def circular(state, time):
    """Algebraic part of exp1; the differential membrane voltage is given."""
    ue, ui, current, voltage = split(state)
    pe, pi, _, pv = TestFunctions(state.function_space())
    residual = (
        inner(grad(ue), grad(pe)) * dx(1) - (current * pe)("-") * dS(3)
        + inner(grad(ui), grad(pi)) * dx(3) + (current * pi)("-") * dS(3)
        + ((ui - ue - voltage) * pv)("-") * dS(3)
    )
    space = state.function_space()
    boundaries = [
        DirichletBC(space.sub(0), 3 * exp(-time) * time * cos(time**2) * ln(4), [2]),
        DirichletBC(space.sub(1), exp(-time) * (6 - sin(time**2)) / 2, [4]),
    ]
    return residual, boundaries
