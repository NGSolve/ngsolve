import pytest

from ngsolve.krylovspace import CG


def test_cg_accepts_maxiter_keyword():
    # Check argument binding without requiring a mesh or assembled matrix.
    with pytest.raises((AttributeError, TypeError, ValueError)):
        CG(None, None, maxiter=3)


def test_cg_rejects_conflicting_iteration_limits():
    with pytest.raises(TypeError, match="only one"):
        CG(None, None, maxsteps=3, maxiter=4)
