import pytest
import numpy as np
import shutil

import ngsolve.bem as bem
import ngsolve.fmm as fmm
from ngsolve.fmm import FMM, SingularMLExpansion

rng = np.random.default_rng(20261112)
N, M = 300, 200
SRC = rng.random((N, 3))
TGT = rng.random((M, 3)) + [0.3, 0, 0]
NRM = rng.standard_normal((N, 3))
NRM /= np.linalg.norm(NRM, axis=1)[:, None]
Q = rng.standard_normal(N) + 1j * rng.standard_normal(N)
Q3 = rng.standard_normal((N, 3)) + 1j * rng.standard_normal((N, 3))
FMM_ARGS = dict(fmm_maxdirect=10, device="none")
KERNELS = [("laplace", None), ("helmholtz", 3.0), ("helmholtz", 3.0 + 1.0j)]


def direct(tgt, src, q, kappa=0, normals=None, gradient=False, curl=False):
    """sum_i G(x-y_i) q_i, G = exp(i kappa r)/(4 pi r); pairs with r = 0 are skipped"""
    d = tgt[:, None, :] - src[None, :, :]
    r = np.linalg.norm(d, axis=2)
    ok = r > 0
    r = np.where(ok, r, 1.0)
    G = ok * np.exp(1j * kappa * r) / (4 * np.pi * r)
    dG = ((1j * kappa * r - 1) * G / r**2)[:, :, None] * d
    if curl:
        return np.cross(dG, q[None]).sum(axis=1)
    if normals is not None:
        return -np.einsum("jik,ik->ji", dG, normals) @ q
    return np.einsum("jik,i->jk", dG, q) if gradient else G @ q


def check(u, ref, tol=1e-6):
    assert u.shape == ref.shape
    assert np.max(np.abs(u - ref)) / np.max(np.abs(ref)) < tol


@pytest.mark.parametrize("kernel, kappa", KERNELS)
def test_charges(kernel, kappa):
    q = Q.real if kernel == "laplace" else Q
    ref = direct(TGT, SRC, q, kappa or 0)
    check(FMM(SRC, TGT, kernel=kernel, kappa=kappa, **FMM_ARGS) @ q, ref.real if kernel == "laplace" else ref)


def test_dipoles_gradient_and_coincident_targets():
    op = FMM(SRC, TGT, kernel="helmholtz", kappa=3.0, source="dipoles", source_normals=NRM, **FMM_ARGS)
    check(op @ Q, direct(TGT, SRC, Q, 3.0, normals=NRM))
    op = FMM(SRC, TGT, kernel="helmholtz", kappa=3.0, target="gradient", **FMM_ARGS)
    check(op @ Q, direct(TGT, SRC, Q, 3.0, gradient=True))
    op = FMM(SRC, kernel="helmholtz", kappa=3.0, **FMM_ARGS)
    check(op @ Q, direct(SRC, SRC, Q, 3.0))


def test_components_and_curl():
    kw = dict(kernel="helmholtz", kappa=3.0, **FMM_ARGS)
    u = FMM(SRC, TGT, components=3, **kw) @ Q3
    assert u.shape == (M, 3)
    check(u, np.stack([FMM(SRC, TGT, **kw) @ Q3[:, c] for c in range(3)], axis=1), 1e-12)
    check(FMM(SRC, TGT, source="curl", components=3, **kw) @ Q3, direct(TGT, SRC, Q3, 3.0, curl=True))


def test_fp32():
    q = Q.real
    check(FMM(SRC, TGT, fp32=True, **FMM_ARGS) @ q, direct(TGT, SRC, q).real, 1e-5)


@pytest.mark.parametrize("minorder", [30, 50])
def test_fp32_gradient(minorder):
    r = np.random.default_rng(20261124)
    src = 1e-3 * r.random((3000, 3))
    tgt = 1e-3 * r.random((200, 3))
    q = r.standard_normal(3000)
    u = FMM(src, tgt, target="gradient", fp32=True, fmm_minorder=minorder, **FMM_ARGS) @ q
    assert np.all(np.isfinite(u))
    check(u, direct(tgt, src, q.astype(complex), gradient=True).real, 1e-5)


def test_fp32_dipoles():
    q = Q.real
    op = FMM(SRC, TGT, source="dipoles", source_normals=NRM, fp32=True, **FMM_ARGS)
    check(op @ q, direct(TGT, SRC, q, normals=NRM).real, 1e-5)


def test_fp32_components_and_curl():
    kw = dict(kernel="helmholtz", kappa=3.0, fp32=True, **FMM_ARGS)
    u = FMM(SRC, TGT, components=3, **kw) @ Q3
    check(u, np.stack([direct(TGT, SRC, Q3[:, c], 3.0) for c in range(3)], axis=1), 1e-5)
    check(FMM(SRC, TGT, source="curl", components=3, **kw) @ Q3, direct(TGT, SRC, Q3, 3.0, curl=True), 1e-5)


@pytest.mark.parametrize("source", ["charges", "dipoles"])
def test_fp32_helmholtz(source):
    nrm = NRM if source == "dipoles" else None
    op = FMM(SRC, TGT, kernel="helmholtz", kappa=20.0, source=source, source_normals=nrm, fp32=True, **FMM_ARGS)
    check(op @ Q, direct(TGT, SRC, Q, 20.0, normals=nrm), 1e-5)


def test_basematrix():
    op = FMM(SRC, TGT, target="gradient", **FMM_ARGS)
    assert op.shape == (3 * M, N)
    x = op.mat.CreateRowVector()
    x.FV().NumPy()[:] = Q.real
    y = op.mat.CreateColVector()
    y.data = op.mat * x
    check(y.FV().NumPy(), (op @ Q.real).ravel(), 1e-12)


@pytest.mark.parametrize("device", ["none", "cpu", "gpu"])
def test_coarse_target_leaves(device):
    if device == "cpu" and shutil.which("c++") is None:
        pytest.skip("no C++ compiler for the CPU device")
    if device == "gpu" and pytest.importorskip("ngsolve.gpu").backend == "host":
        pytest.skip("no GPU device")
    fp32 = device == "gpu"
    tol = 1e-5 if fp32 else 1e-6
    r = np.random.default_rng(20261123)
    src = 0.05 * r.standard_normal((3000, 3))
    dirs = r.standard_normal((16, 3))
    tgt = dirs / np.linalg.norm(dirs, axis=1)[:, None] * np.geomspace(0.1, 1.5, 16)[:, None]
    op = FMM(src, tgt, kernel="helmholtz", kappa=20.0, **dict(FMM_ARGS, device=device, fp32=fp32))
    # with a device, the first product records the device programs and the second replays them
    for _ in range(2):
        q = r.standard_normal(3000) + 1j * r.standard_normal(3000)
        check(op @ q, direct(tgt, src, q, 20.0), tol)
        x = op.mat.CreateColVector()
        x.FV().NumPy()[:] = q[:16]
        y = op.mat.CreateRowVector()
        y.data = op.mat.T * x
        check(y.FV().NumPy(), direct(src, tgt, q[:16], 20.0), tol)


def test_coarse_target_leaves_gradient():
    r = np.random.default_rng(20261123)
    src = 0.05 * r.standard_normal((3000, 3))
    dirs = r.standard_normal((16, 3))
    tgt = dirs / np.linalg.norm(dirs, axis=1)[:, None] * np.geomspace(0.1, 1.5, 16)[:, None]
    op = FMM(src, tgt, kernel="helmholtz", kappa=20.0, target="gradient", **FMM_ARGS)
    q = r.standard_normal(3000) + 1j * r.standard_normal(3000)
    check(op @ q, direct(tgt, src, q, 20.0, gradient=True))


def test_coarse_target_leaves_dipoles():
    r = np.random.default_rng(20261123)
    src = 0.05 * r.standard_normal((3000, 3))
    nrm = r.standard_normal((3000, 3))
    nrm /= np.linalg.norm(nrm, axis=1)[:, None]
    dirs = r.standard_normal((16, 3))
    tgt = dirs / np.linalg.norm(dirs, axis=1)[:, None] * np.geomspace(0.1, 1.5, 16)[:, None]
    op = FMM(src, tgt, kernel="helmholtz", kappa=20.0, source="dipoles", source_normals=nrm, **FMM_ARGS)
    q = r.standard_normal(3000) + 1j * r.standard_normal(3000)
    check(op @ q, direct(tgt, src, q, 20.0, normals=nrm))


def test_singular_expansion():
    mp = SingularMLExpansion((0, 0, 0), 1.0, 3.0)
    src, x = SRC - 0.5, rng.standard_normal((50, 3))
    x *= 3.5 / np.linalg.norm(x, axis=1)[:, None]
    mp.AddCharges(src, Q)
    mp.Calc()
    check(mp.Evaluate(x), direct(x, src, Q, 3.0))


def test_module_layout():
    assert bem.SingularMLExpansion is fmm.SingularMLExpansion
    assert not hasattr(bem, "FMM")
