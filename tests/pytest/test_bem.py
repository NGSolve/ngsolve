
import pytest
import numpy as np
import shutil

from netgen.occ import *
from ngsolve import *
from ngsolve.bem import *


@pytest.mark.parametrize(
    "order_source_1, order_source_2, order_target_1, order_target_2",
    [
        (80, 80, 80, 80),
        (80, 82, 79, 81),
    ],
)
def test_transform(order_source_1, order_source_2, order_target_1, order_target_2):
    box = Box((-10,-10,-10), (10,10,10))
    mesh = Mesh(OCCGeometry(box).GenerateMesh(maxh=5))

    kappa = 20
    S = SingularExpansionCF(order_source_1, kappa, (0,0,0), rad=1)
    S.AddCharge((0.3, -0.1,0.5), 1)

    dx,dy,dz = 0.1, 0.2, 0.3
    S2 = SingularExpansionCF(order_source_2, kappa, (dx,dy,dz), rad=2)
    S.Transform(S2)

    meshpnt = mesh(1,1,1)
    assert S(meshpnt) == pytest.approx(S2(meshpnt), rel=1e-10)

    R = RegularExpansionCF(order_target_1, kappa, (3,3,3), rad=2)
    S2.Transform(R)
    meshpnt = mesh(2,2,2)
    assert S(meshpnt) == pytest.approx(R(meshpnt), rel=1e-10)
    
    R2 = RegularExpansionCF(order_target_2, kappa, (3+dx,3+dy,3+dz), rad=1)
    R.Transform(R2)
    meshpnt = mesh(3,3,3)
    assert S(meshpnt) == pytest.approx(R2(meshpnt), rel=1e-10)


def test_singularmltransform():
    box = Box((-10,-10,-10), (10,10,10))
    mesh = Mesh(OCCGeometry(box).GenerateMesh(maxh=5))

    kappa = 0.01
    order = 20
    S = SingularMLExpansionCF((0,0,0), r=1, kappa=kappa)
    num = 200
    for i in range(num):
        z = i/num
        S.expansion.AddCharge((0.1, 0, z), 1/num)

    val1 = S(mesh(1,1,4))
    S.expansion.Calc()
    val2 = S(mesh(1,1,4))

    assert val1 == pytest.approx(val2)


def _helmholtz_kernel(p, y, kappa):
    """G(p-y) = exp(i kappa r)/(4 pi r) and its gradient in p, for all pairs of rows of p and y"""
    d = p[:, None, :] - y[None, :, :]
    r = np.linalg.norm(d, axis=2)
    G = np.exp(1j * kappa * r) / (4 * np.pi * r)
    return G, ((1j * kappa * r - 1) * G / r**2)[:, :, None] * d


@pytest.mark.parametrize("kappa, order", [(1e-16, 30), (20, 60)])
def test_single_expansion_sources(kappa, order):
    # the source positions are relative to the centre of the expansion, the evaluation subtracts the centre
    mesh = Mesh(OCCGeometry(Box((-10, -10, -10), (10, 10, 10))).GenerateMesh(maxh=5))
    rng = np.random.default_rng(20261201)
    center = np.array([0.3, -0.2, 0.1])
    x = rng.random((6, 3)) - 0.5
    d = rng.standard_normal((6, 3))
    c = rng.standard_normal(6) + 1j * rng.standard_normal(6)
    p = rng.standard_normal((40, 3))
    p = center + p / np.linalg.norm(p, axis=1)[:, None] * np.linspace(3, 5, 40)[:, None]
    pnts = mesh(p[:, 0], p[:, 1], p[:, 2])

    def check(cf, ref):
        u = np.array(cf(pnts)).reshape(ref.shape)
        assert np.max(np.abs(u - ref)) / np.max(np.abs(ref)) < 1e-10

    G, dG = _helmholtz_kernel(p, center + x, kappa)
    S = SingularExpansionCF(order, kappa, tuple(center))
    for xi, ci in zip(x, c):
        S.AddCharge(tuple(xi), ci)
    check(S, G @ c)

    S = SingularExpansionCF(order, kappa, tuple(center))
    for xi, di, ci in zip(x, d, c):
        S.AddDipole(tuple(xi), tuple(di), ci)
    check(S, np.einsum("jik,ik->ji", dG, d) @ c)

    # a current j from sp to ep: dipoles at its num midpoints, the field sum grad G x j (ep-sp)/num
    sp = rng.random((4, 3)) - 0.5
    t = rng.standard_normal((4, 3))
    ep = sp + 0.3 * t / np.linalg.norm(t, axis=1)[:, None]
    j = rng.standard_normal(4) + 1j * rng.standard_normal(4)
    num = 7
    B = BiotSavartCF(order, kappa, tuple(center))
    for a, b, ji in zip(sp, ep, j):
        B.AddCurrent(tuple(a), tuple(b), ji, num=num)
    y = sp[:, None] + ((np.arange(num) + 0.5) / num)[:, None] * (ep - sp)[:, None]
    _, dG = _helmholtz_kernel(p, center + y.reshape(-1, 3), kappa)
    q = np.repeat(j[:, None] * (ep - sp) / num, num, axis=0)
    check(B, np.cross(dG, q[None]).sum(axis=1))


def _sphere_mesh(maxh=0.25):
    sphere = Sphere((0, 0, 0), 1)
    return Mesh(OCCGeometry(sphere).GenerateMesh(maxh=maxh)).Curve(1)


@pytest.mark.parametrize("operator_name", ["LaplaceSL", "HelmholtzSL"])
def test_volume_sl_direct_and_fmm_match(operator_name):
    mesh = Mesh(unit_cube.GenerateMesh(maxh=2))
    is_helmholtz = operator_name == "HelmholtzSL"
    fes = L2(mesh, order=0, complex=is_helmholtz)
    u, v = fes.TnT()
    dxi = dx(bonus_intorder=2)

    if is_helmholtz:
        direct = HelmholtzSL(u * dxi, 1.2 + 0.3j, use_fmm=False) * v * dxi
        fast = HelmholtzSL(u * dxi, 1.2 + 0.3j, use_fmm=True) * v * dxi
    else:
        direct = LaplaceSL(u * dxi, use_fmm=False) * v * dxi
        fast = LaplaceSL(u * dxi, use_fmm=True) * v * dxi

    mat_direct = np.asarray(direct.mat.ToDense())
    mat_fast = np.asarray(fast.mat.ToDense())

    assert np.all(np.isfinite(mat_direct))
    np.testing.assert_allclose(mat_fast, mat_direct, rtol=1e-8, atol=1e-11)

    if is_helmholtz:
        ids = np.asarray([0, 3, 7], dtype=np.int32)
        submatrix = np.asarray(direct.CalcSubMatrix(ids, ids))
        np.testing.assert_allclose(
            submatrix, mat_direct[np.ix_(ids, ids)], rtol=1e-10, atol=1e-12
        )


def _fmm_test_mesh(geometry):
    if geometry == "sphere":
        return _sphere_mesh(maxh=0.25)
    if geometry == "box":
        box = Box((-1, -1, -1), (1, 1, 1))
        return Mesh(OCCGeometry(box).GenerateMesh(maxh=0.4)).Curve(1)
    if geometry == "quad_sphere":
        sp = Glue(Sphere((0, 0, 0), 1).faces)
        return Mesh(OCCGeometry(sp).GenerateMesh(maxh=0.25, quad_dominated=True)).Curve(3)
    raise ValueError(geometry)


def test_laplace_sl_calc_submatrix_matches_dense():
    mesh = _sphere_mesh(maxh=0.4)
    fes = SurfaceL2(mesh, order=1, complex=True)
    u, v = fes.TnT()

    op = LaplaceSL(u * ds) * v * ds

    rows = np.asarray([0, 5, 10, 15], dtype=np.int32)
    cols = np.asarray(
        [fes.ndof - 20, fes.ndof - 15, fes.ndof - 10, fes.ndof - 5],
        dtype=np.int32,
    )
    with TaskManager():
        mat = op.mat
        dense = np.asarray(mat.ToDense())

    submatrix = np.asarray(op.CalcSubMatrix(rows, cols))
    reference = dense[np.ix_(rows, cols)]

    assert submatrix.shape == (len(rows), len(cols))
    assert np.all(np.isfinite(submatrix))
    np.testing.assert_allclose(submatrix, reference, rtol=1e-8, atol=1e-10)

    all_ids = np.arange(fes.ndof, dtype=np.int32)
    for rows, cols in [(all_ids[:40:2], all_ids[1:40:3]), (all_ids[20::-1], all_ids[:10:-1])]:
        submatrix = np.asarray(op.CalcSubMatrix(rows, cols))
        np.testing.assert_allclose(submatrix, dense[np.ix_(rows, cols)], rtol=1e-8, atol=1e-10)


def _maxwell_sl(u, v, kappa, **kwargs):
    return kappa * HelmholtzSL(
        u.Trace() * ds, kappa, **kwargs
    ) * v.Trace() * ds - 1 / kappa * HelmholtzSL(
        div(u.Trace()) * ds, kappa, **kwargs
    ) * div(v.Trace()) * ds


def _fmm_direct_operators(operator_name, mesh, kappa=1.5, order=20, fmm_options=None):
    fmm_kwargs = {"use_fmm": True, "fmm_minorder": order}
    if fmm_options:
        fmm_kwargs.update(fmm_options)

    if operator_name in (
        "LaplaceSL",
        "LaplaceDL",
        "HelmholtzSL",
        "HelmholtzDL",
        "HelmholtzCF",
    ):
        fes = SurfaceL2(mesh, order=1, complex=True)
        u, v = fes.TnT()
        if operator_name == "LaplaceSL":
            return (
                LaplaceSL(u * ds, **fmm_kwargs) * v * ds,
                LaplaceSL(u * ds, use_fmm=False) * v * ds,
            )
        if operator_name == "LaplaceDL":
            return (
                LaplaceDL(u * ds, **fmm_kwargs) * v * ds,
                LaplaceDL(u * ds, use_fmm=False) * v * ds,
            )
        if operator_name == "HelmholtzSL":
            return (
                HelmholtzSL(u * ds, kappa, **fmm_kwargs) * v * ds,
                HelmholtzSL(u * ds, kappa, use_fmm=False) * v * ds,
            )
        if operator_name == "HelmholtzDL":
            return (
                HelmholtzDL(u * ds, kappa, **fmm_kwargs) * v * ds,
                HelmholtzDL(u * ds, kappa, use_fmm=False) * v * ds,
            )
        return (
            HelmholtzCF(u * ds, kappa, **fmm_kwargs) * v * ds,
            HelmholtzCF(u * ds, kappa, use_fmm=False) * v * ds,
        )

    if operator_name == "LameSL":
        fes = VectorH1(mesh, order=1)
        u, v = fes.TnT()
        return (
            LameSL(u * ds, E=2.0, nu=0.25, **fmm_kwargs) * v * ds,
            LameSL(u * ds, E=2.0, nu=0.25, use_fmm=False) * v * ds,
        )

    if operator_name == "MaxwellSL":
        hdiv = HDivSurface(mesh, order=1, complex=True)
        u, v = hdiv.TnT()
        return (
            _maxwell_sl(u, v, kappa, **fmm_kwargs),
            _maxwell_sl(u, v, kappa, use_fmm=False),
        )

    if operator_name == "MaxwellDL":
        hdiv = HDivSurface(mesh, order=1, complex=True)
        hcurl = HCurl(mesh, order=1, complex=True)
        u = hcurl.TrialFunction()
        v = hdiv.TestFunction()
        return (
            MaxwellDL(
                u.Operator("rotated_trace") * ds, kappa, **fmm_kwargs
            ) * v.Trace() * ds,
            MaxwellDL(
                u.Operator("rotated_trace") * ds, kappa, use_fmm=False
            ) * v.Trace() * ds,
        )

    raise ValueError(operator_name)

_fmm_operator_cases = [
    ("LaplaceSL", 1.5),
    ("LaplaceDL", 1.5),
    ("HelmholtzSL", 1.5),
    ("HelmholtzSL", 7.5 + 10j),
    ("HelmholtzDL", 1.5),
    ("HelmholtzDL", 7.5 + 10j),
    ("HelmholtzCF", 1.5),
    ("HelmholtzCF", 1.0 + 5.0j),
    ("LameSL", 1.5),
    ("MaxwellSL", 1.5),
    ("MaxwellDL", 1.5),
]

_fmm_matrix_action_cases = [
    (operator_name, kappa, 30, geometry)
    for operator_name, kappa in _fmm_operator_cases
    for geometry in ["sphere", "box", "quad_sphere"]
] + [
    (operator_name, kappa, 50, "sphere")
    for operator_name, kappa in [
        ("HelmholtzSL", 7.5 + 10j),
        ("HelmholtzDL", 7.5 + 10j),
        ("HelmholtzCF", 1.0 + 5.0j),
    ]
]


@pytest.mark.parametrize("operator_name, kappa, order, geometry", _fmm_matrix_action_cases)
def test_fmm_and_direct_matrix_action(operator_name, geometry, kappa, order):
    mesh = _fmm_test_mesh(geometry)
    op_fmm, op_direct = _fmm_direct_operators(operator_name, mesh, kappa, order)

    with TaskManager():
        mat_fmm = op_fmm.mat
        mat_direct = op_direct.mat

    x = mat_fmm.CreateRowVector()
    x.FV().NumPy()[:] = np.linspace(0.25, 1.25, mat_fmm.width)
    y_fmm = mat_fmm.CreateColVector()
    y_direct = mat_direct.CreateColVector()
    y_fmm.data = mat_fmm * x
    y_direct.data = mat_direct * x

    diff = y_fmm.FV().NumPy() - y_direct.FV().NumPy()
    relerr = np.linalg.norm(diff) / np.linalg.norm(y_direct.FV().NumPy())
    tol = 1e-7 if operator_name == "MaxwellDL" and geometry == "quad_sphere" else 1e-8
    assert relerr < tol


@pytest.mark.parametrize(
    "operator_name, kappa, order, maxdirect",
    [
        ("LaplaceSL", 1.5, 20, 5),
        ("LaplaceDL", 1.5, 20, 5),
        ("HelmholtzSL", 1.5, 20, 5),
        ("HelmholtzDL", 1.5, 20, 5),
        ("HelmholtzCF", 8.0, 20, 5),
        ("MaxwellDL", 1.5, 20, 5),
        ("LameSL", 1.5, 20, 5),
        ("HelmholtzCF", 100.0, 20, 25),
    ] + [
        (operator_name, kappa, 30, 25)
        for operator_name, kappa in [
            ("HelmholtzSL", 1.5),
            ("HelmholtzDL", 1.5),
            ("MaxwellDL", 1.5),
            ("HelmholtzSL", 7.5 + 10j),
            ("HelmholtzDL", 7.5 + 10j),
            ("HelmholtzCF", 1.0 + 5.0j),
        ]
    ],
)
def test_fp32_fmm_matches_fp64_far_field(operator_name, kappa, order, maxdirect):
    mesh = _sphere_mesh(maxh=0.4)

    with TaskManager():
        op64, _ = _fmm_direct_operators(
            operator_name, mesh, kappa, order=order,
            fmm_options={"fmm_maxdirect": maxdirect},
        )
        op32, _ = _fmm_direct_operators(
            operator_name, mesh, kappa, order=order,
            fmm_options={"fmm_maxdirect": maxdirect, "fp32": True},
        )

    info64 = op64.GetFMMInfo()
    info32 = op32.GetFMMInfo()
    assert info32["total_multipole_coefficients"] == info64["total_multipole_coefficients"]
    assert info32["multipole_memory_mb"] == pytest.approx(0.5 * info64["multipole_memory_mb"])
    assert info32["num_s2r"] > 0
    assert info32["direct_fallback_fraction"] < 1.0

    vec = op64.mat.CreateRowVector()
    expected_dtype = np.float64 if operator_name == "LameSL" else np.complex128
    assert vec.FV().NumPy().dtype == expected_dtype
    values = np.linspace(0.25, 1.25, op64.mat.width)
    vec.FV().NumPy()[:] = values
    if np.iscomplexobj(vec.FV().NumPy()):
        vec.FV().NumPy()[:] += 0.2j * values[::-1]
    out64 = op64.mat.CreateColVector()
    out32 = op32.mat.CreateColVector()
    with TaskManager():
        out64.data = op64.mat * vec
        out32.data = op32.mat * vec

    diff = out32.FV().NumPy() - out64.FV().NumPy()
    assert np.all(np.isfinite(out32.FV().NumPy()))
    relerr = np.linalg.norm(diff) / np.linalg.norm(out64.FV().NumPy())
    assert relerr < 1e-5

    reference32 = out32.FV().NumPy().copy()
    for _ in range(3):
        repeated = op32.mat.CreateColVector()
        with TaskManager():
            repeated.data = op32.mat * vec
        repeat_diff = repeated.FV().NumPy() - reference32
        repeat_relerr = np.linalg.norm(repeat_diff) / np.linalg.norm(reference32)
        assert repeat_relerr < 1e-5


def test_fp32_potential_screen_matches_fp64():
    # fp32 S->R from the sphere to the smaller screen boxes needs the balanced ShiftZ scaling
    kappa = 20
    screen = WorkPlane(Axes((0, 0, 0), Z, X)).RectangleC(4, 4).Face()
    sphere = Fuse(Sphere((0, 0, 0), 1.5).faces)
    screen.faces.name = "screen"
    sphere.faces.name = "sphere"
    mesh = Compound([screen, sphere]).GenerateMesh(maxh=0.6).Curve(1)
    fes = Compress(SurfaceL2(mesh, order=1, complex=True, definedon=mesh.Boundaries("sphere")))
    u = fes.TrialFunction()
    gf = GridFunction(fes)
    gf.vec.SetRandom(3)
    target = mesh.Boundaries("screen")

    with TaskManager():
        pot64, pot32 = [
            (
                kappa * HelmholtzSL(u * ds, kappa, **options)
                + 1j * HelmholtzDL(u * ds, kappa, **options)
            )(gf, target)
            for options in ({}, {"fp32": True})
        ]
        err2 = Integrate(Norm(pot32 - pot64) ** 2, mesh, definedon=target)
        ref2 = Integrate(Norm(pot64) ** 2, mesh, definedon=target)
    assert np.sqrt(err2 / ref2) < 5e-6


@pytest.mark.parametrize("operator_name", ["LaplaceSL", "HelmholtzSL"])
def test_potential_operator_local_expansion_matches_direct_potential(operator_name):
    mesh = _sphere_mesh()
    fes = SurfaceL2(mesh, order=1, complex=operator_name == "HelmholtzSL")
    u = fes.TrialFunction()
    gfu = GridFunction(fes)
    gfu.vec.FV().NumPy()[:] = np.linspace(1, 2, fes.ndof)
    if operator_name == "LaplaceSL":
        potop = LaplaceSL(u * ds)
    else:
        potop = HelmholtzSL(u * ds, kappa=1.5)

    screen = WorkPlane(Axes((3, 0, 0), Y, Z)).RectangleC(0.5, 0.5).Face()
    screen.faces.name = "screen"
    target_mesh = Mesh(OCCGeometry(screen).GenerateMesh(maxh=0.4)).Curve(1)
    target_boundary = target_mesh.Boundaries("screen")

    direct = potop(gfu)
    local = potop(gfu, target_boundary)

    error = Integrate(local - direct, target_mesh, definedon=target_boundary)
    assert abs(error) < 1e-12


@pytest.mark.parametrize("local_expansion", [False, True])
def test_real_potential_in_complex_expression(local_expansion):
    mesh = _sphere_mesh(maxh=0.5)
    fes = SurfaceL2(mesh, order=1)
    u = fes.TrialFunction()
    gfu = GridFunction(fes)
    gfu.vec.FV().NumPy()[:] = np.linspace(1, 2, fes.ndof)

    screen = WorkPlane(Axes((3, 0, 0), Y, Z)).RectangleC(0.5, 0.5).Face()
    screen.faces.name = "screen"
    target_mesh = Mesh(OCCGeometry(screen).GenerateMesh(maxh=0.4)).Curve(1)
    target_boundary = target_mesh.Boundaries("screen")
    args = (gfu, target_boundary) if local_expansion else (gfu,)

    def integrate(cf):
        return Integrate(cf, target_mesh, definedon=target_boundary)

    laplace = LaplaceSL(u * ds)(*args)
    helmholtz = HelmholtzSL(u * ds, kappa=1.5)(*args)
    reference = integrate(laplace)
    assert abs(reference) > 1e-2
    assert abs(integrate(1j * laplace) - 1j * reference) < 1e-14
    assert abs(integrate(helmholtz - laplace) - (integrate(helmholtz) - reference)) < 1e-14


def test_potential_local_expansion_with_factor_on_compound_space():
    mesh = _sphere_mesh(maxh=0.5)
    fes = SurfaceL2(mesh, order=1) * SurfaceL2(mesh, order=1)
    u0, u1 = fes.TrialFunction()
    gfu = GridFunction(fes)
    gfu.vec.FV().NumPy()[:] = np.linspace(1, 2, fes.ndof)

    screen = WorkPlane(Axes((3, 0, 0), Y, Z)).RectangleC(0.5, 0.5).Face()
    screen.faces.name = "screen"
    target_mesh = Mesh(OCCGeometry(screen).GenerateMesh(maxh=0.4)).Curve(1)
    target_boundary = target_mesh.Boundaries("screen")

    reference = Integrate(LaplaceSL(u1 * ds)(gfu, target_boundary), target_mesh, definedon=target_boundary)
    scaled = Integrate(LaplaceSL(2 * u1 * ds)(gfu, target_boundary), target_mesh, definedon=target_boundary)
    assert abs(scaled - 2 * reference) < 1e-10 * abs(reference)


@pytest.mark.parametrize(
    "operator_name, kappa, tol",
    [
        ("HelmholtzDL", 1.5, 2e-6),
        ("HelmholtzDL", 1e-14, 2e-6),
        ("LaplaceSL", None, 1e-7),
    ],
)
def test_dl_grad_potential_local_expansion_matches_direct_potential(operator_name, kappa, tol):
    mesh = _sphere_mesh()
    fes = H1(mesh, order=1, complex=operator_name == "HelmholtzDL")
    u = fes.TrialFunction()
    gfu = GridFunction(fes)
    gfu.Set(x + 0.5 * y * z + 0.3)
    if operator_name == "HelmholtzDL":
        potop = grad(HelmholtzDL(u * ds, kappa=kappa))
    else:
        potop = grad(LaplaceSL(u * ds))

    target_mesh = Mesh(OCCGeometry(Sphere((0, 0, 0), 1.25)).GenerateMesh(maxh=0.35)).Curve(1)
    target_boundary = target_mesh.Boundaries(".*")

    with TaskManager():
        direct = potop(gfu)
        local = potop(gfu, target_boundary)
        diff = local - direct
        err2 = Integrate(InnerProduct(diff, diff), target_mesh, definedon=target_boundary).real
        ref2 = Integrate(InnerProduct(direct, direct), target_mesh, definedon=target_boundary).real
    assert np.sqrt(err2 / ref2) < tol


def _lame_sl_unit_sphere_potential(density, E, nu):
    mesh = Mesh(OCCGeometry(Sphere((0, 0, 0), 1)).GenerateMesh(maxh=0.3)).Curve(4)
    fes = VectorValued(SurfaceL2(mesh, order=2, dual_mapping=False))
    gf = GridFunction(fes)
    gf.Set(CF(density), definedon=mesh.Boundaries(".*"))
    return LameSL(fes.TrialFunction() * ds, E=E, nu=nu)(gf)


def _unit_directions(n=20):
    dirs = np.random.default_rng(1).standard_normal((n, 3))
    return dirs / np.linalg.norm(dirs, axis=1)[:, None]


def test_lame_sl_potential_compressible_near_surface():
    # Inside the unit sphere int_S dS/(4 pi r) = 1 and int_S d d^T/(4 pi r^3) dS = I/3, so a constant
    # density t gives the constant field alpha (3 - 4 nu + 1/3) t with alpha = (1+nu) / (2 E (1-nu)).
    E, nu = 1.0, 0.25
    t = np.array([0.3, -1.0, 0.5])
    pot = _lame_sl_unit_sphere_potential(tuple(t), E=E, nu=nu)
    exact = (1 + nu) / (2 * E * (1 - nu)) * (3 - 4 * nu + 1 / 3) * t
    for rad, tol in ((0.5, 1e-5), (0.97, 2e-4), (0.997, 2e-4)):
        for p in rad * _unit_directions():
            assert np.linalg.norm(np.array(pot(tuple(p))) - exact) < tol * np.linalg.norm(exact)


def _kelvin_solution(E, nu, pole):
    # displacement of the point force e_x at the pole and its traction sigma(u) n; lambda div(u) has a finite
    # limit for nu -> 1/2, the Stokes pressure -d_x / (4 pi r^3)
    mu = E / (2 * (1 + nu))
    d = CF((x, y, z)) - CF(pole)
    r = Norm(d)
    u0 = (1 + nu) / ((1 - nu) * 8 * pi * E) * ((3 - 4 * nu) * CF((1, 0, 0)) / r + d * d[0] / r**3)
    grad_u0 = CF((u0.Diff(x), u0.Diff(y), u0.Diff(z))).Reshape((3, 3)).trans
    n = specialcf.normal(3)
    t0 = -nu / (4 * pi * (1 - nu)) * d[0] / r**3 * n + mu * (grad_u0 + grad_u0.trans) * n
    return u0, t0


@pytest.mark.parametrize("E, nu", [(210.0, 0.2), (2.1, 0.5)])
def test_lame_dl_representation_formula(E, nu):
    # u = LameSL(t) - LameDL(u) inside the unit sphere; nu = 1/2, E = 3 mu is Stokes
    pole = (2, 1.5, 1.8)
    u0, t0 = _kelvin_solution(E, nu, pole)
    mesh = Mesh(OCCGeometry(Glue(Sphere((0, 0, 0), 1).faces)).GenerateMesh(maxh=0.4)).Curve(4)
    fes_t = VectorValued(SurfaceL2(mesh, order=2, dual_mapping=False))
    fes_u = VectorH1(mesh, order=3)
    gt = GridFunction(fes_t)
    gt.Set(t0, definedon=mesh.Boundaries(".*"), bonus_intorder=4)
    gu = GridFunction(fes_u)
    gu.Set(u0, definedon=mesh.Boundaries(".*"))
    dsi = ds(bonus_intorder=4)
    sl = LameSL(fes_t.TrialFunction() * dsi, E, nu)
    dl = LameDL(fes_u.TrialFunction() * dsi, E, nu)

    screen = WorkPlane(Axes((0, 0, 0), Z, X)).RectangleC(0.8, 0.8).Face()
    screen.faces.name = "screen"
    target_mesh = Mesh(OCCGeometry(screen).GenerateMesh(maxh=0.3))
    target = target_mesh.Boundaries("screen")

    with TaskManager():
        direct_sl, direct_dl = sl(gt), dl(gu)
        for p in [(0, 0, 0), (0.3, 0.2, -0.4), (-0.5, 0.1, 0.2), (0.1, -0.6, 0.5)]:
            dist = np.array(p) - np.array(pole)
            r = np.linalg.norm(dist)
            exact = (1 + nu) / ((1 - nu) * 8 * np.pi * E) * ((3 - 4 * nu) * np.array([1.0, 0, 0]) / r + dist * dist[0] / r**3)
            value = np.array(direct_sl(p)) - np.array(direct_dl(p))
            assert np.linalg.norm(value - exact) < 1e-5 * np.linalg.norm(exact)

        direct = direct_sl - direct_dl
        local = sl(gt, target) - dl(gu, target)
        err2 = Integrate(InnerProduct(local - direct, local - direct), target_mesh, definedon=target)
        ref2 = Integrate(InnerProduct(u0, u0), target_mesh, definedon=target)
    assert np.sqrt(err2 / ref2) < 1e-7


def test_lame_dl_rejects_unsupported_trial_functions():
    mesh = _sphere_mesh(maxh=0.5)
    u = VectorH1(mesh, order=1).TrialFunction()
    n = specialcf.normal(3)
    g = Grad(u).Trace()
    for term, message in [
        (u * ds + u * ds, "need one integral"),
        (u * dx, "need boundary integral"),
        (2 * u * ds, "trial function itself"),
        ((g.trans * n - Trace(g) * n) * ds, "trial function itself"),
        (H1(mesh, order=1).TrialFunction() * ds, "only dim=3"),
        (VectorH1(mesh, order=1, complex=True).TrialFunction() * ds, "only real"),
        (VectorValued(SurfaceL2(mesh, order=1)).TrialFunction() * ds, "continuous trial space"),
        (VectorL2(mesh, order=1).TrialFunction() * ds, "continuous trial space"),
        (VectorFacetFESpace(mesh, order=1).TrialFunction() * ds, "continuous trial space"),
    ]:
        with pytest.raises(Exception, match=message):
            LameDL(term, 1.0, 0.3)


# Same setup as:
# https://github.com/Weggler/docu-ngsbem/blob/main/convergence_timing/Laplace_DtN_Convergence.py
def test_laplace_dtn_cg_solve_converges_to_docu_fundamental_solution():
    exact = 1 / sqrt((x - 1) ** 2 + (y - 1) ** 2 + (z - 1) ** 2)
    exact_grad = CF((exact.Diff(x), exact.Diff(y), exact.Diff(z)))
    exact_neumann = exact_grad * specialcf.normal(3)
    errors = []
    iterations = []

    for maxh in [0.45, 0.35, 0.28]:
        sphere = Sphere((0, 0, 0), 1)
        mesh = Mesh(OCCGeometry(sphere).GenerateMesh(maxh=maxh))
        order = 2
        fes_l2 = SurfaceL2(mesh, order=order - 1, dual_mapping=True)
        u, v = fes_l2.TnT()
        fes_h1 = H1(mesh, order=order)
        u_h1, v_h1 = fes_h1.TnT()
        dirichlet = GridFunction(fes_h1)
        dirichlet.Interpolate(exact)
        neumann = GridFunction(fes_l2)

        with TaskManager():
            pre = BilinearForm(u * v * ds, diagonal=True).Assemble().mat.Inverse()
            op = LaplaceSL(u * ds) * v * ds
            mass = BilinearForm(u_h1 * v * ds).Assemble()
            double_layer = LaplaceDL(u_h1 * ds) * v * ds
            rhs = ((0.5 * mass.mat + double_layer.mat) * dirichlet.vec).Evaluate()
            inv = solvers.CGSolver(op.mat, pre, tol=1e-10, maxiter=200, printrates=False)
            neumann.vec.data = inv * rhs

        error = sqrt(
            Integrate((exact_neumann - neumann) ** 2, mesh.Boundaries(".*"), BND)
        )
        errors.append(float(error))
        iterations.append(inv.iterations)

    assert errors[2] < errors[1] < errors[0]
    assert 0 < max(iterations) < 80


@pytest.mark.parametrize("device", ["cpu", "gpu"])
@pytest.mark.parametrize("operator_name", ["HelmholtzCF", "HelmholtzDL", "MaxwellDL"])
def test_fp32_device_fmm_matches_fp64(operator_name, device):
    if device == "cpu" and shutil.which("c++") is None:
        pytest.skip("no C++ compiler for the CPU device")
    if device == "gpu" and pytest.importorskip("ngsolve.gpu").backend == "host":
        pytest.skip("no GPU device")
    mesh = _sphere_mesh(maxh=0.4)

    def fast_path_time():
        return {t["name"]: t["time"] for t in Timers()}.get("fmm device matvec", 0)

    with TaskManager():
        mat64, mat32 = [
            _fmm_direct_operators(operator_name, mesh, 8 + 1j, fmm_options=options)[0].mat
            for options in ({"device": "none"}, {"fp32": True, "device": device})
        ]
        products = [(mat64, mat32, mat64.CreateRowVector())]
        if operator_name == "HelmholtzDL":
            # the transposed product evaluates normal derivatives (device gradients)
            products.append((mat64.T, mat32.T, mat64.CreateColVector()))
        for m64, m32, v in products:
            # matvec 1 records the device programs, matvec 2 replays them on new input without host trees
            for fast, seed in ((False, 1), (True, 2)):
                v.SetRandom(seed)
                y64 = (m64 * v).Evaluate()
                t = fast_path_time()
                y32 = (m32 * v).Evaluate()
                assert (fast_path_time() > t) == fast
                assert Norm(y32 - y64) / Norm(y64) < 2e-6
