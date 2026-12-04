import pytest
from ngsolve import *

def test_vector():
    n = 10
    a = Vector(n)
    assert len(a) == n
    for i in range(n):
        a[i] = i
    assert list(a) == list(range(n))
    assert list(a-a) == [0]*n

    b = Vector(n)
    b[:] = 42
    b[1:8:3] = 99

    assert list(b)== ([42,99,42]*3)+[42]

def test_vector_numpy():
    try:
        import numpy
    except:
        pytest.skip("could not import numpy")
    n = 10
    a = Vector(n)
    for i in range(len(a)):
        a[i] = i

    v = a.NumPy()
    v[0] = 234
    assert a[0] == 234
    a[1] = 100
    assert v[1] == 100

    assert list(v) == list(a)

    c = Vector(n, True)
    c[0] = 1j
    d = c.NumPy()
    assert d[0] == c[0]
    d[1] = 1+3j
    assert d[1] == c[1]

def test_numpy_scalars():
    np = pytest.importorskip("numpy")
    for z in [np.float64(2), np.float32(2), np.int64(2)]:
        a = Vector(3)
        a[:] = z
        assert list(a) == [2]*3
    z = np.complex128(1+2j)
    c = Vector(3, True)
    c[:] = z
    assert list(c) == [z]*3
    with pytest.raises(TypeError):
        Vector(3)[:] = z

    from netgen.geom2d import unit_square
    mesh = Mesh(unit_square.GenerateMesh(maxh=0.5))
    gf = GridFunction(H1(mesh, complex=True))
    for z in [np.complex128(1+2j), np.complex64(1+2j)]:
        gf.vec[:] = z
        assert gf.vec[0] == z
        w = gf.vec.CreateVector()
        w.data = z * gf.vec
        assert abs(w[0] - z*z) < 1e-6
        gf.Set(z)
        assert abs(gf(mesh(0.5, 0.5)) - z) < 1e-6
        assert abs(CF(z)(mesh(0.5, 0.5)) - z) < 1e-6
