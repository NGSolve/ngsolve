import pytest
from ngsolve import *
from netgen.geom2d import unit_square
from netgen.csg import unit_cube
import numpy as np

def test_matrix():
    n = 10
    m = 15
    a = Matrix(n,m)
    assert a.Height() == n
    assert a.h == n
    assert a.Width() == m
    assert a.w == m

    a[:] = 99
    a[5,:] = 55
    a[2,4] = 1
    assert a[1,2] == 99
    assert a[2,4] == 1
    assert a[5,4] == 55
    a[:,3] = 33
    assert a[2,3] == 33

def test_matrix_numpy():
    try:
        import numpy
    except:
        pytest.skip("could not import numpy")
    n = 10
    m = 15
    a = Matrix(n,m)
    assert a.Height() == n
    assert a.h == n
    assert a.Width() == m
    assert a.w == m

    a[:] = 99
    a[2,4] = 1
    assert a[1,2] == 99
    assert a[2,4] == 1

    b = a.NumPy()
    assert b[1,2] == 99
    b[1,2] = 40
    assert a[1,2] == 40
    a[1,2] = 20
    assert b[1,2] == 20

    c = Matrix(n, m, True)
    c[0,1] = 1j
    d = c.NumPy()
    assert d[0,1] == c[0,1]
    d[0,1] = 1+3j
    assert d[0,1] == c[0,1]

def test_sparsematrix_access():
    reference_values = [
            0.004820065534967336,
            0.3333333333332501+0j,
            0.0002480226944690391,
            0.016666666666666604+0j]

#     mesh = unit_square.GenerateMesh(maxh=0.2)
#     mesh.Save("square.vol.gz")
#     mesh = Mesh(mesh)
    mesh = Mesh("square.vol.gz")
    fes = H1(mesh,dim=2)
    u,v = fes.TrialFunction(), fes.TestFunction()
    a = BilinearForm(fes)
    a += SymbolicBFI(InnerProduct(u,v))
    a.Assemble()
    x = reference_values[0]
    assert np.linalg.norm(np.array(a.mat[1,1]) - np.array([[x,0],[0,x]])) < 1e-8

    fes = HCurl(mesh,dim=2,complex=True)
    u,v = fes.TrialFunction(), fes.TestFunction()
    a = BilinearForm(fes)
    a += SymbolicBFI(InnerProduct(u,v))
    a.Assemble()
    assert abs(a.mat[1,1][0,0] - reference_values[1]) < 1e-8

#     mesh = unit_cube.GenerateMesh(maxh=0.2)
#     mesh.Save("cube.vol.gz")
#     mesh = Mesh(mesh)
    mesh = Mesh("cube.vol.gz")
    fes = H1(mesh,dim=3)
    u,v = fes.TrialFunction(), fes.TestFunction()
    a = BilinearForm(fes)
    a += SymbolicBFI(InnerProduct(u,v))
    a.Assemble()
    x = reference_values[2]
    assert np.linalg.norm(np.array(a.mat[1,1]) - np.array([[x,0.,0.],[0.,x,0.],[0.,0.,x]])) < 1e-8

    fes = HCurl(mesh,dim=3,complex=True)
    u,v = fes.TrialFunction(), fes.TestFunction()
    a = BilinearForm(fes)
    a += SymbolicBFI(InnerProduct(u,v))
    a.Assemble()
    assert abs(a.mat[1,1][0,0] - (reference_values[3])) < 1e-8

def test_condense_large_entries():
    fes = H1(Mesh(unit_square.GenerateMesh(maxh=1)), order=8)
    u, v = fes.TnT()
    val = []
    for scale in (1, 1e20):
        a = BilinearForm(scale*(grad(u)*grad(v)+u*v)*dx, condense=True, keep_internal=False).Assemble()
        val.append(a.mat.AsVector().FV().NumPy()/scale)
    assert np.abs(val[1]-val[0]).max() < 1e-10*np.abs(val[0]).max()


if __name__ == "__main__":
    test_matrix()
    test_matrix_numpy()
    test_sparsematrix_access()
