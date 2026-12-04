// usage: node test_wheels.js <package index url>
// installs netgen-mesher and ngsolve with micropip like from PyPI, other packages come from the pyodide CDN
const { loadPyodide, version } = require("pyodide");

async function run() {
  let pyodide = await loadPyodide({
    packageBaseUrl: `https://cdn.jsdelivr.net/pyodide/v${version}/full/`,
    packageCacheDir: "/tmp/pyodide_cache",
  });
  await pyodide.loadPackage("micropip");
  pyodide.globals.set("index_url", process.argv[2]);
  await pyodide.runPythonAsync(`
import micropip
await micropip.install("ngsolve", index_urls=index_url)

import importlib.metadata
import pickle
import ngsolve
from ngsolve import *
from netgen.occ import unit_square, Box, OCCGeometry

print("netgen-mesher", importlib.metadata.version("netgen-mesher"))
print("ngsolve", importlib.metadata.version("ngsolve"), ngsolve.__version__)

mesh = Mesh(unit_square.GenerateMesh(maxh=0.2))
fes = H1(mesh, order=4, dirichlet=".*")
u, v = fes.TnT()
a = BilinearForm(grad(u)*grad(v)*dx).Assemble()
f = LinearForm(32*(y*(1-y)+x*(1-x))*v*dx).Assemble()
gfu = GridFunction(fes)
gfu.vec.data = a.mat.Inverse(fes.FreeDofs()) * f.vec
err = sqrt(Integrate((gfu-16*x*(1-x)*y*(1-y))**2, mesh))
print("error", err)
assert err < 1e-8

mesh2 = pickle.loads(pickle.dumps(mesh))
assert mesh2.ne == mesh.ne

mesh3 = Mesh(OCCGeometry(Box((0,0,0), (1,1,1))).GenerateMesh(maxh=0.3))
vol = Integrate(1, mesh3)
print("volume", vol)
assert abs(vol-1) < 1e-12
`);
}

run()
  .then(() => {
    process.exit(0);
  })
  .catch((err) => {
    console.log("error", err);
    process.exit(1);
  });
