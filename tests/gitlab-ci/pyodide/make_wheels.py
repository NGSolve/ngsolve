import base64
import hashlib
import json
import runpy
import sys
import zipfile
from pathlib import Path


def write_wheel(out_dir, name, version, tag, files, requires=(), summary=""):
    """files: dict wheel path -> source file"""
    dist = f"{name.replace('-', '_')}-{version}"
    dist_info = f"{dist}.dist-info"
    meta = [
        "Metadata-Version: 2.1",
        f"Name: {name}",
        f"Version: {version}",
        f"Summary: {summary}",
        "Home-page: https://ngsolve.org",
        "Author: The NGSolve team",
        "License: LGPL-2.1-only",
        "Requires-Python: >=3.14,<3.15",
    ]
    meta += [f"Requires-Dist: {r}" for r in requires]
    meta += ["Description-Content-Type: text/markdown", ""]
    meta += [f"{summary}, WebAssembly build for Pyodide. See https://ngsolve.org"]
    extra = {
        f"{dist_info}/METADATA": "\n".join(meta) + "\n",
        f"{dist_info}/WHEEL": "\n".join(
            [
                "Wheel-Version: 1.0",
                "Generator: ngsolve make_wheels.py",
                "Root-Is-Purelib: false",
                f"Tag: {tag}",
            ]
        )
        + "\n",
    }

    out = Path(out_dir) / f"{dist}-{tag}.whl"
    out.parent.mkdir(parents=True, exist_ok=True)
    record = []
    with zipfile.ZipFile(out, "w", zipfile.ZIP_DEFLATED) as z:

        def add(arcname, data, mode=0o644):
            info = zipfile.ZipInfo(arcname, (2020, 1, 1, 0, 0, 0))
            info.external_attr = mode << 16
            info.compress_type = zipfile.ZIP_DEFLATED
            z.writestr(info, data)
            digest = base64.urlsafe_b64encode(hashlib.sha256(data).digest())
            record.append(f"{arcname},sha256={digest.rstrip(b'=').decode()},{len(data)}")

        for arcname in sorted(files):
            src = Path(files[arcname])
            add(arcname, src.read_bytes(), 0o755 if src.suffix == ".so" else 0o644)
        for arcname, text in extra.items():
            add(arcname, text.encode())
        record.append(f"{dist_info}/RECORD,,")
        z.writestr(f"{dist_info}/RECORD", "\n".join(record) + "\n")
    print("created", out)
    return out


def collect(root, *subdirs):
    root = Path(root)
    files = {}
    for sub in subdirs:
        for f in sorted((root / sub).rglob("*")):
            if f.is_file() and "__pycache__" not in f.parts and f.suffix != ".a":
                files[f.relative_to(root).as_posix()] = f
    return files


# usage: make_wheels.py <install dir> <pyodide dir> <output dir>
# the shared libraries go to <package>.libs/, the python modules have an rpath pointing there
install_dir, pyodide_dir, out_dir = map(Path, sys.argv[1:])
info = json.load(open(pyodide_dir / "pyodide-lock.json"))["info"]
py = "cp" + "".join(info["python"].split(".")[:2])
tag = f"{py}-{py}-pyemscripten_{info['abi_version']}_{info['arch']}"
netgen_version = runpy.run_path(str(install_dir / "netgen/config/config.py"))["NETGEN_VERSION_PYTHON"]
ngsolve_version = runpy.run_path(str(install_dir / "ngsolve/config/config.py"))["NGSOLVE_VERSION_PYTHON"]

netgen_files = collect(install_dir, "pyngcore", "netgen")
for lib in ["libnanobind.so", "libngcore.so", "libnglib.so"]:
    netgen_files["netgen_mesher.libs/" + lib] = install_dir / lib
write_wheel(
    out_dir,
    "netgen-mesher",
    netgen_version,
    tag,
    netgen_files,
    requires=["numpy"],
    summary="Netgen mesh generator",
)

ngsolve_files = collect(install_dir, "ngsolve")
ngsolve_files["ngsolve.libs/libopenblas.so"] = pyodide_dir / "libopenblas.so"
write_wheel(
    out_dir,
    "ngsolve",
    ngsolve_version,
    tag,
    ngsolve_files,
    requires=[f"netgen-mesher=={netgen_version}", "numpy"],
    summary="NGSolve finite element library",
)
