import os
import sysconfig
from pathlib import Path

import qiskit
from setuptools import Extension, setup

HERE = Path(__file__).resolve().parent

# By default the Glasgow fork is expected to be a sibling of the qiskit checkout:
#
#   qiskit-glasgow-work/
#       qiskit/test_wrapper/
#       glasgow-subgraph-solver/
#
# Override either path with the environment variables below if your checkout differs.
GLASGOW_ROOT = Path(
    os.environ.get(
        "GLASGOW_SOLVER_DIR",
        HERE.parent.parent / "glasgow-subgraph-solver",
    )
).resolve()
GLASGOW_BUILD_DIR = Path(
    os.environ.get("GLASGOW_BUILD_DIR", GLASGOW_ROOT / "build")
).resolve()
def _find_glasgow_library():
    override = os.environ.get("GLASGOW_LIBRARY")
    if override:
        library = Path(override).resolve()
        if library.is_file():
            return library
        raise RuntimeError(f"GLASGOW_LIBRARY does not exist: {library}")

    # CMake creates glasgow_subgraphs in the gss subdirectory, so the
    # normal build output is build/gss/libglasgow_subgraphs.a.  Keep the
    # build-root location as a fallback for manually constructed builds.
    candidates = (
        GLASGOW_BUILD_DIR / "gss" / "libglasgow_subgraphs.a",
        GLASGOW_BUILD_DIR / "libglasgow_subgraphs.a",
    )
    for library in candidates:
        if library.is_file():
            return library

    checked = "\n".join(f"  {candidate}" for candidate in candidates)
    raise RuntimeError(
        "Could not find libglasgow_subgraphs.a. Checked:\n"
        f"{checked}\n"
        "Build the patched Glasgow solver with `cmake --preset release` "
        "and `cmake --build --preset release`, or set GLASGOW_LIBRARY."
    )


GLASGOW_LIBRARY = _find_glasgow_library()

if not (GLASGOW_ROOT / "gss" / "homomorphism.hh").is_file():
    raise RuntimeError(
        "Could not find the Glasgow solver headers. Set GLASGOW_SOLVER_DIR to "
        "your patched glasgow-subgraph-solver checkout."
    )


def _cmake_gmp_dirs():
    """GMP locations Glasgow's CMake build already resolved, if any."""
    cache = GLASGOW_BUILD_DIR / "CMakeCache.txt"
    if not cache.is_file():
        return None
    values = {}
    for line in cache.read_text(encoding="utf-8", errors="replace").splitlines():
        key, sep, value = line.partition("=")
        if sep and ":" in key:
            values[key.split(":", 1)[0]] = value
    include = values.get("GMP_INCLUDE_DIR")
    library = values.get("GMP_LIBRARY")
    if not include or not library:
        return None
    include, lib_dir = Path(include), Path(library).parent
    if (include / "gmp.h").is_file() and lib_dir.is_dir():
        return include, lib_dir
    return None


def _gmp_dirs():
    """Return (include_dirs, library_dirs) for GMP.

    Order: GMP_PREFIX, Glasgow's CMakeCache.txt, the active conda env, then
    common prefixes. Debian/Ubuntu put gmp.h and libgmp in multiarch
    subdirectories (e.g. /usr/include/x86_64-linux-gnu), so check those too.
    """
    override = os.environ.get("GMP_PREFIX")
    if override:
        prefixes = [Path(override).resolve()]
    else:
        found = _cmake_gmp_dirs()
        if found:
            include, lib_dir = found
            return [str(include)], [str(lib_dir)]
        prefixes = [
            Path(p) for p in (os.environ.get("CONDA_PREFIX"), "/opt/homebrew/opt/gmp",
                              "/usr/local/opt/gmp", "/usr/local", "/usr") if p
        ]

    multiarch = sysconfig.get_config_var("MULTIARCH") or ""
    for prefix in prefixes:
        include_candidates = [prefix / "include"]
        lib_candidates = [prefix / "lib", prefix / "lib64"]
        if multiarch:
            include_candidates.append(prefix / "include" / multiarch)
            lib_candidates.insert(0, prefix / "lib" / multiarch)
        include = next((d for d in include_candidates if (d / "gmp.h").is_file()), None)
        lib_dir = next((d for d in lib_candidates if any(d.glob("libgmp.*"))), None)
        if include and lib_dir:
            # gmpxx.h may live in the generic include dir while gmp.h is in
            # the multiarch one, so pass every include dir that exists.
            includes = [str(d) for d in include_candidates if d.is_dir()]
            return includes, [str(lib_dir)]

    raise RuntimeError(
        "Could not find GMP (gmp.h and libgmp). Install it (apt install libgmp-dev, "
        "conda install gmp, or brew install gmp) or set GMP_PREFIX to its "
        "installation prefix."
    )


GMP_INCLUDE_DIRS, GMP_LIBRARY_DIRS = _gmp_dirs()

# vf3lib is header-only. By default it is a sibling of this repository.
VF3LIB_ROOT = Path(os.environ.get("VF3LIB_DIR", HERE.parent / "vf3lib")).resolve()
if not (VF3LIB_ROOT / "include" / "ObjectiveMatchingEngine.hpp").is_file():
    raise RuntimeError(
        f"Could not find the patched vf3lib headers in {VF3LIB_ROOT}. Set VF3LIB_DIR to your "
        "vf3lib checkout (it must contain include/ObjectiveMatchingEngine.hpp)."
    )

core_ext = Extension(
    name="glasgow_module._core",
    sources=[
        "src/glasgow_module/_gateway.cc",
        "src/glasgow_module/glasgow.cc",
    ],
    include_dirs=[
        qiskit.capi.get_include(),
        str(HERE / "include"),
        str(GLASGOW_ROOT),
        *GMP_INCLUDE_DIRS,
    ],
    library_dirs=GMP_LIBRARY_DIRS,
    libraries=["gmpxx", "gmp"],
    extra_objects=[str(GLASGOW_LIBRARY)],
    extra_compile_args=["-std=c++20"],
    extra_link_args=["-pthread"],
    language="c++",
)

# Both VF3 plugins compile the search in include/vf3_search.hh; they differ only in the vf3lib
# state class (VF3-Light for vf3_module, standard VF3 for vf3_standard_module).
VF3_INCLUDE_DIRS = [
    qiskit.capi.get_include(),
    str(HERE / "include"),
    str(VF3LIB_ROOT / "include"),
]

vf3_ext = Extension(
    name="vf3_module._core",
    sources=[
        "src/vf3_module/_gateway.cc",
        "src/vf3_module/vf3.cc",
    ],
    include_dirs=VF3_INCLUDE_DIRS,
    extra_compile_args=["-std=c++20"],
    language="c++",
)

vf3_standard_ext = Extension(
    name="vf3_standard_module._core",
    sources=[
        "src/vf3_standard_module/_gateway.cc",
        "src/vf3_standard_module/vf3_standard.cc",
    ],
    include_dirs=VF3_INCLUDE_DIRS,
    extra_compile_args=["-std=c++20"],
    language="c++",
)

setup(ext_modules=[core_ext, vf3_ext, vf3_standard_ext])
